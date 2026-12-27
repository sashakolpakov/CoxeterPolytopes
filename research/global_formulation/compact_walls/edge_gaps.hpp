#pragma once
// An actual edge with both endpoints missing from the current list.
// Comparisons use only affine expressions in the original heights.
inline int line_depth=0,line_limit=36,line_slots=0,line_trace=0,line_stage=0;
inline long long line_candidates=0,line_joins=0,line_tests=0,line_gaps=0,line_cuts=0,line_calls=0;
struct HiddenEdge{
    const Star& r;
    Index ids{};
    int basis=0;
    Mat inv{},contact{};
    vector<int> groups;
    struct Other{
        int pos;
        Vec a{},R{};
        I scale,s,b,D;
    };
    vector<Other> outside;
    array<Form,N> height{};
    Form H{},T{};
    Vec beta{};
    I time;
    explicit HiddenEdge(const Star& star):r(star){}
    bool init(int used){
        int k=0;
        Vec t{};
        EACH(w,used){
            if(r.z[w].l<unit/128)return false;
            ids[k]=w;
            for(int j=0;j<k;++j){
                I a=snap(r.angles[w][ids[j]]/(r.z[w]*r.z[ids[j]]));
                if(a.h>=unit||a.h-a.l>unit/80)return false;
                contact[k][j]=contact[j][k]=a;
            }
            Vec y=matvec(inv,contact[k],basis);
            I a=1-dotI(contact[k],y,basis);
            if(a.l<unit/250)return false;
            y[k]=1;
            I z=I(1)/a;
            for(int j=0;j<=k;++j)for(int l=0;l<=k;++l)inv[j][l]+=z*y[j]*y[l];
            t[k]=r.s[w]/r.z[w];
            height[k]=(I(1)/r.z[w])*Form{r.s[w],r.v[w]};
            basis|=bit(k++);
        }
        assert(k==n-1);
        Vec mult=matvec(inv,t,basis);
        EACH(i,basis)if(inv[i][i].h>128*unit||mult[i].h>500*unit)return false;
        time=root(1+dotI(mult,t,basis));
        if(time.h>100*unit)return false;
        H.h=1;
        EACH(i,basis)H=H+mult[i]*height[i];
        H=(I(1)/time)*H;
        int anchor=-1;
        i64 best=unit/800;
        for(int j=0;j<r.total;++j)if(!(bit(j)&used)&&!r.omit[j]){
            Other w{};
            w.pos=j;w.scale=r.z[j];
            EACH(i,basis)w.a[i]=r.angles[j][ids[i]]/r.z[ids[i]];
            w.R=matvec(inv,w.a,basis);
            w.D=dotI(w.a,w.R,basis)-square(w.scale);
            if(w.D.l<=0)return false;
            w.s=(r.s[j]+dotI(w.a,mult,basis))/time;
            if(w.s.h>320*unit)return false;
            I sq=square(w.s)-w.D;
            if(sq.h<0)return false;
            if(sq.l>best){
                best=sq.l;
                anchor=int(outside.size());
            }
            outside.push_back(w);
        }
        if(anchor<0)return false;
        Other& a=outside[anchor];
        a.b=root(square(a.s)-a.D);
        T=Form{r.s[a.pos],r.v[a.pos]}-a.s*H;
        EACH(i,basis)T=T+a.R[i]*height[i];
        T=(I(1)/a.b)*T;
        for(auto& w:outside)if(&w!=&a){
            I b=(a.s*w.s-r.angles[a.pos][w.pos]-dotI(a.R,w.a,basis))/a.b;
            I lim=root(pos(square(w.s)-w.D));
            if(b.h < -lim.h||b.l > lim.h)return false;
            w.b=both(b,I::raw(-lim.h,lim.h));
        }
        int todo=basis;
        while(todo){
            int add=bit(first(todo)),S=0;
            while(add){
                int i=first(add);
                add^=bit(i);S|=bit(i);
                EACH(j,todo&~S)if(contact[i][j].l>0)add|=bit(j);
            }
            groups.push_back(S);todo&=~S;
        }
        ++line_joins;
        return true;
    }
    i64 furthest=0;
    int spent=0;
    bool over=false;
    void direction(){
        T=I(-1)*T;
        for(auto& a:outside)a.b=-a.b;
    }
    bool row(Data& d,i64 at)const{
        I t=I::exact(at),g=square(t);
        ((1+g)*H+(1-g)*T).at_most(d,2*t);
        return d.impossible;
    }
    bool test(const Data& d,I k,const Form& paid,Range interval){
        if(interval.hi<=0)return false;
        Data trial=d;
        if(row(trial,interval.hi))return false;
        I l=I::exact(interval.lo),h=I::exact(interval.hi);
        (k*((1-square(l))*H+(1+square(l))*T)-(2*l)*paid).at_least(trial,0);
        if(use_cap)
            (k*((1-square(h))*H+(1+square(h))*T)-(2*h)*paid)
                .at_most(trial,2*h*fracI(height_per_mille,1000));
        ++line_tests;
        if(trial.exclude()){++line_gaps;return false;}
        furthest=max(furthest,interval.hi);
        return true;
    }
    void compare(const Data& d,int used){
        if(++spent>1200){over=true;return;}
        Vec v=matvec(inv,beta,used);
        I cost=dotI(v,beta,used);
        if(cost.l>=unit)return;
        I pivot=pos(1-cost);
        if(!spherical_band(pivot,used,beta))return;
        I k=root(pivot);
        Form paid{};
        EACH(j,basis)paid=paid+v[j]*height[j];
        vector<Range> bands{{0,unit}},next;
        for(auto& w:outside){
            I a=k*pos(w.s+w.b),c=k*pos(w.s-w.b),f=dotI(w.R,beta,used);
            // Equality with (s-b)=0 is impossible for an actual timelike projection.
            if(c.h<=0)return;
            next.clear();
            for(int m=cutoff+1;m>=2;--m){
                if(!f.h&&w.b.h<0&&m==2)continue;
                I b=f+cosines[m]*w.scale;
                if(m<=cutoff&&(a+2*b).h<c.l)continue;
                i64 hi=positive_root(a,b,c,true);
                if(hi<=furthest)continue;
                i64 lo=m>cutoff?0:positive_root(a,b,c,false);
                if(lo>hi)continue;
                for(auto band:bands){
                    band.meet({lo,hi});
                    if(band.empty()||band.hi<=furthest)continue;
                    next.push_back(band);
                }
            }
            if(next.empty())return;
            sort(next.begin(),next.end(),[](auto u,auto v){return u.lo<v.lo;});
            bands.clear();
            for(auto segment:next){
                if(!bands.empty()&&bands.back().hi>=segment.lo)bands.back().combine(segment);
                else bands.push_back(segment);
            }
            if(bands.size()>80){over=true;return;}
        }
        for(auto it=bands.rbegin();it!=bands.rend();++it){
            if(it->hi<=furthest)break;
            int count=max(1,int(cdiv(i128(it->hi-it->lo)*line_slots,unit)));
            auto axis=[&](int j){return it->lo+i64(i128(it->hi-it->lo)*j/count);};
            for(int j=count;j>0;--j){
                auto l=axis(j-1),h=axis(j);
                if(h<=furthest)return;
                if(test(d,k,paid,{l,h}))return;
            }
        }
    }
    void visit(const Data& d,size_t step,int mask,I cost){
        if(cost.l>=unit||over||furthest==unit)return;
        if(step==groups.size())return compare(d,mask);
        visit(d,step+1,mask,cost);
        EACH(j,groups[step]){
            for(int m=3;m<=cutoff+1;++m){
                I b=m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
                I a=cost+inv[j][j]*square(b);
                if(a.l>=unit)break;
                beta[j]=b;
                visit(d,step+1,mask|bit(j),a);
                if(over)return;
            }
            beta[j]=0;
        }
    }
    bool impose(Data& original,const Data& d){
        H.at_most(original,1);
        for(int j=0;j<2;++j){
            furthest=0;spent=0;over=false;
            visit(d,0,0,0);
            if(!over){
                if(!furthest||row(original,furthest))return true;
            }
            direction();
        }
        return false;
    }
};
inline bool edge_gaps(Data& d,const List& ws,const Vec* center=nullptr){
    if(!line_depth||ws.empty())return false;
    Vec a{};
    if(!center){
        if(d.exclude(&a))return true;
        center=&a;
    }
    Data reduced=d.shortlist(*center);
    Star r(ws);
    ++line_calls;
    int available=bit(r.total)-1;
    int edge[XN]{},forbidden[XN]{};
    EACH(j,available)EACH(i,available&~bit(j)){
        I x=r.angles[i][j];
        if(x.h>0)edge[i]|=bit(j);
        if(x.l>=(r.z[i]*r.z[j]).h)forbidden[i]|=bit(j);
    }
    int done=0,tries=0;
    int before=d.size();
    int extra=bit(r.total-n);
    auto finish=[&](){
        if(d.size()==before&&!d.impossible)return false;
        if(!d.exclude())return false;
        ++line_cuts;
        return true;
    };
    for(int k=1;k<=min({line_depth,r.total-n,n-1});++k){
        for(int group=1;group<extra;++group)if(countbits(group)==k){
            int plus=group<<n,omit=0;
            EACH(i,plus)omit|=forbidden[i];
            if(omit&plus||countbits(omit)>k+1)continue;
            for(int minus=omit;minus<=all;minus=(minus+1)|omit){
                if(countbits(minus)!=k+1)continue;
                if(tries>=3000||done>=line_limit||d.size()>39000||stop_now())return finish();
                const int S=(all^minus)|plus;
                bool touch=true;
                EACH(j,available^S)if(!(edge[j]&S)){touch=false;break;}
                if(!touch)continue;
                ++tries;++line_candidates;
                HiddenEdge h(r);
                if(!h.init(S))continue;
                ++done;
                if(h.impose(d,reduced)){
                    if(line_trace)cout<<"no two endpoints omitted "<<minus<<" added "<<group<<endl;
                    ++line_cuts;return true;
                }
            }
        }
    }
    return finish();
}
