#pragma once
// Work in the original dimension at a vertex of a projected face.
// Spherical deletion patterns use the reconstructed inverse Gram.
// Neither a local maximum nor a Coxeter property of any additional
// face is used here.
inline long long hs_calls=0,hs_tested=0,hs_raised=0,hs_split=0,hs_dotted=0,hs_cache=0,hs_skipped=0;
inline const StepList& ambient_steps(const Mat& M,int d,int i){
    static vector<StepList> tables(384);
    uint64_t id=31*i+d;
    for(int j=0;j<d;++j)id=uint64_t(M[j][j].l)+id*1000003ULL+(M[j][i].h>>21);
    id^=id>>32;
    StepList& t=tables[id%tables.size()];
    bool same=t.size==d&&t.axis==i&&t.labels==cutoff;
    if(same)for(int j=0;j<d&&same;++j)for(int k=0;k<=j;++k){
        if(t.C[j][k].l!=M[j][k].l||t.C[j][k].h!=M[j][k].h){same=false;break;}
    }
    if(!same)t.build(M,{},i,d);else ++hs_cache;
    return t;
}
// A return comparison on an edge which does not lie in the projected
// face. Its normal is an ambient unit and p.k is the squared length of
// that unit after clearing the other ambient incident walls.
inline long long hr_calls=0,hr_known=0,hr_finite=0,hr_open=0,hr_used=0;
struct RestoredExit{
    ExitBand band{};
    I limit=original_height();
    Vec heights{};
    bool direct=false;
    I key(I t,I k)const{
        ++hr_known;
        return band.price(t,reverse_cap(k,limit));
    }
    I key(I t,const StepPattern& p,I mu,const Mat& M,int n,int i,bool dotted)const{
        if(dotted)++hr_open;else ++hr_finite;
        I cap=limit,k=p.k;
        if(family!='X'&&!dotted){
            I bound=contact_cap(mu,1);
            cap=I::exact(min(cap.h,bound.h));
        }
        I other=1;
        if(family!='X')for(int a=0;a<p.count;++a){
            I u=p.b[a];
            I b=contact_cap(u,1);
            cap=I::exact(min(cap.h,b.h));
            I den=1-square(u.lo());
            if(den.l<=unit/4096)continue;
            I f=u.l>cosines[3].h?root(ambient()==9?fracI(1,5):fracI(3,20)):root(fracI(49,80));
            I value=reverse_cap(k.lo()/den,f);
            other=I::exact(min(other.h,value.h));
        }
        I price=reverse_cap(k,cap);
        if(direct&&k.l>unit/1024&&price.h>cap.h){
            I h=cap;
            for(int j=0;j<n;++j)if(j!=i){
                I a=pos(p.product(M[j])-p.rho*M[i][j]);
                h+=a.hi()*heights[j].hi();
            }
            price=I::exact(min(price.h,(h/root(k)).h));
        }
        return band.price(t,I::exact(min(other.h,price.h)));
    }
};
struct OriginalSteps{
    int k,r,d;
    Mat M{};
    Vec length{},invscale{};
    struct Known{Vec v;I s,z;};
    vector<Known> known;
    array<Returned,4> restored;
    bool ready=true;
    static I reciprocal(int kinds){
        I x=1;bool any=false;
        EACH(j,kinds){
            I y=I(1)/norm_factor[0][j];
            x=any?either(x,y):y;any=true;
        }
        if(!any)throw domain_error("absent incident type");
        return x;
    }
    OriginalSteps(int visible,int hidden,const Mat& inv,const Index& colours):
        k(visible),r(hidden),d(k+r){
        assert(r<=4&&d<=N);
        for(int i=0;i<k;++i)invscale[i]=reciprocal(colours[i]);
        for(int i=0;i<k;++i)for(int j=0;j<=i;++j)
            M[i][j]=M[j][i]=pos(inv[i][j]*invscale[i]*invscale[j]);
        for(int h=0;h<r;++h){
            Returned& a=restored[h];
            a.calculate(h,inv,colours,bit(k)-1);
            for(int i=0;i<k;++i)M[k+h][i]=M[i][k+h]=pos(a.part[i]*invscale[i]);
            for(int j=0;j<=h;++j)
                M[k+h][k+j]=M[k+j][k+h]=pos(deleted_entry(h,j)+dotI(a.part,restored[j].shift,bit(k)-1));
        }
        for(int i=0;i<d;++i){
            length[i]=root(M[i][i]);
            if(M[i][i].l<unit/2||M[i][i].h>128*unit)ready=false;
        }
    }
    void accept(Known w){
        if(w.z.l<0||w.s.l<0){ready=false;return;}
        int h=1;
        while(max(w.s.h,w.z.h)>i128(h)*2*unit)h*=2;
        for(int i=0;i<d;++i)while(w.v[i].h>i128(h)*24*unit)h*=2;
        if(h>1){
            w.s=w.s/h;w.z=w.z/h;
            for(int i=0;i<d;++i)w.v[i]=w.v[i]/h;
        }
        known.push_back(w);
    }
    void offer(const Vec& v,I s,I z,int kinds){
        Known w;w.s=s;w.z=z*reciprocal(kinds);
        for(int i=0;i<k;++i)w.v[i]=pos(v[i]*invscale[i]);
        for(int h=0;h<r;++h)
            w.v[k+h]=pos(dotI(restored[h].shift,v,bit(k)-1)+z*Returned::range(h,kinds));
        accept(w);
    }
    // An unknown wall with a dotted contact on i cannot also close j.
    // For all finite contacts, collect every direction it might close.
    I assess(int i,I floor,int& shared,int work,int rounds,i64 skip=0,
             const RestoredExit* price=nullptr)const{
        int full=bit(d)-1;
        shared=full;
        if(!ready)return floor;
        auto& data=ambient_steps(M,d,i);
        if(!data.complete)return floor;
        ++hs_calls;
        int tie=bit(i);
        I best=fracI(999,1000).lo();
        for(const auto& w:known){
            I a=w.v[i]/length[i];
            if(a.h<=w.s.l)continue;
            I t=(w.s.lo()/a.hi()).lo();
            if(price){
                I k=w.z.l>unit/128?pos(square(a)-square(w.s))/square(w.z):I(0);
                t=price->key(I::exact(max(floor.l,t.l)),k);
            }
            if(t.l<best.l)best=t;
            for(int j=0;j<d;++j)if(w.v[j].h>(w.s*length[j]).l)tie|=bit(j);
        }
        bool pairs=!price&&hidden_lengths>=2;
        i64 end=max(floor.l,skip);
        if(!pairs&&best.l<=end)return floor;
        for(const auto& e:data.levels){
            if(!pairs&&e.lower.l>=best.l)break;
            if(e.upper.h<floor.l)continue;
            if(e.dotted&&(e.lower.l>=best.l||best.l<=end))continue;
            if(--work<0){++hs_skipped;return floor;}
            ++hs_tested;
            const auto& p=data.patterns[e.shape];
            if(!e.dotted){
                bool fits=true;
                for(const auto& w:known){
                    I loss=e.mu*w.v[i]+p.product(w.v);
                    I g=e.s*w.s-loss;
                    if((loss.zero()&&g.h<(cosines[3]*w.z).l)||!spectrum(g,w.z)){
                        fits=false;break;
                    }
                }
                if(!fits)continue;
                I t=e.lower.lo();
                if(price)t=price->key(I::exact(max(floor.l,t.l)),p,e.mu,M,d,i,false);
                if(t.l<best.l)best=t;
                if(pairs)for(int j=0;j<d;++j)if(!(tie&bit(j))){
                    I b=e.mu*M[i][j]+p.product(M[j]);
                    if(b.h>(e.s*length[j]).l)tie|=bit(j);
                }
            }else{
                ++hs_dotted;
                i64 top=min(unit,(I(1)/(1+p.rho)).h);
                I D=M[i][i];
                for(int rep=0;rep<rounds&&top;++rep){
                    i64 old=top;
                    for(const auto& w:known){
                        I P=w.v[i],L=pos(p.product(w.v)-p.rho*P);
                        I y=I::exact(top);
                        I gap=w.s*root(pos(D-p.k*square(y)))-P-L*y;
                        int m=P.zero()&&L.zero()?3:2;
                        while(m<=cutoff&&gap.l>(cosines[m]*w.z*y).h)++m;
                        top=lifted_root_upper(D,p.k,w.s,P,L,w.z,cosines[m],top);
                        if(!top)break;
                    }
                    if(top==old)break;
                }
                if(!top)continue;
                I t=root(pos(1-p.k*square(I::exact(top))/D)).lo();
                if(price)t=price->key(I::exact(max(floor.l,t.l)),p,0,M,d,i,true);
                if(t.l<best.l)best=t;
            }
            if(!pairs&&best.l<=end)return floor;
        }
        if(pairs)shared=tie;
        if(best.l<=end)return floor;
        ++hs_raised;
        return best.lo();
    }
};
inline void original_steps(const Shift& q,const Index& kinds,const array<Returned,4>& axes,
                           array<I,4>& lower,array<int,4>& diff,array<int,4>& other,
                           const Vec* hint,array<I,4>& delta){
    if(!hidden_lengths||!deleted_rank||fold==7||q.time.h>32*unit)return;
    if(hidden_period>1&&++hidden_seen%hidden_period)return;
    if(hidden_lengths==1&&q.released<0&&q.time.l>unit&&hint)return;
    OriginalSteps a(n,deleted_rank,q.CC,kinds);
    if(!a.ready)return;
    for(auto& w:q.ext){
        int set=q.allowed_lifts(w.id);
        if(set)a.offer(w.v,w.s,w.z,set);
    }
    Vec f{};
    double H=1,R=1;
    if(hint){
        AXIS(i){
            int id=q.ids[i];
            f[i]=(q.r.s[id]-dotI(q.r.v[id],*hint))/q.r.z[id];
        }
        H=((1+dotI(q.mult,f))/q.time).mid();
        R=min(removed_room().mid(),sqrt(max(0.,1-dotI(*hint,matvec(C,*hint)).mid())));
    }
    for(int h=0;h<deleted_rank;++h){
        i64 skip=0;
        if(hint&&hidden_lengths<3){
            double y=(dotI(axes[h].part,f).mid()+sqrt(deleted_entry(h,h).mid())*R)/axes[h].length.mid();
            double t=(H*y+sqrt(max(0.,1+y*y-H*H)))/(1+y*y);
            if(hidden_lengths==1&&(!isfinite(t)||t>=1.||t<.3||y>=H))continue;
            if(isfinite(t))skip=i64(unit*clamp(t-.04,0.,1.));
        }
        int common;
        lower[h]=a.assess(n+h,lower[h],common,hidden_limit,step_rounds,skip);
        if(hidden_returns&&lower[h].l<unit-unit/1024){
            RestoredExit price;
            price.band.active=true;
            price.heights.fill(original_height().hi());
            if(q.r.ranged){
                Vec band{};
                AXIS(i){
                    band[i]=q.r.band[q.ids[i]];
                    price.heights[i]=I::exact(min(price.heights[i].h,band[i].h));
                }
                I H=(1+dotI(q.mult,band))/q.time;
                if(q.tighter.ok){
                    I alt=I(1)/q.time+dotI(q.tighter.weights,band);
                    if(H.l<=alt.h&&H.h>=alt.l)H=both(H,alt);
                }
                I x=pos(dotI(axes[h].part,band));
                I hi=(x+root(deleted_entry(h,h))*removed_room())/axes[h].length;
                price.band.highH=I::exact(clamp(H.h,i64(0),unit));
                price.band.lowY=I::exact(clamp((x/axes[h].length).l,i64(0),unit));
                price.band.highY=I::exact(clamp(hi.h,i64(0),unit));
            }
            for(int j=0;j<deleted_rank;++j){
                I u=removed_room()/root(deleted_entry(j,j));
                price.heights[n+j]=I::exact(min(price.heights[n+j].h,u.h));
            }
            price.direct=hidden_returns>=2;
            int unused; i64 screen=0;
            if(hint&&hidden_returns<3){
                double y=(dotI(axes[h].part,f).mid()+sqrt(deleted_entry(h,h).mid())*R)/axes[h].length.mid();
                double b=clamp(H-y+.045,0.,1.);
                if(isfinite(b))screen=i64(unit*sqrt(max(0.,1-b*b)));
            }
            ++hr_calls;
            I cost=a.assess(n+h,lower[h],unused,hidden_limit,step_rounds,screen,&price);
            if(cost.l>lower[h].l){delta[h]=cost;++hr_used;}
        }
        if(common!=bit(a.d)-1){
            diff[h]|=all&~common;
            other[h]|=(bit(deleted_rank)-1)&~(common>>n);
            ++hs_split;
        }
    }
}
