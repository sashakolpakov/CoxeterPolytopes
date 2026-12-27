#pragma once
// A second vertex, the same F and all possible walls across an unfilled
// direction. A failed search for a price leaves that alternative available.
inline int look=0,look_at=0,look_slots=2,look_cap=3000,look_trace=0;
inline long long looking=0,look_closed=0,look_attempts=0,look_tests=0;
#include "exterior.hpp"
inline int domain_join=0,window_steps=0,window_lower=0;
inline long long window_tests=0,window_cuts=0,window_cases=0,window_trims=0;
struct Continuation{
    const Shift& q;
    const Data& original;
    const Data& incumbent;
    int axis,other;
    Mat inv{};
    Vec b{},R{};
    vector<int> parts;
    I rho,k;
    int spent=0;
    I top=1,bottom=0;
    i64 least_y=0;
    Choices* collect=nullptr;
    // A failed trial cuts nothing. For the upper bound bisect in sech,
    // since a large tangent often lies very close to one.
    void bound(){
        for(int pass=0;pass<2;++pass){
            i64 l=0,h=unit;
            for(int trial=0;trial<(pass?window_lower:window_steps);++trial){
                i64 m=(l+h)/2;
                I u=I::exact(m);
                Data d=incumbent;
                I t=pass?u:root(pos(1-square(u))).lo();
                if(pass)q.add(d,-t,-q.UU[axis],0);
                else q.axis(d,axis,t);
                ++window_tests;
                if(!d.exclude()){h=m;continue;}
                ++window_cuts;
                l=m;
                if(pass)bottom=t;else top=t;
            }
        }
    }
    Continuation(const Shift& q,const Data& full,const Data& reduced,int i)
        :q(q),original(full),incumbent(reduced),axis(i),other(all^bit(i)){
        const Mat& C=q.CC;
        EACH(j,other)EACH(h,other)
            inv[j][h]=pos(C[j][h]-C[j][i]*C[i][h]/C[i][i]);
        int todo=other;
        while(todo){
            int group=0,add=bit(first(todo));
            while(add){
                int j=first(add);add^=bit(j);group|=bit(j);
                EACH(h,todo&~group)if(q.B[j][h].h<0)add|=bit(h);
            }
            parts.push_back(group);todo&=~group;
        }
        if(window_steps||window_lower)bound();
    }
    bool test(const Vec& u,const Vec& v,I z,I s2){
        if(++spent>look_cap)return true;
        ++look_attempts;
        if(s2.h<=0)return false;
        I s=root(pos(s2));
        if(top.l!=unit||bottom.l){
            I f=v[axis]/q.length[axis];
            if(s.l>(top*f).h||s.h<(bottom*f).l){++window_cases;return false;}
        }
        // All of these exterior walls are distinct from the sought wall.
        for(const auto& a:q.ext){
            I cost=dotI(u,a.v);
            I g=s*a.s-cost,scale=z*a.z;
            if(cost.zero()&&g.h<(cosines[3]*scale).l)return false;
            if(!spectrum(g,scale))return false;
            AXIS(j)if((a.v[j]/q.length[j]).l>a.s.h&&
                    (v[j]/q.length[j]).l>s.h)return false;
        }
        Data add;
        q.add(add,-s,-v,0);
        if(fold){
            int domain=q.sources(u,z,s);
            if(!domain){++other_incompatible;return false;}
            if(domain==1)q.add(add,s,v,z*original_height());
            if(!(domain&1))q.add(add,-s,-v,-z*black_min);
        }
        if(unit_cap())q.add(add,s,v,z*fracI(height_per_mille,1000));
        Vec steps{};
        AXIS(j){
            I f=v[j]/q.length[j];
            if(f.h<=0)continue;
            I t=1;
            if(s.l<f.h)t=(s.lo()/f.hi()).lo();
            if(f.l<s.h)t=I::exact(min(t.l,(f.lo()/s.hi()).l));
            q.axis(add,j,t);
            steps[j]=t.lo();
            if(z.l<=0||u[j].h>=z.l||u[j].l<=0)continue;
            I c=(u[j]/z).lo();
            bool heavy=c.l>cosines[3].h;
            if((!heavy&&(!unit_simple()||u[j].h>=(cosines[4]*z).l))||(heavy&&!unit_pair()))continue;
            I price=heavy?pair_radius(c):root(fracI(49,80));
            I a=z*price*root(pos(1-square(c)));
            Vec w=v;
            w[j]-=z*c;
            q.add(add,s,w,a);
            w=c*v;w[j]-=z;
            q.add(add,c*s,w,a);
        }
        if(tubes>=2&&(q.has_angle||q.e8_mask))tube_rows(q,add,steps,nullptr);
        ExteriorWall candidate(q,axis);
        if(extension_price&&!candidate.project(add,u,v,s,z)){
            ++external_cuts;return false;
        }
        ++look_tests;
        Data d=incumbent;d.append(add);
        if(d.exclude())return false;
        if(look>=2&&original.size()>d.size()){
            d=original;d.append(add);
            if(d.exclude())return false;
        }
        if(extension_price>=2&&candidate.second(d))return false;
        if(collect){
            // True here signals a pool left incomplete. The caller will
            // drop that whole disjunction, including its collected prefix.
            if(!candidate.valid||int(collect->size())>=support_limit)return true;
            collect->emplace_back(candidate,std::move(add));
            I a=v[axis]/q.length[axis];
            if(a.h>0&&a.h>=s.l){
                i64 l=(s.lo()/a.hi()).l;
                i64 h=a.l>s.h?(s.hi()/a.lo()).h:unit;
                if(l<=h)collect->back().range=I::raw(l,h);
            }
            return false;
        }
        return true;
    }
    bool dotted(int index,int count,i64 upper){
        int i=axis;
        I y=I::raw(i64(i128(upper)*index/count),i64(i128(upper)*(index+1)/count));
        Vec u=y*b;u[i]=pos(1-y*rho);
        Vec v=q.CC[i]+y*R;
        return test(u,v,y,q.CC[i][i]-k*square(y));
    }
    // Keep a union of intervals. Every finite contact and the entire
    // remaining tail are treated on every already assigned wall.
    bool contracted(i64 upper){
        vector<Range> bands{{least_y,upper}};
        for(auto& w:q.ext){
            I P=w.v[axis],L=dotI(R,w.b);
            I T=q.CC[axis][axis]*square(w.s)-square(P);
            if(T.h<=0)return false;
            vector<Range> pieces;
            int first_label=P.zero()&&L.zero()?3:2;
            int last=flag_tail?4:cutoff+1;
            for(int m=last;m>=first_label;--m){
                I g=(flag_tail&&m==4)?I(1):cosines[m];
                I W=L+g*w.z;
                I A=square(w.s)*k+square(W),B=P*W;
                i64 hi=min(upper,positive_root(A,B,T,true));
                if(!hi)continue;
                i64 lo=m==last?0:positive_root(A,B,T,false);
                if(lo<=hi)pieces.emplace_back(lo,hi);
            }
            vector<Range> out;
            for(Range a:bands)for(Range b:pieces){
                Range live=a;live.meet(b);
                if(!live.empty())out.push_back(live);
            }
            sort(out.begin(),out.end(),[](Range a,Range b){return a.lo<b.lo;});
            bands.clear();
            for(auto& a:out){
                if(!bands.empty()&&bands.back().hi>=a.lo)bands.back().combine(a);
                else bands.push_back(a);
            }
            if(bands.empty())return false;
        }
        for(auto it=bands.rbegin();it!=bands.rend();++it){
            int count=max<int>(1,int(cdiv(i128(look_slots)*(it->hi-it->lo),upper)));
            for(int j=count-1;j>=0;--j){
                auto at=[&](int index){return it->lo+i64(i128(index)*(it->hi-it->lo)/count);};
                I y=I::raw(at(j),at(j+1));
                int i=axis;
                Vec beta=y*b;beta[i]=pos(1-y*rho);
                if(test(beta,q.CC[i]+y*R,y,q.CC[i][i]-k*square(y)))return true;
            }
        }
        return false;
    }
    bool finish(int touched){
        int i=axis;
        R=matvec(inv,b,touched);
        I cost=dotI(R,b,touched);
        if(cost.l>=unit)return false;
        k=pos(1-cost);
        if(!spherical_band(k,touched,b))return false;
        rho=dotI(q.CC[i],b,touched)/q.CC[i][i];
        // A dotted opening. First impose acuteness against each exterior
        // wall before dividing the surviving compact interval into slabs.
        i64 upper=(I(1)/(1+rho)).h;
        least_y=0;
        if(top.l!=unit&&k.h>0){
            I need=q.CC[i][i]*(1-square(top));
            if(need.l>k.h)upper=0;
            else least_y=root(pos(need.lo()/k.hi())).l;
            if(least_y||!upper)++window_trims;
        }
        if(bottom.l&&k.l>0){
            I budget=q.CC[i][i]*(1-square(bottom));
            if(budget.h<k.l)upper=min(upper,root(pos(budget.hi()/k.lo())).h);
        }
        for(const auto& w:q.ext){
            I P=w.v[i],L=dotI(R,w.b),T=q.CC[i][i]*square(w.s)-square(P);
            if(T.h<=0){upper=0;break;}
            upper=min(upper,positive_root(square(w.s)*k+square(L),P*L,T,true));
        }
        if(upper<least_y)upper=0;
        if(upper>0&&domain_join){
            if(contracted(upper))return true;
        }else if(upper>0)for(int a=look_slots-1;a>=0;--a)if(dotted(a,look_slots,upper))return true;
        for(int m=2;m<=cutoff+1;++m){
            Vec u=b;
            u[i]=m>cutoff?I::raw(cosines[m].l,unit):cosines[m];
            I a=u[i]+rho;
            if(a.h<=0)continue;
            Vec v=a*q.CC[i]+R;
            I ds=q.CC[i][i]*square(a)-k;
            if(finite_band(ds)&&test(u,v,1,ds))return true;
        }
        return false;
    }
    bool visit(size_t step,int mask,I cost){
        if(cost.l>=unit)return false;
        if(step==parts.size())return finish(mask);
        if(visit(step+1,mask,cost))return true;
        EACH(j,parts[step]){
            for(int m=3;m<=cutoff+1;++m){
                I x=m>cutoff?I::raw(cosines[m].l,unit):cosines[m];
                I v=cost+inv[j][j]*square(x);
                if(v.l>=unit)break;
                b[j]=x;
                if(visit(step+1,mask|bit(j),v))return true;
            }
            b[j]=0;
        }
        return false;
    }
};
// A previous failure only sets the order of testing. Each closing
// decision repeats the complete argument on the new conditional data.
inline int guided=0,hot_stage=0;
inline int last_i=-1,last_j=-1;
inline long long repeated_checks=0,repeated_drops=0;
inline long long winners[N][N]{};
inline bool missing_wall(const Data& d,const vector<Wall>& ws,bool only_previous=false){
    CostMeter clocked(CostMeter::extension);
    if(only_previous&&last_i<0)return false;
    Vec hint{};
    if(d.exclude(&hint))return true;
    Data reduced=d.shortlist(hint);
    Star r(ws);
    Index id{};AXIS(j)id[j]=j;
    auto check=[&](const Shift& q,int i,int j){
        for(auto& w:q.ext)if((w.v[j]/q.length[j]).h>=w.s.l)return false;
        ++looking;
        Continuation c(q,d,reduced,j);
        if(c.visit(0,0,0))return false;
        ++look_closed;
        ++winners[i][j];
        last_i=i;last_j=j;
        if(look_trace==1)cout<<"no continuation q="<<i+1<<" axis="<<j+1<<" alternatives="<<c.spent<<endl;
        return true;
    };
    bool tried=false;
    if((guided||only_previous)&&last_i>=0)for(int a=0;a<int(ws.size());++a){
        if(!(ws[a].mask&bit(last_i)))continue;
        id[last_i]=n+a;
        Shift q(r,id);
        id[last_i]=last_i;
        if(q.valid){
            tried=true;++repeated_checks;
            if(check(q,last_i,last_j)){++repeated_drops;return true;}
        }
        break;
    }
    if(only_previous)return false;
    for(int a=0;a<int(ws.size());++a){
        if(look_at==1&&!(ws[a].mask&~native))continue;
        if(look_at==2&&!(ws[a].mask&native))continue;
        EACH(i,ws[a].mask){
            id[i]=n+a;
            Shift q(r,id);
            id[i]=i;
            if(!q.valid)continue;
            AXIS(j)if(j!=i){
                if(tried&&i==last_i&&j==last_j)continue;
                if(check(q,i,j))return true;
            }
        }
    }
    return false;
}
