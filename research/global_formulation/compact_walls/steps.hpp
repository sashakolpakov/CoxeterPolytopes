#pragma once
// The inverse Gram at a known vertex determines the list of possible
// lengths of a short outgoing edge. Use the same list for all exterior
// walls. A truncated list is discarded altogether.
inline long long stair_builds=0,stair_hits=0,stair_axes=0,stair_raised=0;
inline long long stair_used=0,stair_tried=0,stair_dotted=0,stair_gaps=0;
struct StepPattern{
    int count=0;
    int id[3]{};
    I b[3]{};
    I rho,k;
    I product(const Vec& x)const{
        I v=0;
        for(int a=0;a<count;++a)v+=b[a]*x[id[a]];
        return v;
    }
};
// V is the unit tangent at the far endpoint of an edge pointing
// out along the edge in the old normal convention. Projection onto
// a spherical span gives a bound on F(V) by a two-dimensional cap.
inline long long reverse_angles=0,reverse_labels=0;
inline I reverse_cap(I cos2,I height){
    if(height.h>=unit||height.l<0||cos2.l<=0)return 1;
    I c=root(I::exact(min(unit,cos2.l))).lo();
    if(c.l<=height.h)return 1;
    ++reverse_angles;
    I h=height.hi();
    return (c*h+root(pos(1-square(c))*pos(1-square(h)))).hi();
}
inline I opening_cap(I mu,I cap){
    if(opposite_side<4||family=='X'||(n<9&&!vertical)||!unit_pair()||
       cap.h>=unit||mu.l<=cosines[3].h||mu.l>=unit)return cap;
    // At a finite opening e and the *dropped* normal m still
    // meet. Positivity lets us discard the term mu F(m).
    I low=mu.lo();
    I b=pair_radius(low)*root(pos(1-square(low)));
    if(b.h<cap.h){++reverse_labels;return b.hi();}
    return cap;
}
inline I mixed_cap(const StepPattern& p,I cap){
    if(!p.count)return cap;
    if(cap.h>=unit||opposite_side<4)return 1;
    I b=reverse_cap(p.k,cap);
    if(family=='X'||(n<9&&!vertical))return b;
    for(int j=0;j<p.count;++j){
        I c=p.b[j];
        I price=1;
        if(c.h<cosines[4].l&&unit_simple())price=root(fracI(49,80));
        else if(c.l>cosines[3].h&&unit_pair())price=pair_radius(c);
        if(price.h>=unit||c.l>=unit)continue;
        I r=1-square(c.lo());
        if(r.l<=unit/4096)continue;
        I h=reverse_cap(p.k.lo()/r,price);
        if(h.h<b.h){b=h;++reverse_labels;}
    }
    return b;
}
struct StepLevel{
    I lower,upper,s,mu;
    int shape;
    bool dotted;
};
// A finite opening uses only labels at the current vertex. Suppress
// a level only when a forbidden induced subdiagram is forced. Collapse
// unspecified heavy labels to the plain presence of a heavy bond.
inline int finite_links=0;
inline long long forbidden_openings=0,checked_openings=0;
inline int contact_label(I x){
    if(x.h<cosines[3].l)return 2;
    if(x.l>0&&x.h<cosines[4].l)return 3;
    if(x.l>cosines[3].h&&x.h<cosines[5].l)return 4;
    if(x.l>cosines[5].h&&x.h<cosines[7].l)return 6;
    if(x.l>cosines[3].h)return 7;
    return 0;
}
struct OpeningTest{
    Forbidden diagram;
    bool apply=false;
    explicit OpeningTest(const Mat& b,bool use=true){
        if(!use||!finite_links||n+2>N||cutoff<7)return;
        diagram.full=bit(n+1)-1;
        AXIS(j)for(int i=0;i<j;++i){
            int m=contact_label(-b[i][j]);
            if(!m)return;
            diagram.bond(i,j,m);
        }
        apply=true;
    }
    bool allowed(int i,I mu,const StepPattern& p)const{
        if(!apply)return true;
        Forbidden z=diagram;
        int m=contact_label(mu);if(!m)return true;
        z.bond(i,n,m);
        for(int a=0;a<p.count;++a){
            int k=contact_label(p.b[a]);if(!k)return true;
            z.bond(p.id[a],n,k);
        }
        ++checked_openings;
        // The second extra slot of Forbidden is unused.
        if(!z.bad(3))return true;
        ++forbidden_openings;return false;
    }
};
struct StepList{
    int axis=-1,size=0,labels=0;
    bool quantized=false;
    Mat C{},original{};
    int gate=-1;
    mutable vector<int> same;
    mutable bool same_built=false;
    vector<StepPattern> patterns;
    vector<StepLevel> levels;
    bool complete=false;
    // The only data used at construction are this inverse, the choice
    // of direction, the dimension and the label cutoff.
    bool matches(const Mat& m,const Mat& b,int i)const{
        if(gate!=finite_links)return false;
        if(axis!=i||size!=n||labels!=cutoff||quantized!=(opposite_side>=2&&schur_gaps))return false;
        AXIS(j)AXIS(k){
            if(m[j][k].l!=C[j][k].l||m[j][k].h!=C[j][k].h)return false;
            if(gate&&(b[j][k].l!=original[j][k].l||b[j][k].h!=original[j][k].h))return false;
        }
        return true;
    }
    void build(const Mat& m,const Mat& old,int i,int span=0){
        gate=span?0:finite_links;original=old;OpeningTest check(old,!span);
        ++stair_builds;
        axis=i;size=span?span:n;labels=cutoff;C=m;
        quantized=!span&&opposite_side>=2&&schur_gaps;
        levels.clear();patterns.clear();complete=false;
        same.clear();same_built=false;
        if(C[i][i].l<unit/2||C[i][i].h>128*unit||cutoff>20)return;
        I r=root(C[i][i]);
        Mat D{};
        for(int j=0;j<size;++j)for(int k=0;k<size;++k)if(i!=j&&i!=k){
            D[j][k]=pos(C[j][k]-C[j][i]*C[i][k]/C[i][i]);
            // An inverse diagonal of a spherical unit Gram is >= 1.
            if(j==k){
                if(D[j][k].h<unit)return;
                D[j][k].l=max(unit,D[j][k].l);
            }
        }
        StepPattern p;
        auto record=[&](I g){
            I A=r*(p.rho+g);
            if(A.h<=0||A.h>128*unit)return;
            I s2=square(A)-p.k;
            if(s2.h<=0||!check.allowed(i,g,p))return;
            if(quantized&&s2.h<unit/64)return;
            I lo=0,hi=1;
            if(A.l>unit/512)lo=root(pos(1-p.k/square(A))).lo();
            if(A.h>unit/512)hi=root(pos(1-p.k/square(A.hi()))).hi();
            levels.push_back({lo,hi,root(pos(s2)),g,int(patterns.size())-1,false});
        };
        auto visit=[&](auto&& self,int start,I cost)->bool{
            if(cost.l>=unit)return true;
            if(patterns.size()>=300)return false;
            p.k=pos(1-cost);p.rho=p.product(C[i])/C[i][i];
            if(quantized&&p.k.h<unit/256&&
               !(p.count==1&&p.b[0].h>=cosines[6].l))return true;
            if(p.rho.h>8*unit)return false;
            patterns.push_back(p);
            // This bound ensures the guard on A cannot omit an opening.
            if((r*(p.rho+1)).h>128*unit)return false;
            for(int m=2;m<=cutoff;++m)record(cosines[m]);
            record(I::raw(cosines[cutoff+1].l,unit));
            I t=root(pos(1-p.k/(C[i][i]*square(1+p.rho)))).lo();
            levels.push_back({t,1,0,0,int(patterns.size())-1,true});
            if(p.count>=3)return true;
            for(int j=start;j<size;++j)if(j!=i){
                I other=0;
                for(int a=0;a<p.count;++a)other+=D[j][p.id[a]]*p.b[a];
                // A positive inverse entry between two contacts would
                // force a cycle in the spherical deletion.
                if(other.l>0)continue;
                for(int m=3;m<=cutoff+1;++m){
                    I b=m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
                    I next=cost+square(b)*D[j][j]+2*b*other;
                    if(next.l>=unit)break;
                    p.id[p.count]=j;p.b[p.count]=b;++p.count;
                    if(!self(self,j+1,next))return false;
                    --p.count;
                }
            }
            return true;
        };
        if(!visit(visit,0,0))return;
        sort(levels.begin(),levels.end(),[](const StepLevel& a,const StepLevel& b){
            return a.lower.l<b.lower.l;
        });
        complete=true;
    }
};
inline const StepList& steps_for(const Mat& C,const Mat& B,int i){
    static vector<StepList> cache(512);
    uint64_t code=i+1;
    AXIS(j)code=code*1000003+uint64_t(C[i][j].l)+(uint64_t(C[j][j].h)>>24);
    code^=code>>28;code*=0x94d049bb133111ebULL;code^=code>>37;
    auto& e=cache[code%cache.size()];
    if(!e.matches(C,B,i))e.build(C,B,i);else ++stair_hits;
    return e;
}
// A wall that is new at q has to miss every edge with both ends
// known at p. Express this in the old Gram, regardless of how many
// incident walls changed between p and q. Also test the filled edges
// at q. The exterior list may be shortened by a lift regression.
inline int filled_edges=0;
inline long long occupied_test=0,occupied_q=0,occupied_old=0,occupied_recip=0;
struct Occupied{
    const Shift& q;
    int i=0,closed=0,old=0;
    Occupied(const Shift& q,int axis):q(q),i(axis){
        if(!filled_edges)return;
        int known=0;
        auto note=[&](int a){
            if(a<n)known|=bit(a);
            else if(q.r.source[a])old|=q.r.source[a]->mask;
        };
        AXIS(k)note(q.ids[k]);
        for(auto& w:q.ext){
            note(w.id);
            AXIS(j)if((w.v[j]/q.length[j]).l>w.s.h)closed|=bit(j);
        }
        if(known!=all)old=0;
    }
    bool misses(const StepPattern& p,I mu,I s,I z)const{
        if(!old||z.l<=0)return true;
        ++occupied_test;
        Vec beta{};
        AXIS(k)if(q.ids[k]<n){
            I a=k==i?mu:I(0);
            for(int j=0;j<p.count;++j)if(p.id[j]==k)a=z*p.b[j];
            beta[q.ids[k]]=a;
        }
        for(auto& w:q.ext)if(w.id<n){
            if(w.z.l<unit/4096)return true;
            // Scaled intervals at this parameter suffice. No division
            // by the possibly tiny reciprocal parameter is needed.
            beta[w.id]=pos((s*w.s-mu*w.v[i]-z*p.product(w.v))/w.z);
        }
        int support=0,large=0;
        AXIS(k)if(beta[k].h>0){
            support|=bit(k);
            if(beta[k].h>=z.l)large|=bit(k);
        }
        I size=square(z);
        EACH(h,old){
            if(large&~bit(h))continue;
            int active=support&~bit(h);
            I total=0;
            const auto& M=res[all^bit(h)].C;
            EACH(k,active){
                total+=beta[k]*dotI(M[k],beta,active);
                if(total.h>=size.l)break;
            }
            if(total.h<size.l){++occupied_old;return false;}
        }
        if(cell_dimension&&q.r.cells.excludes(old,large,[&](int S){
            int use=S&support;
            ++cell_price;
            I sum=0;
            EACH(k,use){
                sum+=beta[k]*dotI(res[S].C[k],beta,use);
                if(sum.h>=size.l)return false;
            }
            return true;
        }))return false;
        return true;
    }
    bool finite(const StepPattern& p,I mu,I s)const{
        if(!filled_edges)return true;
        EACH(j,closed){
            I v=mu*q.CC[i][j]+p.product(q.CC[j]);
            if(v.l>(s*q.length[j]).h){++occupied_q;return false;}
        }
        if(!misses(p,mu,s,1))return false;
        if(filled_edges>=3&&fold){
            Vec b{};b[i]=mu;
            for(int j=0;j<p.count;++j)b[p.id[j]]=p.b[j];
            if(!q.sources(b,1,s)){++other_incompatible;return false;}
        }
        return true;
    }
    i64 trim(const StepPattern& p,i64 least,i64 upper)const{
        if(filled_edges<2||!old||upper<=least||q.ids[i]>=n||!(old&bit(q.ids[i])))return upper;
        auto possible=[&](i64 b){
            I y=I::exact(b);
            return misses(p,pos(1-p.rho*y),root(pos(q.CC[i][i]-p.k*square(y))),y);
        };
        if(possible(upper))return upper;
        ++occupied_recip;
        for(int rep=0;rep<5&&upper>least+1;++rep){
            i64 mid=(least+upper)/2;
            if(possible(mid))least=mid;
            else upper=mid;
        }
        return upper;
    }
};
#include "second_lift.hpp"
#include "exit_height.hpp"
// Find a common length for the entire exterior list. For a disjoint
// opening the reciprocal parameter has a monotone contact with each
// exterior wall. An interval step need only bound its upper endpoint.
inline I stair_floor(const Shift& q,int i,I floor,i64 skip=-1,I cap=1,bool delta=false){
    I best=1;
    bool price_here=return_caps&&cap.h<unit;
    ExitHeight charge{q,i,price_here&&marked_fork()?original_height():cap};
    if(delta)charge.band.set(q,i);
    i64 end=max(skip,floor.l);
    if(end>=unit-1)return floor;
    ++stair_axes;
    for(auto& w:q.ext){
        I a=pos(w.v[i]/q.length[i]);
        if(a.h>w.s.l){
            I t=(w.s.lo()/a.hi()).lo();
            if(w.projected.valid&bit(i)){
                if(w.projected.pivot[i].h<=0)continue;
                if(w.projected.step[i].l>t.l)t=w.projected.step[i].lo();
            }
            if(cap.h<unit){
                bool pure=true;
                AXIS(j)if(j!=i&&!w.b[j].zero())pure=false;
                if(price_here)t=charge.known(t,a,w,pure);
                else if(pure)t=pure_price(t,cap);
            }
            if(t.l<=end)return floor;
            if(t.l<best.l)best=t;
        }
    }
    SideGap side_gap(q,i);
    Occupied ready(q,i);
    auto& data=steps_for(q.CC,q.B,i);
    if(!data.complete)return floor;
    const I d=q.CC[i][i];
    int work=0;
    for(auto& level:data.levels){
        if(level.lower.l>=best.l)break;
        if(level.upper.h<floor.l)continue;
        if(++work>step_limit)return floor;
        ++stair_tried;
        auto& p=data.patterns[level.shape];
        I least_contact=side_gap.minimum_contact(p);
        if(!level.dotted){
            bool possible=true;
            for(auto& w:q.ext){
                I loss=level.mu*w.v[i]+p.product(w.v);
                I delta=level.s*w.s-loss;
                if(w.id==side_gap.i&&delta.h<(least_contact*w.z).l){
                    ++side_lifts;possible=false;break;
                }
                if((loss.zero()&&delta.h<(cosines[3]*w.z).l)||!spectrum(delta,w.z)){
                    possible=false;break;
                }
            }
            if(!possible||!ready.finite(p,level.mu,level.s))continue;
            I t=price_here?charge.bounded(level.lower,p,level.mu,level.s):
                pure_price(level.lower,mixed_cap(p,opening_cap(level.mu,cap)));
            if(price_here&&unit_cap()&&family!='X'){
                I old=pure_price(level.lower,mixed_cap(p,opening_cap(level.mu,cap)));
                if(old.l>t.l)t=old;
            }
            if(t.l<best.l)best=t;
        }else{
            ++stair_dotted;
            i64 upper=min(unit,(I(1)/(1+p.rho)).h);
            if(p.k.l>unit/4096&&floor.l>level.lower.l)
                upper=min(upper,root(pos(d*(1-square(floor.lo()))/p.k.lo())).h);
            i64 least=0;
            if(p.k.h>0&&best.l<unit){
                I r=pos(d*(1-square(best.lo())));
                if(r.l>=p.k.h)continue;
                least=root(r.lo()/p.k.hi()).l;
            }
            for(int it=0;it<step_rounds&&upper>least;++it){
                i64 old=upper;
                for(auto& w:q.ext){
                    I P=w.v[i],L=pos(p.product(w.v)-p.rho*P),R=d*square(w.s)-square(P);
                    if(R.h<=0){upper=0;break;}
                    I y=I::exact(upper);
                    I gap=w.s*root(pos(d-p.k*square(y)))-P-L*y;
                    int m=P.zero()&&L.zero()?3:2;
                    while(m<=cutoff&&gap.l>(cosines[m]*w.z*y).h)++m;
                    I c=cosines[m];
                    if(w.id==side_gap.i&&least_contact.l>c.l){c=least_contact;++side_lifts;}
                    I W=L+c*w.z;
                    upper=min(upper,positive_root(square(w.s)*p.k+square(W),P*W,R,true));
                    if(upper<=least)break;
                }
                if(old==upper)break;
                ++stair_gaps;
            }
            if(second_lifts&&upper>least)upper=SecondLift(q,i,p).limit(upper,least);
            upper=ready.trim(p,least,upper);
            if(upper<=least)continue;
            I t=root(pos(1-p.k*square(I::exact(upper))/d)).lo();
            t=price_here?charge.open(t,p,upper,d):pure_price(t,mixed_cap(p,cap));
            if(t.l<best.l)best=t;
        }
        if(best.l<=end)return floor;
    }
    if(best.l>floor.l)++stair_raised;
    return best;
}
inline void stair_rows(const Shift& q,const Index& fixed,Vec& lower,const Vec& proposed,Data* out){
    Vec f{};
    AXIS(i){
        int w=q.ids[i];
        f[i]=(q.r.s[w]-dotI(q.r.v[w],proposed))/q.r.z[w];
    }
    double H=((1+dotI(q.mult,f))/q.time).mid();
    if(!isfinite(H)||H<.38)return;
    AXIS(i)if(fixed[i]<0){
        double y=dotI(q.UU[i],f).mid();
        double t=(H*y+sqrt(max(0.,1+y*y-H*H)))/(1+y*y);
        if(!isfinite(t)||t>=1.0||y>=H)continue;
        i64 skip=i64(unit*clamp(t-step_margin*.001,0.,1.));
        if(skip>=unit-1||skip+step_width*(unit/1000)<lower[i].l)continue;
        if(step_width&&lower[i].l+step_width*(unit/1000)<skip)continue;
        I a=stair_floor(q,i,lower[i],skip);
        if(a.l>lower[i].l){lower[i]=a;++stair_used;}
        if(out&&opposite_side>=3&&(unit_cap()||(return_caps&&fold))&&q.valid&&lower[i].l+unit/7>=skip){
            I price=stair_floor(q,i,lower[i],skip,fracI(height_per_mille,1000));
            if(price.l>lower[i].l){
                ++return_rows;if(return_caps)++rc_rows;
                q.axis(*out,i,price);
            }
            if(return_caps>=4&&H>y+.025){
                // The point only chooses which extra row to try.
                double residual=clamp(H-y+.012,0.,1.);
                i64 a=i64(unit*sqrt(max(0.,1-residual*residual)));
                if(a>lower[i].l-unit/64){
                    I u=stair_floor(q,i,lower[i],a,fracI(height_per_mille,1000),true);
                    if(u.l>lower[i].l&&u.l<=unit){
                        q.add(*out,1,q.UU[i],root(pos(1-square(u.lo()))));
                        ++delta_rows;
                    }
                }
            }
        }
    }
}
