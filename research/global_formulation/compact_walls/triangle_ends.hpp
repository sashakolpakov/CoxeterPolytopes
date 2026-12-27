#pragma once
// At the two other vertices of the marked triangle, all visible
// normals, unit duals and scalar products in their span are unchanged.
// The two hidden coordinates can be eliminated before making LP rows.
inline int triangle_ends=0;
inline long long te_turns=0,te_turn_rows=0,te_present=0,te_same=0;
inline long long te_builds=0,te_levels=0,te_axes=0,te_tried=0,te_contacts=0,te_prices=0,te_raised=0;
inline long long tp_tested=0,tp_gains=0,tp_joint=0,tp_wall=0;
struct TriangleSupport{
    Form best[2]{};
    const Vec& at;
    double value[2]{};
    explicit TriangleSupport(const Vec& at):at(at){}
    void offer(int h,Form f){
        double v=f.eval(at).mid();
        if(v>value[h]){value[h]=v;best[h]=f;}
    }
    void combine(Data& d,const Vec& x,I norm)const{
        I c=cosines[7];
        auto apply=[&](I a,I b){
            if(a.l<=0||b.l<=0)return;
            Form left=a*best[0]+b*best[1];
            I length=root(square(a)+square(b)+2*c*a*b);
            left.at_most(d,length*root(1-fracI(max(8000,prior),10000)));
            if(norm.l>0&&norm.h<unit*999/1000){
                I m=length/root(1-norm);
                d.add(left.v-m*x,left.h-m);
            }
            ++tp_joint;
        };
        apply(1,1);
        double l=value[0]-c.mid()*value[1],r=value[1]-c.mid()*value[0];
        double hi=max(l,r);
        if(isfinite(hi)&&min(l,r)>0&&hi>1.e-7&&abs(l-r)>.02*hi)
            apply(I::exact(i64(clamp(l/hi,0.,1.)*unit)),I::exact(i64(clamp(r/hi,0.,1.)*unit)));
    }
    // Use the very same F(T)=triangle_s-C_0 X_0 for the products
    // with all visible walls. Keep the scale of W throughout.
    void wall(const Wall& w,I C0){
        I g=triangle_s*w.s;
        if(g.l<=unit/1024||w.z.l<=0)return;
        I h;
        if(g.h<w.z.l){
            I r=g.l>(cosines[3]*w.z).h?root(fracI(1,5)):root(fracI(49,80));
            h=root(pos(square(w.z)-square(g)))*r;
        }else if(g.l>w.z.h)h=root(pos(square(g)-square(w.z)));
        else return;
        I f=I(1)/(g*C0);
        offer(0,f*Form{w.s+g*triangle_s-h,w.v});++tp_wall;
    }
};
// h is an upper bound on F(e) of the true unit wall. The coefficient
// squared of the reversed unit tangent on e is K. For a retained
// contact u, the projection onto the two normals has square K/(1-u^2).
inline I triangle_return(I t,I k,I g,I j,I change,I last,const StepPattern* p){
    if(t.l<=0||t.h>=unit||k.l<=0)return t;
    ++tp_tested;
    I h=fracI(55,100),extra=1;
    auto use=[&](I u,bool retained){
        if(u.l>unit){
            I b=root(pos(1-square(I(1)/u.hi())));
            if(b.h<h.h)h=b.hi();
            return;
        }
        if(u.l<=0||u.h>=unit)return;
        I d=pos(1-square(u.lo())),r=u.l>cosines[3].h?root(fracI(1,5)):root(fracI(49,80));
        I b=r*root(d);
        if(b.h<h.h)h=b.hi();
        if(retained&&d.l>unit/2048){
            I second=reverse_cap(k.lo()/d.hi(),r);
            if(second.h<extra.h)extra=second.hi();
        }
    };
    use(g,true);use(j,true);use(change,false);use(last,false);
    if(p)for(int l=0;l<p->count;++l)use(p->b[l],true);
    I price=pure_price(t,I::exact(min(reverse_cap(k,h).h,extra.h)));
    if(price.l>t.l)++tp_gains;
    return price;
}
#include "hidden_gap.hpp"
inline long long tri_sides=0,tri_feet=0;
inline I tri_radius(){return root(1-fracI(max(8000,prior),10000));}
// A point X of the hidden face always has height at least the norm
// of the visible component. For a guaranteed tangent t above some
// point of a base, use the proved floor and a dual unit test.
inline void triangle_base(Data& d,const Vec& x,I norm,I t,int i){
    if(t.l<=0||t.h>unit)return;
    I s=root(pos(1-square(t)));
    d.add(t*U[i],root(fracI(max(8000,prior),10000))-s);
    if(norm.l>unit/128&&norm.h<2*unit)
        d.add(t*U[i]-(I(1)/root(norm).hi())*x,-s);
    ++tri_sides;
}
// On p r_h the known visible side is parallel to the hidden
// directions at p. It closes the far end as well or there must
// be a change. The two feet use the same Y_h=F(U_h).
inline I tri_switch(I a,I c){
    return I::exact(min((a*c).l,root((1+I(1)/c)*fracI(1,2)).l));
}
inline void triangle_feet(Data& d,TriangleSupport& shared,int h,I c,I s,
                          const Wall& W,int i,const Vec& x,I norm,const vector<Wall>& ws){
    if(W.A[i].l<=unit/1024||W.s.l<=0)return;
    I a=W.s/W.A[i];
    if(a.l<=unit/256||a.l>=unit)return;
    a.h=min(unit,a.h);
    I b=s/c;
    triangle_base(d,x,norm,tri_switch(a,c),i);
    auto offer=[&](I t,I r){
        if(r.l<=unit/256)return;
        I k=1-root(pos(1-square(t)-square(r)));
        Form u=(I(1)/r)*Form{k,t*U[i]};
        shared.offer(h,u);
        d.add(t*U[i],k-r*tri_radius());
        if(norm.l>0&&norm.h<unit*999/1000){
            I z=r/root(1-norm);
            d.add(t*U[i]-z*x,k-z);
        }
        ++tri_feet;
    };
    auto lesser=[](I a,I b){return I::raw(min(a.l,b.l),min(a.h,b.h));};
    if(triangle_ends>=6){
        HiddenGap gap(ws,W,h,i,a,b);
        if(gap.search())gap.supports([&](Form f){
            shared.offer(h,f);
            f.at_most(d,tri_radius());
            if(norm.l>0&&norm.h<unit*999/1000){
                I v=I(1)/root(1-norm);
                d.add(f.v-v*x,f.h-v);
            }
        });
    }
    offer(a,lesser(b,pos(1-square(a))/b));
    if((square(a)+square(b)).h>unit)offer(lesser(a,pos(1-square(b))/a),b);
}
struct TriangleEnd{
    int h;
    I a,b,c,m,C0,S0,w,V,Z,rho;
    explicit TriangleEnd(int h):h(h){
        a=h?0:fracI(1,2);b=h?fracI(1,2):I(0);
        c=cosines[7];
        m=I(1)/(1-square(b));
        V=(a+b*c)*m;Z=(c+b*a)*m;
        // The dropped normal has contacts (a,c) with the new
        // hidden basis. Its time is positive at this endpoint.
        w=root(pos(a*V+c*Z-1));
        S0=w/root(1-square(c));
        C0=root(1+square(S0));
        rho=I(1)/C0;
    }
    I added(I g,I j)const{return (square(g)+2*b*g*j+square(j))*m;}
    I offset(I g,I j)const{return S0*(g+b*j)*root(m);}
    I min_time(I g,I j,I dropped)const{return (dropped+V*g+Z*j)/w;}
    struct Offer{
        StepPattern pattern;
        I s,k,off,t,g,j,drop;
    };
    struct Menu{
        vector<Offer> levels;
        bool built=false,complete=false;
    };
    array<Menu,N> options;
    I target=fracI(triangle_ends>=4?991:985,1000).lo();
    static I lower_contact(I delta,I scale){
        int l=2;
        while(l<=cutoff&&delta.l>(cosines[l]*scale).h)++l;
        return cosines[l].lo();
    }
    // The visible contact mu is a strictly increasing function of s.
    // Intersect its range with the entire spectrum. A high label or a
    // disjoint product beyond the finite table stays in the last range.
    static bool visible_band(I& s,I k,const StepPattern& p,int i){
        I mu=root(pos(square(s)+k))/roots[i]-p.rho;
        if(!spectrum(mu,1))return false;
        I lower=lower_contact(mu,1);
        s.l=max(s.l,root(pos(C[i][i]*square(lower+p.rho)-k)).l);
        if(mu.h<cosines[cutoff+1].l){
            int m=cutoff;
            while(m>=3&&mu.h<cosines[m].l)--m;
            s.h=min(s.h,root(pos(C[i][i]*square(cosines[m]+p.rho)-k)).h);
        }
        return s.l<=s.h;
    }
    void build(int i){
        Menu& out=options[i];
        out.built=true;++te_builds;
        const auto& data=steps_for(C,G,i);
        if(!data.complete||w.l<=unit/16||cutoff>16)return;
        auto contact_interval=[](int m){
            return m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
        };
        I bound=target/root(1-square(target));
        for(int f=2;f<=cutoff+1;++f)for(int l=2;l<=cutoff+1;++l){
            I g=contact_interval(f),j=contact_interval(l);
            I cost=added(g,j);
            if(cost.l>=unit)continue;
            I off=offset(g,j);
            // j and dropped cannot both be zero. Such a new wall
            // would be the already assigned visible closing at p.
            for(int r=l==2?3:2;r<=cutoff+1;++r){
                I time=min_time(g,j,cosines[r]);
                if(time.l>bound.h)break;
                if(r==cutoff+1)time.h=bound.h;
                for(const auto& p:data.patterns){
                    I k=pos(p.k-cost);
                    if(!k.h)continue;
                    I s=time;
                    s.h=min(s.h,(bound*root(k)).h);
                    if(s.h<s.l||!visible_band(s,k,p,i))continue;
                    I t=(s.lo()/root(square(s.lo())+k.hi())).lo();
                    if(t.l>=target.l)continue;
                    if(out.levels.size()>=16000){out.levels.clear();return;}
                    out.levels.push_back({p,s,k,off,t,g,j,contact_interval(r)});
                }
            }
        }
        sort(out.levels.begin(),out.levels.end(),[](auto& x,auto& y){return x.t.l<y.t.l;});
        te_levels+=out.levels.size();out.complete=true;
    }
    bool compare(const Offer& e,I& s,const Wall& W,int i,bool refine)const{
        const auto& p=e.pattern;
        I A=C0*W.s,B=pos(W.v[i]/roots[i]);
        if(A.h<=B.l)return false;
        I D=pos(e.off*W.s+p.product(W.v)-p.rho*W.v[i]);
        I contact=A*s-B*root(pos(square(s)+e.k))-D;
        if(!spectrum(contact,W.z))return false;
        if(!refine||B.h>64*unit||A.h>64*unit||D.h>128*unit)return true;
        I y=s.lo();
        I z=A*y-B*root(pos(square(y)+e.k))-D;
        I cost=lower_contact(z,W.z);
        // Any compatible product is at least cost times the scale.
        // Solve A s >= B sqrt(s^2+k) + D + cost z using the
        // most generous endpoints and a positive denominator.
        I L=(D+cost*W.z).lo(),P=A.hi(),Q=B.lo();
        I d=square(P)-square(Q);
        if(d.l<=unit/65536)return true;
        I r=root(pos(square(L)+d*e.k.lo()));
        I gap=(P*L+Q*r);
        if(gap.l>(d*s.hi()).h)return false;
        if(gap.h>32*d.l)return true;
        s.l=max(s.l,(gap/d).l);
        return s.l<=s.h;
    }
    I trial(const vector<Wall>& ws,const Wall& own,int i,I floor){
        Menu& data=options[i];
        if(!data.built)build(i);
        if(!data.complete||floor.l>=target.l)return floor;
        I best=target;
        int tested=0;
        for(const auto& e:data.levels){
            if(e.t.l>=best.l)break;
            if(++tested>220)return floor;
            ++te_tried;
            I s=e.s;
            bool possible=true;
            for(int pass=0;pass<(triangle_ends>=3?3:1);++pass){
                i64 before=s.l;
                if(!compare(e,s,own,i,triangle_ends>=2)){possible=false;break;}
                for(auto& W:ws)if(&W!=&own){
                    if(!compare(e,s,W,i,triangle_ends>=3)){possible=false;break;}
                }
                if(!possible||!visible_band(s,e.k,e.pattern,i)){
                    possible=false;break;
                }
                if(s.l==before)break;
                ++te_contacts;
            }
            if(!possible)continue;
            I t=(s.lo()/root(square(s.lo())+e.k.hi())).lo();
            if(triangle_ends>=5){
                I mu=root(pos(square(s)+e.k))/roots[i]-e.pattern.rho;
                t=triangle_return(t,e.k,e.g,e.j,mu,w*s-V*e.g-Z*e.j,&e.pattern);
            }
            if(t.l<best.l)best=t;
            if(best.l<=floor.l)return floor;
        }
        ++te_raised;
        return best;
    }
    // The known wall either closes this axis or leaves a shadow on
    // the same ray at the new vertex. Only the latter case needs a
    // price for an unknown wall.
    I step(const vector<Wall>& ws,const Wall& W,int i){
        ++te_axes;
        I time=C0*W.s,A=W.A[i];
        if(A.h<=0||time.h<=0)return 0;
        I known=1,missing=1;
        if(time.l<A.h){
            known=(time.lo()/A.hi()).lo();
            if(triangle_ends>=5&&W.z.l>unit/1024){
                I k=pos(square(A)-square(time))/square(W.z);
                known=triangle_return(known,k,triangle_s*W.s/W.z,0,W.beta[i]/W.z,0,nullptr);
            }
        }
        if(A.l<time.h){
            I floor=pos(A.lo()/time.hi()).lo();
            if(floor.l<known.l)missing=trial(ws,W,i,floor);
        }
        return I::exact(min(known.l,missing.l));
    }
    // Along the side of the hidden triangle the visible direction
    // is parallel. If the first walls at its ends differ, two walls
    // are active together somewhere on the side.
    I switch_floor()const{
        return root((1+root(fracI(3,4))/c)*fracI(1,2)).lo();
    }
    // The same new wall at both ends must have finite contacts on
    // both of the old hidden normals. The spatial coefficient on the
    // visible axis must agree in the two vertex frames.
    bool both(const TriangleEnd& other,const Offer& e,I s,I& result)const{
        I d=w*s-V*e.g-Z*e.j;
        d.l=max(d.l,e.drop.l);d.h=min(d.h,e.drop.h);
        if(d.l>d.h||d.l>=unit||!spectrum(d,1))return false;
        I k=pos(e.pattern.k-other.added(e.g,d));
        if(!k.h)return false;
        I y=other.min_time(e.g,d,e.j);
        I A=pos(square(s)+e.k),B=pos(square(y)+k);
        if(A.h<B.l||B.h<A.l||!A.h||!B.h)return false;
        I bound=root(I::exact(min(A.h,B.h))).hi();
        result=(I::exact(max(s.l,y.l))/bound).lo();
        I t=(s.lo()/root(square(s.lo())+e.k.hi())).lo();
        I u=(y.lo()/root(square(y.lo())+k.hi())).lo();
        result=I::exact(max({result.l,t.l,u.l}));
        return true;
    }
    I transverse(const TriangleEnd& other,const vector<Wall>& ws,const Wall& own,int i){
        assert(h==0&&other.h==1);
        ++te_turns;
        I best=I::exact(min(target.l,switch_floor().l));
        I a=C0*own.s,b=other.C0*own.s,B=own.A[i];
        if(B.h<=0)return 0;
        if(max(a.l,b.l)<B.h){
            I price=(I::exact(max(a.l,b.l))/B.hi()).lo();
            if(price.l<best.l)best=price;
        }
        if(min(a.h,b.h)<B.l){++te_present;return best;}
        Menu& data=options[i];if(!data.built)build(i);
        if(!data.complete)return 0;
        int tests=0;
        for(const auto& e:data.levels){
            if(e.t.l>=best.l)break;
            if(++tests>420)return 0;
            I s=e.s,t;
            if(!both(other,e,s,t)||t.l>=best.l)continue;
            if(!compare(e,s,own,i,true))continue;
            bool possible=true;
            for(auto& W:ws)if(&W!=&own&&!compare(e,s,W,i,true)){
                possible=false;break;
            }
            if(!possible||!visible_band(s,e.k,e.pattern,i))continue;
            if(!both(other,e,s,t))continue;
            if(t.l<best.l){best=t;++te_same;}
        }
        return best;
    }
    void strip(Data& d,TriangleEnd& other,const vector<Wall>& ws,const Vec& x,I norm){
        for(auto& w:ws)EACH(i,w.mask){
            I t=transverse(other,ws,w,i);
            if(triangle_ends>=5)triangle_base(d,x,norm,t,i);
            if(t.l<=0||t.l>unit)continue;
            I a=C0-root(pos(1-square(t)));
            d.add(t*U[i],a-S0*root(fracI(1,5)));
            if(norm.l>0&&norm.h<unit*999/1000){
                I v=S0/root(1-norm);
                d.add(t*U[i]-v*x,a-v);
            }
            ++te_turn_rows;
        }
    }
    void impose(Data& d,const vector<Wall>& ws,const Vec& x,I norm,TriangleSupport* shared=nullptr) {
        if(shared){
            shared->offer(h,Form{S0/(1+C0),{}});
            if(h==0)for(auto& W:ws)shared->wall(W,C0);
        }
        for(auto& w:ws)EACH(i,w.mask){
            if(shared)triangle_feet(d,*shared,h,C0,S0,w,i,x,norm,ws);
            I t=step(ws,w,i);
            if(t.l<=0||t.l>unit)continue;
            I a=C0-root(pos(1-square(t)));
            if(shared)shared->offer(h,(I(1)/S0)*Form{a,t*U[i]});
            // The same hidden vector has norm at most sqrt(1/5).
            d.add(t*U[i],a-S0*root(fracI(1,5)));
            if(norm.l>0&&norm.h<unit*999/1000){
                I v=S0/root(1-norm);
                d.add(t*U[i]-v*x,a-v);
            }
            ++te_prices;
        }
    }
};
inline void triangle_end_prices(Data& d,const vector<Wall>& ws,const Vec& hint){
    if(!triangle_ends||!vertical||fold!=7||ws.empty())return;
    Vec x=matvec(C,hint);
    I cost=dotI(hint,x);
    static TriangleEnd q0(0),q1(1);
    TriangleSupport bound(hint);
    auto* support=triangle_ends>=5?&bound:nullptr;
    q0.impose(d,ws,x,cost,support);q1.impose(d,ws,x,cost,support);
    if(support)bound.combine(d,x,cost);
    if(triangle_ends>=4)q0.strip(d,q1,ws,x,cost);
}
