#pragma once
// Project a two-distance LP in the reciprocal edge coshes onto xi.
// These are extra rows. Parameters too close to a singular chart
// simply retain the earlier tests, as do all finite openings.
inline int joint=0;
inline long long lower_distances=0,upper_distances=0;
struct AffineLength{
    // r >= a - v.xi, or r <= a - v.xi.
    I a{};
    Vec v{};
    AffineLength()=default;
    AffineLength(I h,const Vec& u,I scale):a(h/scale),v((I(1)/scale)*u){}
};
struct DottedLength{
    int i;
    I k,l,h,L,H,alpha,beta,r,t;
    Vec R{};
    AffineLength low[3],high;
    bool valid=false;
    explicit DottedLength(const Wall& w):i(w.anchor){
        k=root(pos(1-w.p->q));
        if(k.l<unit/20)return;
        R=(I(1)/k)*w.p->residual;
        I c=k*w.y/roots[i];
        if(c.h*200<unit||c.l>=unit)return;
        l=c.lo();h=I::exact(min(unit,c.h));
        L=root(pos(1-square(h)));H=root(pos(1-square(l)));
        if(H.l<unit/20)return;
        // t(c) >= alpha - beta c, by concavity.
        beta=(l+h)/(L+H);alpha=L+h*beta;
        r=I::exact((l.l+h.h)/2);
        t=root(pos(1-square(r)));
        if(t.l<unit/20||r.l<unit/400)return;
        I b=j_lower(L);
        // c X <= l X + H(c-l), or h X + b(c-h).
        low[0]=AffineLength(alpha+l*H,(1+l)*U[i],beta+H);
        low[1]=AffineLength(alpha+h*b,(1+h)*U[i],beta+b);
        // The uniform height bound refers to the original unit wall.
        I cap=unit_cap()?fracI(height_per_mille,1000):I(1);
        low[2]=AffineLength(alpha,U[i]+h*R,beta+cap/k);
        // r c + t t(c) <= 1, and t(c) >= X + c R.xi.
        high=AffineLength(1,t*(U[i]+l*R),r);
        valid=true;
    }
};
// Combine the two circle equations with the contact product before
// replacing either by its rectangular relaxation. No auxiliary norm
// or numerical LP objective enters this support.
inline int curves=0;
inline long long curve_lo=0,curve_hi=0,curve_short=0,curve_mix=0;
template<class Emit> inline void circle_price(const DottedLength& x,const DottedLength& y,
                                           I K,I A,I B,I value,bool lower,Emit emit){
    auto edge=[&](I a,I b,I v,I rem){
        // a*r + b*s + rem*r*s <= v (or >= v for an upper contact).
        ++(lower?curve_lo:curve_hi);
        if(!rem.h&&!rem.l){emit(a,b,v,lower);return;}
        bool cross=lower?rem.l<0:rem.l>=0;
        for(int p:{0,1}){
            I u=p?x.h:x.l,w=(p^cross)?y.h:y.l;
            emit(a+rem*w,b+rem*u,v+rem*u*w,lower);
        }
    };
    if(!lower){
        // Product of the two nonnegative lower chords. Only one
        // bilinear coefficient is left. Both corner planes are valid.
        I rem=(value-x.beta*y.beta).hi();
        edge(A+x.beta*y.alpha,B+x.alpha*y.beta,x.alpha*y.alpha-K,rem);
        return;
    }
    // For c in [-1,1] the Hessian of
    //  (lambda*(1-r^2)+(1-s^2)/lambda)/2 - c*r*s
    // is negative semidefinite. Choose lambda for contact at (m,q).
    I g=value.lo(),c=I::exact(clamp(g.l,-unit,unit));
    auto plane=[&](I m,I q,I t,I u){
        if(t.l<unit/32||u.l<unit/32)return;
        I a=m*u/t,b=q*t/u;
        edge(A+a+c*q,B+b+c*m,t*u+a*m+b*q+c*m*q-K,g-c);
    };
    plane(x.r,y.r,x.t,y.t);
    if(curves>=2&&(x.h-x.l+y.h-y.l).h>unit/20){
        plane(x.l,y.h,x.H,y.L);
        plane(x.h,y.l,x.L,y.H);
    }
}
// The lower bound X >= tanh(L/2) also bounds r=sech L from
// below by a line in X. The sole possible interior minimum of
// r + weight*sqrt((1-r)/(1+r)) is at the chosen m <= 1/2.
inline AffineLength radial_support(const DottedLength& x){
    I m=I::exact(min(x.r.l,unit/2));
    I k=(1+m)*root(pos(1-square(m)));
    I a=m+(1-square(m)),b=x.h+k*x.L/(1+x.h);
    ++curve_short;
    return AffineLength(I::exact(min(a.l,b.l)),k*U[x.i],1);
}
template<class Emit> inline void length_relations(const Wall& a,const Wall& b,
        const DottedLength& x,const DottedLength& y,I delta,Emit reduce){
    I K=pos(U[x.i][y.i]/roots[y.i]);
    I A=pos(x.R[y.i]/roots[y.i]),B=pos(y.R[x.i]/roots[x.i]);
    I P=dotI(x.R,matvec(G,y.R));
    I product=a.z*b.z;
    if(product.h<=0)return;
    I lo=pos(delta.lo()/product.hi()).lo();
    if((delta.l>0||separate_support(a,b))&&lo.l<unit/2)lo=fracI(1,2);
    if(lo.l>8*unit)lo=8;
    I Glo=P+lo/(x.k*y.k);
    if(curves){
        circle_price(x,y,K,A,B,Glo,true,reduce);
        if(product.l>0&&delta.h<product.l)
            circle_price(x,y,K,A,B,P+delta.hi()/product.lo()/(x.k*y.k),false,reduce);
        return;
    }
    // A tangent above t(c)t(d). The Hessian is negative semidefinite.
    I C=x.r*y.t/x.t,D=y.r*x.t/y.t;
    I V=x.t*y.t+C*x.r+D*y.r-K;
    for(int p:{0,1}){
        // If the sign is uncertain use the lower endpoint first.
        I g=Glo.lo();
        I u=p?x.h:x.l,v=(p^(g.l<0))?y.h:y.l;
        reduce(A+C+g*v,B+D+g*u,V+g*u*v,true);
    }
    if(product.l<=0||delta.h>=product.l)return;
    I hi=delta.hi()/product.lo();
    I g=(P+hi/(x.k*y.k)).hi();
    for(int p:{0,1}){
        I s=p?x.H:x.L,t=p?y.H:y.L;
        I z=t*x.alpha+s*y.alpha-s*t-K;
        for(int q:{0,1}){
            I u=q?x.h:x.l,v=(q^(g.l>=0))?y.h:y.l;
            reduce(A+t*x.beta+g*v,B+s*y.beta+g*u,z+g*u*v,false);
        }
    }
}

inline void joint_rows(Data& d,const Wall& a,const Wall& b,I delta){
    if(!a.p->dotted||!b.p->dotted||(a.mask&b.mask))return;
    if(a.y.h-a.y.l+b.y.h-b.y.l<unit/2000)return;
    DottedLength x(a),y(b);
    if(!x.valid||!y.valid)return;
    if(curves){
        x.low[0]=radial_support(x);
        y.low[0]=radial_support(y);
    }
    auto reduce=[&](I a,I b,I v,bool lower){
        // We have a*c+b*d <= v for lower, >= v otherwise.
        if(lower){
            a=a.lo();b=b.lo();
            if(a.l<0){v-=a*x.h;a=0;}
            if(b.l<0){v-=b*y.h;b=0;}
            for(int i=0;i<3;++i){
                for(int j=joint>=3?0:i;j<(joint>=3?3:i+1);++j){
                    auto& s=x.low[i];auto& t=y.low[j];
                    d.add(a*s.v+b*t.v,a*s.a+b*t.a-v);
                    ++lower_distances;
                }
            }
        }else{
            a=a.hi();b=b.hi();
            if(a.l<0){v-=a*x.l;a=0;}
            if(b.l<0){v-=b*y.l;b=0;}
            auto& s=x.high;auto& t=y.high;
            d.add((-a)*s.v-b*t.v,v-a*s.a-b*t.a);
            ++upper_distances;
        }
    };
    length_relations(a,b,x,y,delta,reduce);
}
