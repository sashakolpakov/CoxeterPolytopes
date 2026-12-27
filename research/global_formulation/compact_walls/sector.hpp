#pragma once
// Radius and direction of a point obtained by clearing the two
// succeeding walls. Work throughout in the original released plane.
inline int radial=0;
inline long long radial_rows=0;
struct Sector{
    int i,j;
    I K;
    Vec ra,rb;
    struct XY{I a,b;};
    XY x,y;
    XY coeffs(const Vec& v)const{
        return {roots[i]*pos(dotI(G[i],v)),roots[j]*pos(dotI(G[j],v))};
    }
    Sector(int a,int b,const Vec& u,const Vec& v):i(a),j(b),
        K(pos(U[a][b]/roots[b])),ra(U[i]),rb(U[j]),x(coeffs(u)),y(coeffs(v)){}
    XY point(I l,I m)const{
        return {l*x.a+m*y.a,l*x.b+m*y.b};
    }
    I cosup(I a,I b)const{
        // a/|a U_i+b U_j| is increasing in a and decreasing in b.
        if(!a.h)return 0;
        if(!b.l)return 1;
        I u=a.hi(),v=b.lo();
        I norm=root(square(u)+2*K.lo()*u*v+square(v));
        if(!norm.l)return 1;
        return I::exact(min(unit,(u/norm.lo()).h));
    }
    void price(Data& d,XY span,I h)const{
        if(h.h>=unit)return;
        I radius=root(pos((1-h.hi())/(1+h.hi()))).lo();
        I a=cosup(span.a,span.b),b=cosup(span.b,span.a);
        if(!a.l&&!b.l)return;
        d.add(a*ra+b*rb,radius);++radial_rows;
    }
};
inline void radial_pair(Data& d,const Wall& a,const Wall& b,int i,int j,
                        const Vec& u,const Vec& v,I t,I r,I h,I D){
    if(!radial||t.l<=0||r.l<=0)return;
    Sector S(i,j,u,v);
    I s=a.s,p=b.s;
    I den=root((square(s)+t)*(square(p)+r));
    I k=S.K.lo();
    if(den.h>0){
        I z=pos(s*p-h).lo()/den.hi();
        if(z.l>k.l&&z.l<unit)k=z.lo();
    }
    if(k.l>=unit)return;
    I base=(1-k)/(1+k);
    I peak=(1-k)/square(root(2)+root(1+k));
    I q=0;
    auto reduce=[](I& x,I num,I denom){
        if(denom.l>0&&num.h<denom.l){
            I value=pos(num.hi()/denom.lo());
            if(value.h<x.h)x=value.hi();
        }
    };
    if(D.h>=0){
        I g=0,norm=root(t*r);
        if(norm.h>h.l)g=pos(h.lo()/norm.hi()).lo();
        I bound=(base*(1-g)/(1+g)).hi();
        I l=r*s+h*p,m=t*p+h*s;
        I B=l*s+m*p;
        reduce(bound,D.hi(),pos(D)+B);
        q=bound;
        if(D.l>0)S.price(d,S.point(l,m),root(pos(bound)));
    }
    if(D.l<=0){
        I bound=peak.hi();
        I A=r*s+h*p,B=t*p+h*s;
        I e=1,f=1;
        reduce(e,pos(-D)*r,square(A));
        reduce(f,pos(-D)*t,square(B));
        if(min(e.h,f.h)<bound.h)bound=I::exact(min(e.h,f.h));
        if(D.h<0){
            auto a0=S.point(r,h),b0=S.point(h,t);
            S.price(d,a0,root(pos(e)));
            S.price(d,b0,root(pos(f)));
            if(radial>=2){
                Sector::XY span{either(a0.a,b0.a),either(a0.b,b0.b)};
                S.price(d,span,root(pos(bound)));
            }
        }
        q=I::exact(max(q.h,bound.h));
    }
    I z=root(pos(q));
    if(z.h>=unit)return;
    I radius=root(pos((1-z.hi())/(1+z.hi()))).lo();
    auto bounds=[&](const Wall& a,int i){
        i64 top=a.A[i].l>a.s.h?(a.s.hi()/a.A[i].lo()).h:unit;
        return I::raw(a.minJ[i].l,max(a.minJ[i].l,top));
    };
    angle_rows(d,i,j,radius,bounds(a,i),bounds(b,j));++radial_rows;
}
