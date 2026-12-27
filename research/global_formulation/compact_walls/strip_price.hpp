#pragma once
// In an acute polygon of at least five sides, use a corner off
// the base and its end sides. No angle discreteness is needed.
extern int pure_side;
inline int strip_price=0;
inline long long strip_oriented=0,strip_six=0,strip_rows=0;
inline I strip_bound(I h,bool six){
    if(h.l<0||h.l>unit)return 0;
    I y=h.lo(),q=2*y/(1+square(y));
    if(six)q=root(2*q/(1+q));
    return root((1+q)*fracI(1,2)).lo();
}
inline void strip_direction(Data& d,const Wall& a,const Wall& b,int i,int j,I r,bool six,
                            I k,const Vec& axis_i,const Vec& axis_j,bool small){
    ++strip_oriented;
    if(k.h>=unit||a.s.h<=0||b.A[j].h<=0||r.l<=0)return;
    I p=pos(1-square(k)),v=root(p);
    I c=I::exact(max(k.l,(pos(a.A[j]).lo()/a.s.hi()).l));
    if(c.l>=unit-unit/65536||v.l<=unit/256)return;
    // exp(u_left + u_right - L). The angle on the left can be
    // sharpened to the foot on the base of the first opposite.
    I h=(v*root(r)+pos(b.A[i]-k*b.A[j])).lo()/
            (v*(b.A[j]+b.s)).hi();
    h=h*root((1+c)/(1-c));
    I t=strip_bound(h,six);
    if(t.l<=0||t.h>unit)return;
    if(six)++strip_six;
    I l=pos(b.minJ[j]).lo();
    i64 top=b.A[j].l>b.s.h?(b.s.hi()/b.A[j].lo()).h:unit;
    if(small)top=min(top,root(fracI(side==1?2270:side==7?2000:2679,10000)).h);
    if(l.l>top)return;
    I x=I::exact(top),w=root(pos(1-square(t))),z=root(pos(1-square(c)));
    auto low=[&](I x){return x.h<=c.l?(1-c*x)/z:root(pos(1-square(x)));};
    // For X_j in [l,x] the concave minimum on the base lies
    // above its chord. Write that chord as P-Q X_j.
    I P,Q;
    if(x.h<=c.l){P=I(1)/z;Q=P*c;}
    else if(x.h-l.l<=unit/65536){P=low(x).lo();Q=0;}
    else{
        Q=(low(l).lo()-low(x).lo())/(x-l);
        P=low(x).lo()+x*Q;
    }
    d.add(t*axis_i+(v*Q-k*t)*axis_j,v*(P-w));++strip_rows;
}
inline void strip_pair(Data& d,const Wall& a,const Wall& b,int i,int j,I t,I r,bool six){
    bool cap=side&&(((n==9||n==10)&&pure_side)||
                   (fold>=1&&fold<=4&&(ambient()==9||ambient()==10)));
    I k=pos(U[i][j]/roots[j]);
    strip_direction(d,a,b,i,j,r,six,k,U[i],U[j],cap&&!(native&bit(j)));
    strip_direction(d,b,a,j,i,t,six,k,U[j],U[i],cap&&!(native&bit(i)));
}

// A moved vertex q need not maximize F. Keep its height H and
// X=F(U_j) as separate variables. G(X/H) is the lower bound
// on the base, in the normalization F(q)=1.
struct BasePlane{
    I a,b,d;
    bool valid=false;
    BasePlane(I c,I lo,I hi,bool sharper){
        if(c.l<0||c.h>=unit-unit/4096||hi.l<=unit/1024||hi.h>unit)return;
        if(lo.l<0||lo.h>hi.l)return;
        c=c.lo();lo=lo.lo();hi=hi.hi();
        I z=root(1-square(c)),m=(I(1)/z).lo();
        if(hi.h<=c.l){a=m;b=m*c;d=0;valid=true;return;}
        auto value=[&](I x){
            return x.h<=c.l?((1-c*x)/z).lo():root(pos(1-square(x))).lo();
        };
        I j=sharper&&lo.l>unit/5?j_lower(lo):I(0);
        if(hi.h-j.l<=unit/256)j=0;
        b=(value(j)-value(hi))/(hi-j);
        I P=value(hi)+b*hi;
        if(j.l>0){
            I u=root(pos(1-square(lo)));
            d=pos(P-m)*u/(1-u);
            if(d.h>32*unit)return;
        }else{
            b=(m-value(hi))/hi;P=m;d=0;
        }
        a=P+d;
        valid=true;
    }
};
inline int moved_strips=0;
inline long long st_candidates=0,st_fixed=0,st_passes=0,st_issued=0;
