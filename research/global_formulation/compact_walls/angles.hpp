#pragma once
#include <map>
// An angle-sum lower bound for the squared projection of x onto the
// two released axes. No Coxeter condition on the polygon itself.
inline int corners=0;
inline long long six_angles=0;
inline Mat at_five{},at_six{};
inline I angular_floor(I k,int sides){
    I r=root((1+k)/(1-k));
    // If the imaginary part of (1+i z r)^2 (1+i z/r)
    // (1+i z)^(sides-3) is negative, the sum of the arguments exceeds pi.
    i64 lo=0,hi=unit;
    for(int it=0;it<32;++it){
        i64 mid=(lo+hi)/2;
        I q=square(I::exact(mid));
        I a=1-q*(square(r)+2),b=2*r+I(1)/r-q*r;
        I test=sides==5?2*a+(1-q)*b:(3-q)*a+(1-3*q)*b;
        if(test.h<0)hi=mid;
        else lo=mid;
    }
    return root(pos(1-square(I::exact(hi)))).lo();
}
inline void setup_angles(){
    if(!corners)return;
    AXIS(i)for(int j=0;j<i;++j){
        I k=pos(U[i][j]/roots[j]).lo();
        at_five[i][j]=at_five[j][i]=angular_floor(k,5);
        at_six[i][j]=at_six[j][i]=angular_floor(k,6);
    }
}
inline Mat* collecting=nullptr;
inline void angle_rows(Data& d,int i,int j,I radius,I Xi,I Xj){
    if(collecting){
        auto& b=(*collecting)[max(i,j)][min(i,j)];
        if(radius.l>b.l)b=radius.lo();
    }
    I k=pos(U[i][j]/roots[j]);
    d.add(U[i]+U[j],(1+k.lo())*radius);
    auto chord=[&](int i,int j,I x){
        I l=x.lo(),h=I::exact(min(radius.l,x.h));
        if(l.l>=h.h)return;
        I b=pos(1-square(k));
        I low=root(b*pos(square(radius)-square(l))).lo();
        I high=root(b*pos(square(radius)-square(h))).lo();
        // With h=radius the chord continues below the zero axis.
        d.add((h-l)*U[i]+(low-high-k.lo()*(h-l))*U[j],h*low-l*high);
    };
    chord(i,j,Xj);chord(j,i,Xi);
}

// Keep both endpoint angles. For four sides retain the last cosine
// as well. Integer downward bins are used only for reusing bounds.
inline long long corner_rows=0;
inline I corner_price(int i,int j,I last,I tilt,bool disjoint){
    int a=min(i,j),b=max(i,j);
    constexpr int steps=128;
    int l=disjoint?steps:int(min<i64>(steps-1,max<i64>(0,last.l/(unit/steps))));
    int m=int(min<i64>(steps*2,max<i64>(0,tilt.l/(unit/steps))));
    if(!m&&l==steps)return at_five[a][b];
    if(!m&&!l&&!U[a][b].h)return 0;
    static std::map<int,I> prices;
    int key=((a*N+b)*(steps+1)+l)*(2*steps+1)+m;
    if(auto it=prices.find(key);it!=prices.end())return it->second;
    I k=pos(U[a][b]/roots[b]).lo(),v=fracI(m,steps);
    I r=root((1+k)/(1-k));
    I f=disjoint?I(1):root(fracI(steps+l,steps-l));
    i64 lo=0,hi=unit;
    for(int it=0;it<26;++it){
        i64 mid=(lo+hi)/2;
        I q=square(I::exact(mid));
        I A=1-q*(square(r)+2),B=2*r+I(1)/r-q*r;
        I u=A-q*f*B,y=B+f*A;
        I w=y+v*u;
        if(disjoint)w+=u-q*v*y;
        if(w.h<0)hi=mid;
        else lo=mid;
    }
    I bound=root(pos(1-square(I::exact(hi)))).lo();
    prices.emplace(key,bound);
    return bound;
}
// At a right angle the split is fixed by X_i and X_j, so a small
// value of either demands a bigger price on the other. Keep a rational
// certificate of the side of 2*pi (not just the side of pi).
inline long long mixed_rows=0;
inline I mixed_price(I small,I last,I tilt,bool disjoint){
    constexpr int steps=64;
    int a=int(min<i64>(steps,cdiv(i128(small.h)*steps,unit)));
    if(a<=0||a>steps/2)return 0;
    int b=disjoint?steps:int(min<i64>(steps-1,max<i64>(0,last.l/(unit/steps))));
    int c=int(min<i64>(steps*2,max<i64>(0,tilt.l/(unit/steps))));
    static map<int,I> saved;
    int key=(a*(steps+1)+b)*(2*steps+1)+c;
    if(auto j=saved.find(key);j!=saved.end())return j->second;
    I y=fracI(a,steps),v=fracI(c,steps);
    I f=disjoint?I(1):root(fracI(steps+b,steps-b));
    i64 lo=0,hi=unit;
    for(int it=0;it<20;++it){
        i64 mid=(lo+hi)/2;
        I x=I::exact(mid),u=x*y;
        I q=1-square(x)-square(y);
        // With z^2=q, the argument of (u+iz)^3 is greater than pi.
        if(q.l<=3*square(u).h){hi=mid;continue;}
        I A=u*(square(u)-3*q),B=3*square(u)-q;
        auto times=[&](I slope){
            I t=A-q*slope*B;
            B+=slope*A;A=t;
        };
        times(v);times(v);times(f);times(f);
        if(disjoint){times(1);times(1);}
        if(B.l>0)lo=mid;
        else hi=mid;
    }
    return saved[key]=I::exact(lo);
}
inline void corner_pair(Data& d,const Wall& a,const Wall& b,int i,int j,
                        int S,I t,I r,I h,I D){
    if(corners<3||t.l<=0||r.l<=0)return;
    bool disjoint=D.h<0;
    // A lower bound g<1 on the last normalized contact is valid in
    // either case. For >=5 sides two arctans replace arctan(z f).
    // For an uncertain case use g=0, valid with either alternative.
    I last=0;
    if(D.l>0&&h.l>0)last=pos(h.lo()/root(t*r).hi()).lo();
    auto price=[&](const Wall& c,int k,I sigma){
        I co=0;
        if(c.p->contact&(S|bit(k))){
            auto& L=res[S|bit(k)].C;
            I den=root(pos(L[k][k]*sigma));
            if(den.h>0){
                co=pos(dotI(c.beta,L[k],c.p->contact&(S|bit(k)))).lo()/den.hi();
                co=I::exact(min(unit,co.l));
            }
        }
        return (co+co*square(co)/6)/2;
    };
    I tilt=price(a,j,t)+price(b,i,r);
    if(corners>=4&&U[i][j].zero()){
        auto cross=[&](const Wall& w,int k,int m){
            I top=w.A[k].l>w.s.h?(w.s.hi()/w.A[k].lo()).hi():I(1);
            if(side==1&&n>=9&&n<=10&&energy_limit>=9000&&!(native&bit(k))){
                I extra=root(fracI(energy_limit-7730,10000));
                if(extra.h<top.h)top=extra.hi();
            }
            I cost=mixed_price(top,last,tilt,disjoint);
            if(cost.l>0){d.add(U[m],cost);++mixed_rows;}
        };
        cross(a,i,j);cross(b,j,i);
    }
    if(disjoint&&tilt.l<unit/128)return;
    I radius=corner_price(i,j,last,tilt,disjoint);
    if(radius.l<=0)return;
    auto bounds=[&](const Wall& w,int k){
        i64 top=w.A[k].l>w.s.h?(w.s.hi()/w.A[k].lo()).h:unit;
        return I::raw(w.minJ[k].l,max(top,w.minJ[k].l));
    };
    angle_rows(d,i,j,radius,bounds(a,i),bounds(b,j));++corner_rows;
}
