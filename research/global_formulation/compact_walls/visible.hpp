#pragma once
// Keep a common upper bound on the two heights of sides beyond p.
// This strengthens the five-corner inequality when the heights are small.
inline int visible=0;
inline long long visible_cuts=0,visible_tests=0;
inline I sky_price(int i,int j,I cap,int sides=5){
    constexpr int bins=128;
    int k=int(cdiv(i128(max<i64>(1,cap.h))*bins,unit));
    if(k>=bins)return 0;
    if(i>j)swap(i,j);
    static map<int,I> cache;
    int id=((i*N+j)*bins+k)*2+(sides==6);
    if(auto it=cache.find(id);it!=cache.end())return it->second;
    I a=fracI(k,bins),K=pos(U[i][j]/roots[j]).lo();
    I r=root((1+K)/(1-K));
    i64 lo=0,hi=unit;
    for(int pass=0;pass<26;++pass){
        i64 mid=(lo+hi)/2;
        I z=I::exact(mid),P=pos(1-square(z));
        I h=root(pos((1-K)*P/2));
        // Half the old angle, one mean bound at the two next
        // vertices, one at the two end vertices of the hidden arc.
        I p=1,q=z*r;
        auto times=[&](I A,I B){
            I v=p*A-q*B;
            q=q*A+p*B;p=v;
        };
        times(a*h,z*root(square(z)+square(a)+square(h)));
        I prod=P/2;
        if(square(a).h<prod.l)prod=a*root(pos(P-square(a)));
        times(prod,z);
        if(sides==6)times(1,z);
        // No precision assumption on bisection. Each new upper
        // endpoint is independently rejected by the negative sign.
        if(q.h<0)hi=mid;
        else lo=mid;
    }
    return cache[id]=root(pos(1-square(I::exact(hi)))).lo();
}
inline I visible_price(const Wall& a,const Wall& b,int i,int j,I t,I r,I X,I Y,int sides){
    if(!visible||t.l<=0||r.l<=0)return 0;
    auto upper=[&](const Wall& w,int k,I rho,I lower){
        I hi=1;
        I h=pos(w.s-lower.lo()*w.A[k].lo());
        if(h.h<root(rho).l)hi=(h.hi()/root(rho).lo()).hi();
        if(unit_cap()&&!(w.p->contact&~(bit(i)|bit(j))))
            hi=I::exact(min(hi.h,fracI(height_per_mille,1000).h));
        return hi.h;
    };
    I h=I::exact(max(upper(a,i,t,X),upper(b,j,r,Y)));
    ++visible_tests;
    return sky_price(i,j,h,sides);
}
