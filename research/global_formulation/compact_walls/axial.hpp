#pragma once
// Two walls whose contacts at the original vertex have one location
// apiece. Keep the heavy-bond cap and both perpendicular feet coupled to
// the very same two unknown wall distances.
inline int axial=0;
inline long long axial_rows=0;
struct AxisBand{
    I lo,hi;
    bool tail;
    i64 price;
};
inline vector<AxisBand> axial_table[N][N];
inline i64 axial_price(I k,I L,I cap,int steps){
    // alpha >= beta are the two reciprocal coshes. If g >= L, then
    // sqrt((1-alpha^2)(1-beta^2)) >= k + L alpha beta.
    I h=fracI(height_per_mille,1000);
    I a=I::exact(min(h.h,cap.h)),b=I::exact(max<i64>(0,cap.h-a.h));
    i64 limit=root(pos((1-k)/(1+L))).h;
    i64 best=2*unit;
    for(int j=0;j<steps;++j){
        I x=I::exact(i64(i128(limit)*j/steps));
        I y=I::exact(i64(i128(limit)*(j+1)/steps));
        I left=1-square(x)+square(L*x);
        I right=1-square(x)-square(k);
        if(right.h<0)continue;
        I mixed=k*L*x;
        I den=mixed+root(pos(square(mixed)+left*pos(right)));
        i64 at=unit;
        if(den.l>right.h)at=(right.hi()/den.lo()).h;
        if(at<x.l)continue;
        I A=I::exact(at);
        I T=root(pos(1-square(A))).lo(),U0=root(pos(1-square(y))).lo();
        I near=I::exact(max((U0-a*y).l,j_lower(U0).l));
        I p=T+U0-a*A-b*y;
        I q=(1+k)*near;
        I f=j_lower(T)+near;
        best=min(best,max({p.l,q.l,f.l}));
    }
    return best;
}
inline void axial_pair(Data& d,const Wall& a,const Wall& b,I delta){
    if(height_per_mille>=1000||height_per_mille<=0||!axial||!use_cap||!use_face||!simple_faces||n<9||
       countbits(a.p->contact)!=1||countbits(b.p->contact)!=1)return;
    int i=first(a.p->contact),j=first(b.p->contact);
    if(i==j)return;
    if(i>j)swap(i,j);
    I k=(U[i][j]/roots[j]).lo();
    if(k.l<=0||k.l>=unit)return;
    auto& table=axial_table[i][j];
    if(table.empty()){
        auto insert=[&](I lo,I hi,I cap,bool tail=false){
            i64 p=axial_price(k,lo.lo(),cap,axial);
            table.push_back({lo.lo(),hi.hi(),tail,p});
        };
        I h=fracI(height_per_mille,1000);
        insert(0,0,2*h);
        insert(cosines[3],cosines[3],root(fracI(49,80)));
        for(int m=4;m<=7;++m){
            I c=cos_label(m);
            insert(c,m==7?I(1):c,root(pos((2-2*c)*projected_cost(n-2))));
        }
        constexpr int steps=12;
        auto tangent=[](I x){return (1+square(x))/(1-square(x));};
        for(int s=1;s<=steps;++s){
            I r=h*s/steps;
            insert(tangent(h*(s-1)/steps),tangent(r),2*r);
        }
        insert(tangent(h),0,2*h,true);
    }
    I z=a.z*b.z;
    i64 p=2*unit;
    for(auto& part:table){
        if(delta.h<(part.lo*z).l)continue;
        if(!part.tail&&delta.l>(part.hi*z).h)continue;
        p=min(p,part.price);
    }
    if(p>distinct_price[i][j].l){
        d.add(U[i]+U[j],I::exact(p));
        ++axial_rows;
    }
}
