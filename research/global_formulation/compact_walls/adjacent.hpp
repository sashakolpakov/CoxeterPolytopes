#pragma once
// Clear all the walls of a perpendicular component at a new vertex. The
// other component stays fixed, although its closing walls can meet either.
inline int adjacent=0;
inline void adjacent_rows(Data& d,const Wall& small,const Wall& big,int depth){
    if(!side||!adjacent||(small.mask&native)||(small.p->contact&native)||!(big.mask&native))return;
    I side_cost=dotI(big.beta,big.v,all^native);
    Vec V=big.v;
    EACH(j,all^native)V[j]=0;
    EACH(i,small.mask){
        if(small.A[i].l<=0)continue;
        I a=small.s/small.A[i];
        if(a.l>=unit)continue;
        a.h=min(unit,a.h);
        I rho=pos(1-square(a)),A=pos(big.s-a*big.A[i]);
        I net=square(big.z)-side_cost;
        I D=rho*(net+square(big.A[i]))-square(a*big.s-big.A[i]);
        auto clear=[&](I M,I diff,const Vec& w){
            if(M.h<=0)return;
            I u=rho*M,b=square(A);
            I h=I::raw(max(u.l,b.l),max(u.h,b.h));
            I e=absI(diff);
            d.add((a*h)*U[i]+(rho*A)*w,h-root(pos(rho*h*e)));
            // A feasible point also lies on the segment from this corner
            // to the projection. A direct lower radial step may be tighter.
            if(!h.h||(rho*A).l>10*i128(h.h))return;
            I l=(rho.lo()*A.lo()/h.hi()).lo();
            if(l.l>10*unit)return;
            d.add(a*U[i]+l*w,1-root(pos(rho-square(l)*M)));
        };
        EACH(j,big.mask){
            I M=square(big.A[j]);
            I rem=dotI(big.beta,matvec(res[native^bit(j)].C,big.beta,big.p->contact&native&~bit(j)),big.p->contact&native&~bit(j));
            clear(M,D-rho*rem,big.A[j]*U[j]);
        }
        if(adjacent<2||depth<2)continue;
        for(int S=0;S<native;++S){
            int mask=big.p->contact&S;
            if(S&&!mask)continue;
            bool use=true;
            for(int part:res[S].parts)if(!(part&mask)){use=false;break;}
            if(!use)continue;
            Vec u=matvec(res[S].C,big.beta,mask);
            I rem=dotI(u,big.beta,mask);
            I M=pos(dotI(big.beta,V-u,big.p->contact&native));
            clear(M,D-rho*rem,V-u);
        }
    }
}
