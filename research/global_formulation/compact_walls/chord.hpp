#pragma once
// Eliminate the length of an assigned edge from comparisons at its far end.
// (b H - a Y)(X,t) is affine in X when t is fixed. Its infimum over
// the same closed length interval for every X is therefore concave.
inline int chord=0;
inline long long chord_rows=0;
struct EndChord {
    I lo,hi,t,tl,th; // endpoints in the reciprocal cosh and the tanh interval
    I x;
    bool valid=false;
    EndChord()=default;
    EndChord(I rho,I tangent,I height=I::raw(0,unit)){
        if(rho.l<unit/2048||rho.h>=unit||rho.h-rho.l<unit/1000000)return;
        lo=rho.lo();hi=rho.hi();t=tangent;
        tl=root(pos(1-square(hi)));th=root(pos(1-square(lo)));
        i64 a=max(height.l,j_lower(t.lo()).l),b=min(height.h,t.h);
        if(b-a<unit/1000000)return;
        x=I::raw(a,b);
        valid=true;
    }
    I at(I X,I b,I a)const{
        I A=b+a*X, B=b*X+a;
        // Lower bounds at the two ends. The values for t and rho
        // correspond to each other via the original interval.
        I L=(A-B*tl)/hi,U=(A-B*th)/lo;
        i64 m=min(L.l,U.l);
        if(A.h>0&&(A*tl-B).l<=0&&(A*th-B).h>=0){
            // If the stationary point is a minimum its value is
            // sqrt(A^2-B^2). A nonpositive A needs endpoints only.
            m=min(m,root(pos((square(b)-square(a))*(1-square(X)))).l);
        }
        return I::exact(m);
    }
    // bH-aY <= r + w.xi. H>0, Y>0. All lower bounds are
    // calculated before taking the chord.
    void add(Data& rows,int i,I b,I a,I r,const Vec& w)const{
        if(!valid||absI(b).h>128*unit||absI(a).h>128*unit)return;
        I l=x.lo(),h=x.hi();
        I L=at(l,b.lo(),a.hi()),H=at(h,b.lo(),a.hi());
        // Use the undivided inequality if this height interval is small.
        I width=h-l;
        I scale=1;
        while(scale.h<1024*unit&&i128(scale.h)*width.l<i128(unit)*unit/2)scale=2*scale;
        rows.add((scale*width)*w+(scale*(L-H))*::U[i],
                 scale*(h*L-l*H-width*r));
        ++chord_rows;
    }
};
