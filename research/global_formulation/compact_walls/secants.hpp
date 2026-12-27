#pragma once
// The original squared Klein norm is also bounded below. Keep it
// through the change of origin, including the term 1-E.
inline int prior=0,secants=0;
#include "products.hpp"
inline long long secant_original=0,secant_other=0,secant_mixed=0;
// Orthogonal coordinates for the same vector, in any elimination order.
// On deleting i from S the change in f_S' C_S f_S is Z_i squared.
// Two independent interval enclosures come from f and from X.
inline int frames=0;
inline long long frame_count=0,frame_tighter=0;
inline void frame_rows(Data& d,const Vec& X,const Vec& f,I bound){
    if(!frames)return;
    Vec u{};
    AXIS(i)u[i]=roots[i]*X[i];
    for(int pass=0;pass<frames;++pass){
        int pending=all;
        Vec row{};
        I rhs=bound;
        while(pending){
            int i=first(pending);
            if(pass==1)i=31-countl_zero(unsigned(pending));
            if(pass>=2){
                EACH(j,pending){
                    i64 a=X[i].h-X[i].l,b=X[j].h-X[j].l;
                    if(pass==2?b<a:b>a)i=j;
                }
            }
            const Vec& inv=res[pending].C[i];
            if(inv[i].l<=0)return;
            I h=root(inv[i]);
            Vec v=(I(1)/h)*inv;
            I direct=dotI(v,f,pending),byX=u[i];
            EACH(j,pending){
                EACH(k,graph[j]&~pending)byX+=inv[j]*G[j][k]*u[k];
            }
            byX=byX/h;
            I z=I::raw(0,unit);
            z.l=max({z.l,direct.l,byX.l});
            z.h=min({z.h,direct.h,byX.h});
            if(z.l>z.h){d.impossible=true;return;}
            if(z.l>direct.l||z.h<direct.h)++frame_tighter;
            I a=z.lo(),b=z.hi();
            rhs+=a*b;
            EACH(j,pending)row[j]+=(a+b)*v[j];
            pending^=bit(i);
        }
        d.add(row,rhs);
        ++frame_count;
    }
}
inline void at_origin(Data& d,const Vec& X,const Vec* f=nullptr,const Vec* hint=nullptr){
    if(!prior||!secants)return;
    I b=fracI(prior,10000);
    Vec price{};
    AXIS(i)price[i]=roots[i]*X[i].hi();
    d.add(price,b);++secant_original;
    if(!f||secants<3)return;
    Vec v{}; I cost=b;
    AXIS(i){
        I l=X[i].lo(),h=X[i].hi(),a=(*f)[i].lo(),c=(*f)[i].hi();
        // f_i X_i <= h f_i + a X_i - ah or l f_i + c X_i - cl.
        bool other=false;
        if(hint){
            double y=dotI(U[i],*hint).mid(),x=(*hint)[i].mid();
            other=(h.mid()-l.mid())*x+(a.mid()-c.mid())*y>
                a.mid()*h.mid()-c.mid()*l.mid();
        }
        if(other){a=c;h=l;}
        v=v+(roots[i]*a)*U[i];v[i]+=roots[i]*h;
        cost+=roots[i]*a*h;
    }
    d.add(v,cost);++secant_mixed;
    frame_rows(d,X,*f,b);
}
