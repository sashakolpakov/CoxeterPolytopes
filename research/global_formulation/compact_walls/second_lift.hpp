#pragma once
// A dotted opening at a shifted vertex of the projected chamber.
// Its reciprocal is shared by every exterior wall and its attachment
// is the same for the entire interval test.
inline int second_lifts=0;
inline long long sl_cases=0,sl_blocked=0,sl_trims=0,sl_triangle=0,sl_choices=0,sl_tail=0;
struct ExtensionLevels{
    int role=0,limit=0;
    vector<I> levels[4][4];
    void prepare(){
        if(role==fold&&limit==cutoff)return;
        assert(classes>=1&&classes<=4);
        role=fold;limit=cutoff;
        for(int i=0;i<classes;++i)for(int j=0;j<classes;++j){
            auto& list=levels[i][j];list.clear();
            for(int m=2;m<=cutoff+1;++m){
                if(marked_fork()&&m<=cutoff&&fork_null(i,j,m))continue;
                I g=(cosines[m]+correction[i][j])/norm_factor[i][j];
                // The last range extends to infinity, even if its
                // initial point misses the projected spectrum.
                if(m>cutoff||spectrum(g,1))list.push_back(g);
            }
        }
    }
    I next(int kind,int kinds,I gap,I scale,I base)const{
        if(!kinds)return base;
        i64 best=16*unit;
        EACH(t,kinds){
            const auto& e=levels[kind][t];
            for(size_t j=0;j<e.size();++j){
                I g=e[j];
                if(j+1==e.size())++sl_tail;
                else if(g.h<base.l||(g*scale).h<gap.l)continue;
                best=min(best,max(g.l,base.l));break;
            }
        }
        return I::exact(best);
    }
};
inline i64 lifted_root_upper(I D,I k,I s,I P,I residual,I z,I g,i64 old){
    I M=residual+z*g;
    if(min({D.l,k.l,s.l,P.l,M.l})<0||s.h>32*unit||P.h>48*unit||M.h>80*unit)return old;
    I R=D*square(s)-square(P);
    if(R.h<=0)return 0;
    I A=square(s)*k+square(M),B=P*M;
    if(A.h>8192*unit||R.h>4096*unit)return old;
    return min(old,positive_root(A,B,R,true));
}
struct SecondLift{
    const Shift& q;
    int i;
    I D;
    const StepPattern& p;
    static inline ExtensionLevels list;
    SecondLift(const Shift& q,int i,const StepPattern& p):q(q),i(i),D(q.CC[i][i]),p(p){}
    i64 through_triangle(i64 top,i64 least)const{
        I s=triangle_s*q.time;
        I P=triangle_s*q.mult[i];
        I L=pos(triangle_s*p.product(q.mult)-p.rho*P);
        // Vectors perpendicular to the pair have strictly positive
        // product magnitude with the old triangular wall.
        for(int r=0;r<second_lifts&&top>least;++r){
            I y=I::exact(top);
            I gap=s*root(pos(D-p.k*square(y)))-P-L*y;
            int m=3;
            while(m<=cutoff&&gap.l>(cosines[m]*y).h)++m;
            i64 v=lifted_root_upper(D,p.k,s,P,L,1,cosines[m],top);
            if(v==top)break;
            ++sl_triangle;top=v;
        }
        return top;
    }
    bool fits(int kind)const{
        AXIS(j)if(j!=i){
            I b=0;
            for(int k=0;k<p.count;++k)if(p.id[k]==j)b=p.b[k];
            if(!compatible_lifts(bit(kind),q.allowed_lifts(q.ids[j]),b,1))return false;
        }
        return true;
    }
    i64 limit(i64 top,i64 least)const{
        if(!second_lifts||!fold||top<=least)return top;
        ++sl_cases;
        if(fold==7)return through_triangle(top,least);
        list.prepare();
        i64 best=0;
        for(int a=0;a<classes;++a){
            if(!fits(a)){++sl_blocked;continue;}
            ++sl_choices;
            i64 v=top;
            for(int r=0;r<second_lifts&&v>max(least,best);++r){
                i64 prev=v;
                I y=I::exact(v);
                I c=list.next(a,q.allowed_lifts(q.ids[i]),1-p.rho*y,y,1);
                v=min(v,(I(1)/(p.rho+c)).h);
                for(const auto& w:q.ext){
                    if(v<=max(least,best))break;
                    I P=pos(w.v[i]),L=pos(p.product(w.v)-p.rho*P);
                    y=I::exact(v);
                    I gap=w.s*root(pos(D-p.k*square(y)))-P-L*y;
                    I floor=P.zero()&&L.zero()?cosines[3]:I(0);
                    I g=list.next(a,q.allowed_lifts(w.id),gap,w.z*y,floor);
                    v=lifted_root_upper(D,p.k,w.s,P,L,w.z,g,v);
                }
                if(v==prev)break;
            }
            if(v==top)return top;
            best=max(best,v);
        }
        if(best<top)++sl_trims;
        return best;
    }
};
