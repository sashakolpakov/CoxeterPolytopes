#pragma once
// Work at a measured vertex with the actual old and new wall
// contacts. The sign of one projected square distinguishes an
// endpoint from a feasible shadow of the same wall.
inline int projected_steps=0;
inline long long ps_walls=0,ps_axes=0,ps_lower=0,ps_fixed=0,ps_caps=0,ps_charge=0;
struct ProjectionSteps{
    int valid=0;
    Vec pivot{},step{};
    static void intersect(I& a,I b){
        if(b.l<=a.h&&a.l<=b.h)a=both(a,b);
    }
    static I spectrum_box(I x){
        if(x.l>=unit)return x;
        int a=2;
        while(a<=cutoff&&cosines[a].h<x.l)++a;
        I y=x;
        y.l=max(y.l,cosines[a].l);
        if(x.h<cosines[cutoff+1].l){
            int j=cutoff;
            while(j>=2&&cosines[j].l>x.h)--j;
            if(j<2)return x;
            y.h=min(y.h,cosines[j].h);
        }
        return y.l<=y.h?y:x;
    }
    template<class W>
    void enclose(const Mat& C,const Vec& length,const W& w,const Star* star=nullptr,const Index* ids=nullptr){
        valid=0;
        if(w.z.l<unit/512||w.s.l<unit/4096)return;
        Vec b{};
        int support=0;
        AXIS(j)if(w.b[j].h>0){
            if(w.b[j].h>32*w.z.l)return;
            b[j]=spectrum_box(pos(w.b[j]/w.z));
            if(star&&ids)b[j]=fixed_angle(*star,(*ids)[j],w.id,b[j]);
            support|=bit(j);
        }
        if(!support||countbits(support)>6)return;
        // Retain both direct time and time recovered from the norm.
        Vec c{};
        AXIS(i){
            if(C[i][i].l<unit/2||C[i][i].h>300*unit)return;
            c[i]=pos(dotI(C[i],b,support));
            if(c[i].h>1024*unit)return;
        }
        I s=pos(w.s/w.z);
        I s2=square(s);
        intersect(s2,pos(dotI(c,b,support)-1));
        if(s2.l<unit/16384||s2.h>65536*unit)return;
        ++ps_walls;
        AXIS(i)if(c[i].h&&length[i].l>unit/2){
            int mask=support&~bit(i);
            I k=1;
            EACH(j,mask){
                I g=C[i][j]/C[i][i];
                EACH(h,mask&(bit(j+1)-1)){
                    I a=pos(C[j][h]-g*C[i][h]);
                    k-=(j==h?1:2)*a*b[j]*b[h];
                }
            }
            I A=pos(c[i]/length[i]);
            I A2=square(A);
            intersect(A2,pos(square(pos(w.v[i]/length[i]))/square(w.z)));
            intersect(k,A2-s2);
            if(k.l< -65536*unit||k.h>unit)continue;
            // The two signs give min(A/s,s/A). The quantity is
            // increasing in the smaller squared coordinate at
            // fixed |k|. Both estimates use the same k.
            i64 lo=unit,hi=unit;
            if(k.h>0){
                I bound=s2.lo()/(s2.lo()+k.hi());
                if(A2.l>unit/16384)
                    bound=I::exact(max(bound.l,(1-k.hi()/A2.lo()).l));
                lo=min(lo,bound.l);
                if(k.l>0)hi=min(hi,(s2.hi()/(s2.hi()+k.lo())).h);
            }
            if(k.l<0){
                i64 bound=k.l<=-s2.l?0:max<i64>(0,(1+k.lo()/s2.lo()).l);
                if(A2.l>unit/16384)
                    bound=max(bound,(A2.lo()/(A2.lo()-k.lo())).l);
                lo=min(lo,bound);
                if(k.h<=-s2.h)continue;
                if(k.h<0)hi=min(hi,(1+k.hi()/s2.hi()).h);
            }
            if(hi<=0||hi<lo||lo<0)continue;
            valid|=bit(i);pivot[i]=k;
            step[i]=root(I::raw(lo,hi));
            ++ps_axes;
        }
    }
};
