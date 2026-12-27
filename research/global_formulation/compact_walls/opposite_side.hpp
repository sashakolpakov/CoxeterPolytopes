#pragma once
// Project off all old normals except i,j.  When the incident
// sides at p end on different walls, the next new side after i
// either is the opposite of j at p or misses the original side i.
inline int opposite_side=0;
inline long long side_extent=0,side_gains=0,side_spectrum=0,side_lifts=0;
inline I gap_length(I s,I a,I z){
    // s t >= a + z sqrt(1-t^2). s,a,z are nonnegative.
    if(s.h<=0||z.l<=0||s.h>320*unit||z.l>20*unit)return 0;
    if(a.l>=s.h)return 1;
    s=s.hi();a=pos(a).lo();z=z.lo();
    I den=square(s)+square(z);
    if(den.l<=unit/65536)return 0;
    I p=(s*a+z*root(pos(den-square(a))))/den;
    return I::exact(clamp(p.l,i64(0),unit));
}
struct SideGap{
    int i=-1,j=-1,opposite=-1;
    I radius,old_time,old_scale,old_axial,known=1;
    // Variables here describe directions at q. The deleted original
    // normal n_i is exterior at q. Keep the order of all shared walls.
    template<class Corner>
    SideGap(const Corner& q,int h):j(h){
        if(!opposite_side||!q.valid||q.ids[h]!=h)return;
        int k=-1;
        AXIS(l)if(q.ids[l]!=l){
            if(k!=-1||q.ids[l]<n)return;
            k=l;
        }
        if(k<0)return;
        const Wall* a=q.r.source[q.ids[k]];
        if(!a||!(a->mask&bit(k))||(a->mask&bit(h)))return;
        bool old=false;
        for(auto& w:q.ext){
            if(w.id==k){
                old=true;
                old_axial=pos(w.v[h]/q.length[h]);
                old_time=w.s;old_scale=w.z;
            }
            if(w.id<n||!q.r.source[w.id]||!(q.r.source[w.id]->mask&bit(h)))continue;
            opposite=w.id;
            I x=w.v[h]/q.length[h];
            if(x.h>w.s.l&&x.h>0)known=pos(w.s.lo()/x.hi()).lo();
        }
        if(old&&opposite>=0){
            i=k;
            radius=I(1)/root(res[all^bit(h)].C[k][k]);
        }
    }
    bool nonisolated()const{
        return i>=0&&schur_gaps&&(graph[i]&~bit(j));
    }
    I improve(I lower)const{
        if(i<0)return lower;
        ++side_extent;
        I margin=nonisolated()?root(fracI(65,64)):I(1);
        I t=gap_length(old_time,old_axial,old_scale*radius*margin);
        t=I::exact(min(t.l,known.l));
        if(t.l<=lower.l)return lower;
        ++side_gains;
        return t;
    }
    // A new wall at q still has its contacts with the retained
    // OLD walls.  Its product with n_i lies in the ambient spectrum
    // and gives a disjoint pair of sides after the same projection.
    template<class Pattern> I minimum_contact(const Pattern& p)const{
        if(i<0||opposite_side<2)return 0;
        const Mat& M=res[all^bit(i)^bit(j)].C;
        I cost=0,loss=0;
        for(int a=0;a<p.count;++a){
            int l=p.id[a];
            if(l==i)continue;
            I b=0;
            for(int k=0;k<p.count;++k)if(p.id[k]!=i)b+=M[l][p.id[k]]*p.b[k];
            cost+=p.b[a]*b;
            loss+=p.b[a]*dotI(M[l],-G[i],all^bit(i)^bit(j));
        }
        I margin=nonisolated()||(schur_gaps&&cost.l>0)?fracI(1,64):I(0);
        I h=pos(radius*root(pos(1-cost+margin))-loss).lo();
        if(h.l<=0)return 0;
        ++side_spectrum;
        int m=3;
        while(m<=cutoff&&cosines[m].h<h.l)++m;
        return I::exact(max(h.l,cosines[m].l));
    }
};
// This is only a price parameter.  It must never be used as an
// actual step for a geometric continuation or an incidence test.
inline long long return_pure=0,return_gain=0,return_rows=0;
inline I pure_price(I value,I cap){
    if(cap.h>=unit||cap.l<0||value.l<=0||value.h>=unit)return value;
    ++return_pure;
    I a=pos(value.lo()-cap.hi()*root(pos(1-square(value.lo())))).lo();
    I t=(2*a/(1+square(a))).lo();
    if(t.l<=value.l)return value;
    ++return_gain;
    return t;
}
