#pragma once
// A wall closing an unresolved edge at q is an actual wall of the
// original polytope. Recover its contacts at p from the retained normals
// and the exterior products at q. More than one normal may have changed.
inline int extension_price=0;
inline long long external_checks=0,external_cuts=0,external_shifts=0,external_saved=0;
inline bool cross_interval(I& a,I b){
    // Bounds obtained one at a time may have crossed already. A
    // nonempty intersection must satisfy both lower and both upper
    // bounds, even when one input is contained in the other.
    i64 lo=max(a.l,b.l),hi=min(a.h,b.h);
    if(lo>hi)return false;
    a=I::raw(lo,hi);return true;
}
inline bool angle_band(I& d,I scale){
    if(!spectrum(d,scale))return false;
    if(d.l<0)d.l=0;
    if(d.l>=scale.h)return true;
    i64 low=d.h+1,high=-1;
    auto keep=[&](I a){
        if(a.h<d.l||a.l>d.h)return;
        low=min(low,max(a.l,d.l));high=max(high,min(a.h,d.h));
    };
    for(int m=2;m<=(flag_tail?3:cutoff);++m)keep(cosines[m]*scale);
    i64 start=flag_tail?scale.l:(cosines[cutoff+1]*scale).l;
    if(start<=d.h)keep(I::raw(start,d.h));
    if(high<low)return false;
    d=I::raw(low,high);return true;
}
// The same exterior wall recovered against each assigned opening.
// First take the Schur complement of the n-1 retained old walls.
inline int opposite_tests=0;
inline long long opposite_tries=0,opposite_cuts=0,opposite_trim=0,opposite_pivots=0;
inline bool outside_chart(const Star& r,I z,Vec& b,Vec& v,I& s,array<I,XN>& contact){
    if(s.h>80*unit)return true;
    AXIS(i)if(v[i].h>400*unit||b[i].h>100*unit)return true;
    for(int pass=0;pass<opposite_tests;++pass){
        bool changed=false;
        for(int k=n;k<r.total;++k)if(r.source[k]){
            const Wall& d=*r.source[k];
            EACH(i,d.mask){
                ++opposite_tries;
                int S=all^bit(i);
                // In both directions the old coordinate i disappears.
                Vec a=matvec(res[S].C,b,S);
                I bound=dotI(a,b,S)-square(z);
                if(bound.h<=0)return false;
                I q=pos(bound);
                I K=pos(d.project(S).sigma);
                I B=d.A[i];
                I P=dotI(a,d.beta,S)+contact[k];
                I A=v[i]/roots[i];
                I test=q*d.s2-square(P),extra=B*P;
                if(test.h<0)return false;
                if(!cross_interval(test,K*square(A)+2*extra*A))return false;
                // The positive root K A^2+2extra A=test. The bounds
                // remain valid when K has no positive lower bound.
                if(K.h>1000*unit||extra.h>1000*unit||test.h>10000*unit)continue;
                I denom=root(pos(square(extra)+K*test))+extra;
                if(denom.l<=0||test.h>i128(denom.l)*10000)continue;
                if(!cross_interval(A,test/denom))return false;
                if(!cross_interval(s,root(pos(square(A)+q))))return false;
                I old=b[i];
                I prior=dotI(C[i],b,S);
                if(!cross_interval(b[i],(roots[i]*A-prior)/C[i][i]))return false;
                if(!angle_band(b[i],z))return false;
                contact[i]=b[i];
                if(old.l!=b[i].l||old.h!=b[i].h){
                    ++opposite_pivots;changed=true;
                    v=matvec(C,b);
                }
                auto g=contact[k];
                if(!cross_interval(contact[k],s*d.s-dotI(v,d.beta)))return false;
                if(!angle_band(contact[k],z*d.z))return false;
                if(g.l!=contact[k].l||g.h!=contact[k].h)changed=true;
            }
        }
        if(!changed)break;
        ++opposite_trim;
        if(!cross_interval(s,root(pos(dotI(v,b)-square(z)))))return false;
    }
    return true;
}

struct ExteriorWall{
    const Shift& q;
    const Star& r;
    int axis;
    I s,z;
    Vec b{},v{};
    array<I,XN> contact{};
    bool valid=false;
    explicit ExteriorWall(const Shift& q,int axis):q(q),r(q.r),axis(axis){}
    // Be conservative if the intervals include a singular scaling.
    bool project(Data& d,const Vec& u,const Vec& local,I time,I scale){
        if(r.total>=XN)return true;
        for(auto& w:q.ext)if(w.z.l<=unit/65536)return true;
        for(int k=0;k<r.total;++k)if(r.omit[k])return true;
        ++external_checks;
        z=scale;
        AXIS(i)contact[q.ids[i]]=u[i]*r.z[q.ids[i]];
        for(auto& w:q.ext){
            I g=pos(time*w.s-dotI(u,w.v));
            if(!angle_band(g,z*w.z))return false;
            contact[w.id]=(g/w.z)*r.z[w.id];
        }
        AXIS(i)b[i]=contact[i];
        v=matvec(C,b);
        I ss=dotI(v,b)-square(z);
        if(ss.h<=0)return false;
        s=root(pos(ss));
        // Another expression for the same time coordinate.
        I alt=time*q.time-dotI(local,q.heights);
        if(!cross_interval(s,alt))return false;
        if(opposite_tests&&!outside_chart(r,z,b,v,s,contact)){
            ++opposite_cuts;
            return false;
        }
        d.add(-v,-s);
        if(unit_cap())d.add(v,s-z*fracI(height_per_mille,1000));
        int occupied=0;
        for(int k=n;k<r.total;++k)if(r.source[k]){
            const Wall& a=*r.source[k];
            occupied|=a.mask;
            if(!cross_interval(contact[k],s*a.s-dotI(a.beta,v)))return false;
        }
        AXIS(i){
            I f=v[i]/roots[i];
            if((occupied&bit(i))&&f.l>=s.h)return false;
            if(f.h<=0||s.h<=0)continue;
            I t=1;
            if(s.l<f.h)t=(s.lo()/f.hi()).lo();
            if(f.l<s.h)t=I::exact(min(t.l,(f.lo()/s.hi()).l));
            d.add(U[i],j_lower(t));
        }
        for(int k=0;k<r.total;++k){
            I w=r.z[k],h=contact[k];
            if(!angle_band(h,z*w))return false;
            contact[k]=h;
            if(h.h<=0)continue;
            I h2=square(z),w2=square(w);
            I diff=root(absI(h2*w2-square(h)));
            // Both feet in the disjoint case, both normals in the
            // intersecting case. No need to decide which case holds.
            d.add(w2.lo()*v+h.lo()*r.v[k],w2.lo()*s+h.lo()*r.s[k]-w*diff);
            d.add(h.lo()*v+h2.lo()*r.v[k],h.lo()*s+h2.lo()*r.s[k]-z*diff);
            I p=z*w;
            if(p.l<=unit/30000||h.l<=0||h.h>=p.l)continue;
            I g=h/p;
            if(unit_pair()&&g.l>cosines[3].h)two_heights(d,s,v,z,r.s[k],r.v[k],w,g);
            if(unit_simple()&&h.h<(p*cosines[4]).l){
                I cap=root(fracI(49,80));
                d.add(w.lo()*v+z.lo()*r.v[k],w.lo()*s+z.lo()*r.s[k]-p*cap);
            }
        }
        valid=true;
        return !d.impossible;
    }
    bool second(Data& d)const{
        if(!valid||z.l<unit/1024||s.h>50*z.l)return false;
        Star added=r;
        int a=added.total++;
        added.s[a]=s;added.v[a]=v;added.z[a]=z;
        for(int k=0;k<a;++k)added.angles[a][k]=added.angles[k][a]=contact[k];
        Index at=q.ids;at[axis]=a;
        Shift vertex(added,at);
        if(!vertex.valid)return false;
        ++external_shifts;
        if(extension_price>=3)vertex.rows(d);
        else{
            Index fixed;Vec lower{};
            vertex.shadow(d,fixed,lower);
        }
        if(!d.exclude())return false;
        ++external_saved;
        return true;
    }
};

// Additional disjunctions for directions still open at neighboring
// vertices. A pool is usable only after the complete traversal.
inline int support_degree=0,support_limit=28,support_count=0,support_trace=0;
inline long long continued_sets=0,continued_edges=0,continued_nodes=0;
inline long long continued_removals=0,continued_drops=0,continued_prices=0;
struct ExtraChoice{
    Vec b,v;
    I s,z;
    array<I,XN> contacts{};
    Data add;
    bool live=true;
    I range=I::raw(0,unit);
    ExtraChoice(const Wall& w,Data data):
        b(w.beta),v(w.v),s(w.s),z(w.z),add(std::move(data)){}
    ExtraChoice(const ExteriorWall& w,Data data):
        b(w.b),v(w.v),s(w.s),z(w.z),contacts(w.contact),add(std::move(data)){}
    bool overlap(const ExtraChoice& a)const{
        auto equal=[](I x,I y){return x.l<=y.h&&x.h>=y.l;};
        if(!equal(s*a.z,a.s*z))return false;
        AXIS(i)if(!equal(b[i]*a.z,a.b[i]*z))return false;
        return true;
    }
    bool possible(const ExtraChoice& a,Data& base,bool forced=false,int columns=0)const{
        ++continued_edges;
        I g=s*a.s-dotI(b,a.v);
        if(!cross_interval(g,s*a.s-dotI(a.b,v)))return false;
        I p=z*a.z;
        bool same=g.l<=-p.l&&g.h>=-p.h&&overlap(a);
        if(same)for(int k=0;k<columns;++k){
            I left=contacts[k]*a.z,right=a.contacts[k]*z;
            if(left.l>right.h||right.l>left.h){same=false;break;}
        }
        if(!same&&(forced||!angle_band(g,p)))return false;
        if(support_degree<2)return true;
        Data rows=base;
        rows.append(add);rows.append(a.add);
        if(!same){
            I f=root(absI(square(p)-square(g)));
            I m=square(z),w=square(a.z);
            rows.add(w.lo()*v+g.lo()*a.v,w.lo()*s+g.lo()*a.s-a.z*f);
            rows.add(g.lo()*v+m.lo()*a.v,g.lo()*s+m.lo()*a.s-z*f);
        }
        ++continued_prices;
        return !rows.exclude();
    }
};
using Choices=vector<ExtraChoice>;
