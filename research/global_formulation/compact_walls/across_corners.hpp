#pragma once
// A proposed opposite has a fixed set of contacts against the entire
// partial star. Its shadows and actual closures at other finite
// vertices use the same height vector, in the original coordinates.
#include <memory>
inline long long cs8_visits=0, cs8_axis=0, cs8_cut=0, cs8_excluded=0, cs8_bands=0;
inline long long cs8_focus=0,cs8_hit=0,cs8_pass=0,cs8_start=0,cs8_marginal=0,cs8_drop=0;
struct AcrossCorners{
    struct Frame{
        const Shift& q;
        int support=0;
        Vec cap{};
        Index owner{};
        explicit Frame(const Shift& q):q(q){
            cap.fill(1);
            owner.fill(-1);
            AXIS(i)support|=bit(q.ids[i]);
            for(auto& w:q.ext)AXIS(i){
                I a=w.v[i]/q.length[i];
                if(a.l<=w.s.h)continue;
                I t=w.s.hi()/a.lo();
                if(t.h<cap[i].h){
                    cap[i]=t.hi();
                    owner[i]=w.id;
                }
            }
        }
        // For an exterior scaled unit normal at this vertex, known
        // never to equal an incident or a previously recorded wall.
        bool add(Data& rows,const Star& r,int a,bool full)const{
            Vec beta{};
            AXIS(i){
                int j=q.ids[i];
                I g=r.angles[a][j];
                if(g.h<0)return false;
                if(g.h<(r.z[a]*r.z[j]*cosines[3]).l)continue;
                beta[i]=pos(g/r.z[j]);
            }
            I s=(r.s[a]+dotI(q.mult,beta))/q.time;
            if(s.h<=0)return false;
            s=pos(s);
            Vec slope{},tau{};
            int yes=0,no=0;
            AXIS(i){
                I A=pos(dotI(q.UU[i],beta));
                if(owner[i]>=0&&A.l>(s.hi()*cap[i]).h){++cs8_cut;return false;}
                if(A.h<=0){no|=bit(i);continue;}
                slope[i]=A;
                if(A.l>s.h)yes|=bit(i);
                else if(A.h<s.l||owner[i]>=0)no|=bit(i);
                I t=s.l>=A.h?I(1):(s.lo()/A.hi()).lo();
                if(A.l<s.h)t=I::exact(min(t.l,(A.lo()/s.hi()).l));
                if(t.l>unit)return false;
                tau[i]=t;
            }
            ++cs8_visits;
            TurnPrice chart(q,0);
            AXIS(i){
                if(tau[i].l>0&&(full||tau[i].l>=unit*2/5)){
                    chart.upper(rows,{1,-tau[i]*q.UU[i]},root(pos(1-square(tau[i]))));
                    ++cs8_axis;
                }
                if(yes&bit(i)){
                    I upper=(s.hi()/slope[i].lo()).hi();
                    chart.upper(rows,{-upper,q.UU[i]},0);
                    ++cs8_axis;
                }
            }
            if(full)EACH(i,yes)EACH(j,no){
                I c=q.K[i][j].lo();
                if(c.l<=0||c.h>=unit)continue;
                I t=root(2*c/(1+c)).lo();
                chart.upper(rows,{1,-released_slope(c,t)*(q.UU[i]+q.UU[j])},root(pos(1-square(t))));
                ++cs8_axis;
            }
            return !rows.impossible;
        }
    };
    vector<unique_ptr<Shift>> held;
    vector<Frame> frames;
    vector<int> closed;
    int hidden=-1; // only for replaying an actual edge in the control
    void add_frame(const Star& r,const Index& ids){
        if(r.total>=XN)return;
        auto v=make_unique<Shift>(r,ids);
        if(!v->valid||v->time.h>60*unit)return;
        AXIS(j)if(v->r.z[v->ids[j]].l<unit/96)return;
        frames.emplace_back(*v);
        held.push_back(std::move(v));
    }
    // Only try closures certified by the face-incidence test. A set
    // of nonzero contacts need not itself support a common face.
    bool lift(const TurnPrice& step,const Vec& beta,I z,Data& rows,bool full)const{
        const Shift& q=step.q;
        if(q.r.total>=XN||frames.empty()||q.time.h>60*unit)return true;
        AXIS(i)if(q.r.z[q.ids[i]].l<unit/96)return true;
        Star r=q.r;
        int a=r.total;
        step.transport(beta,z,r);
        if(r.s[a].h<=0)return false;
        if(r.s[a].h>96*unit)return true;
        r.s[a]=pos(r.s[a]);
        int orth=0;
        for(int j=0;j<a;++j){
            if(r.omit[j]||j==hidden)continue;
            I g=r.angles[a][j],k=z*r.z[j];
            if(!spectrum(g,k))return false;
            if(g.h<(k*cosines[3]).l){
                orth|=bit(j);
                r.angles[a][j]=r.angles[j][a]=0;
            }else if(k.l>unit/2048&&g.h<=32*unit){
                I h=snap(g/k)*k;
                if(h.l>g.h||h.h<g.l)return false;
                r.angles[a][j]=r.angles[j][a]=both(g,h);
            }
        }
        for(int m:closed)if(!(m&~orth)){++cs8_excluded;return false;}
        if((hidden<0||hidden>=n)&&!ReverseContact(r,a).apply(rows,hidden,hidden>=0))return false;
        int old=0;AXIS(i)old|=bit(q.ids[i]);
        for(auto& frame:frames)if(frame.support!=old){
            if(!frame.add(rows,r,a,full))return false;
            if(rows.size()>17500)break;
        }
        ++cs8_bands;
        return !rows.impossible;
    }
};
// While assigning the old opposites, impose the same two-end test
// with their own (possibly very wide) length intervals. An unresolved
// subcase is always retained. This procedure never changes the length.
inline bool check_first_opposite(Data& d,const Wall& w,const vector<Wall>& ws,bool control){
    if(!control&&(!ray_clip||!ray_terms||n<9||n>10||fold||flag_tail||
       ws.size()<2||ws.size()>6||cutoff<6))return true;
    if(w.z.l<unit/256||w.A[w.anchor].l<unit/64||ws.size()>N)return true;
    Star star(ws);
    Index ids{};AXIS(j)ids[j]=j;
    Shift q(star,ids);
    if(!q.valid)return true;
    int i=w.anchor;
    if(!(w.mask&bit(i)))return true;
    TurnPrice step(q,i);
    Vec beta=w.p->b;beta[i]=0;
    I k=pos(1-dotI(beta,matvec(step.D,beta)));
    I z=w.z*root(k)/w.A[i];
    if(z.l>unit)return false;
    z.h=min(z.h,unit);
    ++cs8_marginal;
    if(!step.narrow(beta,z)||!step.impose(beta,z,d,unit_cap())){
        ++cs8_drop;
        return false;
    }
    return !d.impossible;
}
