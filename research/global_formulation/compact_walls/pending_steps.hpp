#pragma once
// Take the shadows of all alternatives on an unassigned original
// direction in one *other* frame. The original direction and the
// axes of this frame need not belong to the same connected component.
inline long long pd10_trials=0,pd10_wall=0,pd10_rows=0,pd10_drops=0,pd10_priced=0;
struct PendingSteps{
    const Shift& q;
    struct Band{
        Vec low{},top{};
        Index apart{};
        bool seen=false;
    };
    array<Band,N> envelope{};
    AcrossCorners::Frame known;
    explicit PendingSteps(const Shift& q):q(q),known(q){}
    bool record(const Wall& w,int rem){
        External x{};
        x.id=-1;x.z=w.z;
        AXIS(i){
            int h=q.ids[i];
            if(h<n){x.b[i]=w.beta[h];continue;}
            auto* a=q.r.source[h];
            if(!a||!a->p||a->z.l<unit/64)return free(w,rem);
            if(w.mask&a->mask)return false;
            I g=contact(w,*a),scale=a->z*w.z;
            if(!spectrum(g,scale))return false;
            x.b[i]=pos(g/a->z);
            if(w.z.l>=unit/64&&x.b[i].h<16*unit){
                I tighter=ProjectionSteps::spectrum_box(pos(x.b[i]/w.z))*w.z;
                ProjectionSteps::intersect(x.b[i],tighter);
            }
        }
        ++pd10_wall;
        x.s=pos((w.s+dotI(q.mult,x.b))/q.time);
        if(q.released>=0){
            I t=pos((w.s-q.tangent*w.A[q.released])/q.rho);
            ProjectionSteps::intersect(x.s,t);
        }
        if(x.s.h<=0)return false;
        if(x.s.h>64*unit)return free(w,rem);
        x.v=matvec(q.CC,x.b);
        x.projected.enclose(q.CC,q.length,x);
        Vec low{},top{};
        top.fill(I(1));
        int yes=0,no=0;
        AXIS(i){
            I a=pos(x.v[i]/q.length[i]);
            if(known.owner[i]>=0&&a.l>(known.cap[i]*x.s).h)return false;
            if(!a.h){no|=bit(i);continue;}
            I t=x.s.l>=a.h?I(1):(x.s.lo()/a.hi()).lo();
            if(a.l<x.s.h)t=I::exact(min(t.l,(a.lo()/x.s.hi()).l));
            if(a.l>x.s.h){
                yes|=bit(i);top[i]=(x.s.hi()/a.lo()).hi();
            }
            if(a.h<x.s.l||known.owner[i]>=0)no|=bit(i);
            if(x.projected.valid&bit(i)){
                auto& r=x.projected;
                t=I::exact(max(t.l,r.step[i].l));
                if(r.pivot[i].l>0){
                    yes|=bit(i);
                    top[i]=I::exact(min(top[i].h,r.step[i].h));
                }
                if(r.pivot[i].h<0)no|=bit(i);
            }
            low[i]=t;
        }
        if((yes&no)!=0)return false;
        append(w.mask&rem,low,top,yes,no);
        return true;
    }
    bool free(const Wall& w,int rem){
        Vec top{};top.fill(I(1));
        append(w.mask&rem,{},top,0,0);
        return true;
    }
    void append(int mask,const Vec& low,const Vec& top,int yes,int no){
        EACH(k,mask){
            Band& b=envelope[k];
            AXIS(i){
                int t=(yes&bit(i))?no:(no&bit(i))?yes:0;
                if(!b.seen||low[i].l<b.low[i].l)b.low[i]=low[i];
                if(!b.seen||top[i].h>b.top[i].h)b.top[i]=top[i];
                b.apart[i]=b.seen?b.apart[i]&t:t;
            }
            b.seen=true;
        }
    }
    bool publish(Data& d,int rem){
        int before=d.size();
        EACH(k,rem)if(!envelope[k].seen)return false;
        TurnPrice chart(q,0);
        AXIS(i){
            I l=0,h=1;
            int apart=0;
            EACH(k,rem){
                Band& b=envelope[k];
                if(b.low[i].l>l.l)l=b.low[i];
                if(b.top[i].h<h.h)h=b.top[i];
                apart|=b.apart[i];
            }
            if(l.l>h.h)return false;
            if(l.l>0)chart.upper(d,{1,-l*q.UU[i]},root(pos(1-square(l))));
            if(h.h<unit)chart.upper(d,{-h,q.UU[i]},0);
            EACH(j,apart&(bit(i)-1))q.distinct(d,i,j);
        }
        pd10_rows+=d.size()-before;
        return !d.impossible;
    }
};
inline bool pending_supports(Data& d,const vector<Wall>& ws,vector<Wall>& pool,int rem,bool audit){
    if(!audit&&(!ray_clip||!ray_terms||n!=9||fold||flag_tail||!unit_cap()||
      ws.size()<2||ws.size()>7||pool.size()>210||!rem||d.size()>23000))return true;
    if(!rem)return true;
    Star known(ws);
    int views=0;
    for(int k=0;k<int(ws.size());++k)EACH(a,ws[k].mask){
        if(!audit&&views>=4)break;
        if(ws[k].z.l<unit/64)continue;
        Index ids{};AXIS(j)ids[j]=j;
        ids[a]=n+k;
        Shift q(known,ids);
        if(!q.valid||q.time.h>32*unit)continue;
        ++views;++pd10_trials;
        PendingSteps prices(q);
        auto bad=[&](const Wall& w){
            if(!(w.mask&rem))return true;
            if(prices.record(w,rem))return false;
            ++pd10_drops;return true;
        };
        pool.erase(remove_if(pool.begin(),pool.end(),bad),pool.end());
        if(!prices.publish(d,rem))return false;
    }
    if(!audit&&views&&d.exclude()){++pd10_priced;return false;}
    return true;
}
