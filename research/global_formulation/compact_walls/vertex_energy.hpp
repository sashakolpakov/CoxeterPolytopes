#pragma once
// The same energy at any of the known vertices. Enclose first
// the height H, then the two normalized factors f_i/H and Y_i/H.
inline int moved_energy=0,me_period=1;
inline long long me_seen=0,me_heights=0,me_adjusted=0,me_normalized=0,me_tangent=0;
template<class Corner>
inline void energy_at(const Corner& q,Data& d,const Vec& at,const Vec& lower,
                      I floor,bool audit=false){
    if(!audit&&(!moved_energy||d.impossible||++me_seen%me_period))return;
    if(!q.valid||!q.r.ranged||q.time.l<unit||q.time.h>32*unit||
       floor.l<=0||floor.h>unit)return;
    Vec f{},guess{},small{},large{},A{},Y{},Z{};
    I L=1,R=1;
    AXIS(i){
        int j=q.ids[i];
        if(q.length[i].l<=unit/2||q.length[i].h>16*unit||
           q.r.z[j].l<unit/1024||q.mult[i].h>512*unit)return;
        I h=q.r.band[j];
        if(h.h<0||h.l>unit)return;
        h=both(h,I::raw(0,unit));
        if(!audit&&unit_cap()){
            I bound=fracI(height_per_mille,1000);
            if(h.l>bound.h)return;
            h.h=min(h.h,bound.h);
        }
        f[i]=h;small[i]=h.lo();large[i]=h.hi();
        L+=pos(q.mult[i])*small[i];R+=pos(q.mult[i])*large[i];
        I v=(q.r.s[j]-dotI(q.r.v[j],at))/q.r.z[j];
        guess[i]=I::exact(clamp(v.l+(v.h-v.l)/2,h.l,h.h));
    }
    i64 lo=(L.lo()/q.time.hi()).l,hi=min(unit,(R.hi()/q.time.lo()).h);
    if(q.tighter.ok){
        I refined=q.tighter.offset+dotI(q.tighter.slopes,small);
        lo=max(lo,refined.l);
        I high=I(1)/q.time+dotI(q.tighter.weights,large);
        hi=min(hi,high.h);
    }
    if(lo<=unit/1024||hi<lo)return;
    I H=I::raw(lo,hi);
    I trial=(1+dotI(q.mult,guess))/q.time;
    I u=I::exact(clamp(trial.l+(trial.h-trial.l)/2,lo,hi));
    Vec price=matvec(q.UU,guess);
    ++me_heights;
    AXIS(i){
        I m=pos(q.mult[i]),k=large[i]-small[i];
        I upper=large[i]*q.time.hi()/(L.lo()+m.lo()*k);
        I bottom=small[i]*q.time.lo()/(R.hi()-m.hi()*k);
        I a=f[i]/H;
        a.l=max(a.l,bottom.l);
        a.h=min({a.h,upper.h,(I(1)/q.length[i]).h,unit});
        if(a.h<a.l)return;
        A[i]=a;
    }
    AXIS(i){
        I z=dotI(q.UU[i],A),y=dotI(q.UU[i],f);
        z.h=min(z.h,unit);z.l=max<i64>(0,z.l);
        // For any exterior unit e=sq-v, its height gives
        // s H >= F(e)+v.f. Delete i from the incident Gram to
        // obtain a nonnegative residual after the i-th dual.
        for(const auto& w:q.ext){
            if((w.projected.valid&bit(i))&&w.projected.pivot[i].l>0)
                z.h=min(z.h,w.projected.step[i].h);
            I a=w.v[i]/q.length[i];
            if(a.l<unit/256||a.l<=w.s.h-unit/32)continue;
            I loss=0;
            if(w.id>=0&&w.id<q.r.total){
                I h=pos(q.r.band[w.id]).lo();
                loss=(w.z.lo()*h/H.hi()).lo();
            }
            AXIS(j)if(i!=j){
                I b=pos((w.v[j]-a*q.UU[i][j]).lo());
                loss+=b*A[j].lo();
            }
            I top=(w.s.hi()-loss)/a.lo();
            if(top.h<z.h){z.h=top.h;++me_adjusted;}
        }
        if(lower[i].l>unit/64&&lower[i].l<=unit){
            I t=lower[i].lo(),r=root(pos(1-square(t)));
            z.l=max(z.l,((1-r/H.lo())/t).l);
            y.l=max(y.l,((H.lo()-r)/t).l);
        }
        if(z.h<z.l)return;
        I w=z*H;
        if(y.h<w.l||y.l>w.h)return;
        Z[i]=z;Y[i]=both(y,w);
    }
    // Each product uses one of the two affine upper bounds
    // on a rectangle. The point chooses a row, never its validity.
    for(int pass=0;pass<(audit?2:moved_energy);++pass){
        I offset=0;
        Vec v{};
        AXIS(i){
            I a=pass?f[i]:A[i],b=pass?Y[i]:Z[i];
            double x=guess[i].mid(),y=price[i].mid();
            if(!pass){x/=u.mid();y/=u.mid();}
            I c=a.lo(),e=b.hi();
            if((a.hi().mid()-a.lo().mid())*(y-b.lo().mid())<
               (b.hi().mid()-b.lo().mid())*(x-a.lo().mid())){
                c=a.hi();e=b.lo();
            }
            v[i]+=q.length[i]*e;
            v=v+(q.length[i]*c)*q.UU[i];
            offset+=q.length[i]*c*e;
        }
        I a,b,delta=1-floor;
        if(!pass){
            a=1+delta/(H.lo()*H.hi())+offset;
            b=delta*(I(1)/H.lo()+I(1)/H.hi());
        }else{
            a=2*u;b=square(u)+delta-offset;
        }
        if(!audit&&(a*u-dotI(v,guess)-b).h<-unit/256)continue;
        q.add(d,a,v,b);
        if(pass)++me_tangent;else ++me_normalized;
    }
}
