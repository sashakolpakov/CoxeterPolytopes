#pragma once
// The endpoint tangent V of a projected edge is also an ambient unit
// tangent. Use the original length of the projection of each possible
// closing wall on V. A height bound on that wall is available upstairs.
inline int return_caps=0,exit_ranges=0;
inline long long ee_tests=0,ee_lowers=0,ee_direct=0,ee_tighter=0,ee_spans=0;
inline long long rc_trials=0,rc_lifts=0,rc_gaps=0,rc_gains=0,rc_rows=0,rc_levels=0;
// Use the endpoint height itself. In this mode the returned number
// encodes H-Y <= sqrt(1-p^2). It is never an actual displacement.
inline long long delta_rows=0,delta_trials=0,delta_prices=0;
struct ExitBand{
    I highH=1,highY=1,lowY=0;
    bool active=false;
    void set(const Shift& q,int i){
        active=true;
        if(!q.r.ranged||q.time.l<unit/2||q.time.h>128*unit)return;
        Vec w{};
        AXIS(j)w[j]=q.r.band[q.ids[j]];
        I y=pos(dotI(q.UU[i],w));
        I h=pos((1+dotI(q.mult,w))/q.time);
        if(q.tighter.ok){
            I price=I(1)/q.time+dotI(q.tighter.weights,w);
            if(h.l<=price.h&&h.h>=price.l)h=both(h,price);
        }
        highH=I::exact(min(unit,h.h));highY=I::exact(min(unit,y.h));
        lowY=I::exact(min(unit,y.l));
    }
    I price(I t,I cap)const{
        if(!active)return pure_price(t,cap);
        if(t.l<=0||t.l>=unit||cap.l<0)return t.lo();
        ++delta_trials;
        I u=t.lo(),r=root(pos(1-square(u))),m=1-u;
        // The ordinary comparison at u uses the segment. The
        // reverse comparison comes from the true longer length.
        I b=(r-m*lowY).hi();
        if(cap.h<unit){
            I v=r*cap.hi();
            b=I::exact(min(b.h,(m*highH+v).h));
            if(u.l>unit/256)b=I::exact(min(b.h,((m*highY+v)/u).h));
        }
        if(b.l<0)b=0;
        I p=root(pos(1-square(b))).lo();
        if(p.l>t.l)++delta_prices;
        return I::exact(max(p.l,t.l));
    }
};
struct ExitHeight{
    const Shift& q;
    int i;
    I limit;
    ExitBand band{};
    bool unfolded()const{return fold>=1&&fold<=4;}
    I scale(int a)const{return unfolded()?norm_factor[0][a]:I(1);}
    int options(int j)const{return unfolded()?q.allowed_lifts(q.ids[j]):1;}
    // h is the contact with a unit projected normal at scale z.
    // Return a bound on F(V) using the pair in the ambient chamber.
    I via(int a,int j,I h,I z,I square_projection,I fallback,bool retained,int fixed=0)const{
        if(fallback.h>=unit&&square_projection.l<=0)return fallback;
        if(z.l<=0&&h.l<=0)return fallback;
        i64 best=0;
        int choices=fixed?fixed:options(j);
        EACH(b,choices){
            I g=unfolded()?h*norm_factor[a][b]-z*correction[a][b]:h;
            if(!spectrum(g,z))continue;
            I cap=limit,extra=1;
            // If orthogonality or a simple edge is possible, the general
            // wall cap remains valid. No angular estimate on the H8 test.
            if(family!='X'&&g.l>0){
                if(g.l>(cosines[3]*z).h&&g.h<z.l){
                    I c=g.lo()/z.hi();
                    I r=root(ambient()==9?fracI(1,5):fracI(3,20));
                    I den=pos(1-square(c)).hi();
                    I a1=r*root(den);
                    if(a1.h<cap.h)cap=a1.hi();
                    if(retained&&den.l>unit/4096)extra=reverse_cap(square_projection/den,r);
                }else if(retained&&g.h<(cosines[4]*z).l)
                    extra=reverse_cap(square_projection*fracI(4,3),root(fracI(49,80)));
            }
            if(g.l>z.h&&g.l>0){
                // Apply the inequality at the foot on the other wall.
                I h1=root(pos(1-square(z.lo()/g.hi())));
                if(h1.h<cap.h){cap=h1.hi();++rc_gaps;}
            }
            I value=reverse_cap(square_projection,cap);
            best=max(best,min({fallback.h,value.h,extra.h}));
            if(best>=fallback.h)return fallback;
        }
        // An empty list can safely be left unpriced.
        return best?I::exact(best):fallback;
    }
    // Price one contact with a known ambient wall of height >= L.
    // Contacts are scaled by z throughout. For the disjoint interval
    // the larger contact gives the weaker of each of the two bounds.
    I cut(I g,I z,I L,I cap)const{
        if(g.l<=0||z.l<=0||g.h>1024*unit||z.h>1024*unit)return cap;
        ++ee_tests;
        i64 best=0;
        if(g.l<z.h){
            if(family=='X')return cap;
            I c=I::exact(max(unit/2,(g.lo()/z.hi()).l));
            bool multiple=c.l>unit/2;
            if(multiple)c=I::exact(max(c.l,cosines[4].l));
            I R=multiple?(ambient()==9?fracI(1,5):fracI(3,20)):fracI(49,80);
            I t=root(pos((1-square(c))*R));
            best=max<i64>(0,min((t-c*L).h,((t-L)/c).h));
        }
        if(g.h>=z.l){
            I u=(z.lo()/g.hi()).lo();
            I t=root(pos(1-square(u)));
            I h=t-u*L;
            if(u.l>=unit/8192)h=I::exact(min(h.h,((t-L)/u).h));
            best=max(best,h.h);
        }
        if(best<cap.h){++ee_lowers;return I::exact(best);}
        return cap;
    }
    I known_lower(int id,int kind)const{
        if(!q.r.ranged)return 0;
        I s=scale(kind),h=s*q.r.band[id].lo();
        if(kind)h-=root(pos(1-square(s)))*root(pos(1-fracI(prior,10000)));
        return pos(h).lo();
    }
    I outside(int a,int id,I h,I z,I cap)const{
        int domain=unfolded()?q.allowed_lifts(id):1;
        i64 best=0;
        EACH(b,domain){
            I g=unfolded()?h*norm_factor[a][b]-z*correction[a][b]:h;
            if(g.l<=0)return cap;
            I ask=cut(g,z,known_lower(id,b),cap);
            best=max(best,ask.h);
            if(best>=cap.h)return cap;
        }
        return I::exact(best);
    }
    // The V component of the projected unit normal has length sqrt(k).
    // Project away all retained incident normals in one operation.
    I direct(const StepPattern& p,I limit)const{
        if(!q.r.ranged||!p.count||p.k.l<unit/1000||q.CC[i][i].l<unit/4)return 1;
        I h=limit;
        AXIS(j)if(j!=i){
            I a=p.product(q.CC[j])-p.rho*q.CC[i][j];
            h+=pos(a).hi()*q.r.band[q.ids[j]].hi();
        }
        ++ee_direct;
        return (h/root(p.k)).hi();
    }
    // Identify the endpoint component from its retained bonds.
    I span(const StepPattern& p)const{
        if(!p.count)return 1;
        int S=0,heavy=0;
        for(int a=0;a<p.count;++a){
            S|=bit(p.id[a]);
            if(p.b[a].l>unit/2)heavy=1;
        }
        int work=S;bool branch=p.count==3;
        while(work){
            int j=first(work);work^=bit(j);
            int degree=0;
            for(int a=0;a<p.count;++a)degree+=p.id[a]==j;
            AXIS(l)if(l!=i&&l!=j&&q.B[j][l].l<0){
                if(q.B[j][l].h>=0)return 1;
                ++degree;
                if(q.B[j][l].h<-unit/2)heavy=1;
                if(!(S&bit(l))){work|=bit(l);S|=bit(l);}
            }
            if(degree==3)branch=true;
        }
        int size=countbits(S)+1;
        if(!heavy&&(!branch||size==5))return 1;
        int b=moving_floor(n-size);
        if(!b)return 1;
        ++ee_spans;
        return root(pos(fracI(energy_limit-b,10000))).hi();
    }
    I stronger(int a,const StepPattern& p,I mu,I z,I s,I norm,I value)const{
        if(!exit_ranges||(family=='X'&&fold)||z.l<unit/4096)return value;
        I cap=limit;
        cap=outside(a,q.ids[i],mu,z,cap);
        for(int j=0;j<p.count;++j)
            cap=outside(a,q.ids[p.id[j]],p.b[j],1,cap);
        if(fold==7&&vertical){
            I g=triangle_s*(s*q.time-mu*q.mult[i]-z*p.product(q.mult));
            cap=cut(g,z,visible_cost(fracI(max(8000,prior),10000)),cap);
        }
        if(exit_ranges>=2)for(auto& w:q.ext){
            I g=s*w.s-mu*w.v[i]-z*p.product(w.v);
            if(g.l>0)cap=outside(a,w.id,g,z*w.z,cap);
        }
        if(cap.h<limit.h)value=I::exact(min(value.h,reverse_cap(norm,cap).h));
        if(exit_ranges>=2){
            I projected=cap;
            if(a){
                I sigma=scale(a);
                I room=root(pos(1-fracI(prior,10000)));
                projected=(cap+room*root(pos(1-square(sigma))))/sigma;
            }
            if(small_faces&&a)projected=I::exact(min(projected.h,fibre_height(bit(a)).h));
            I v=direct(p,projected);
            if(v.h<value.h){value=v;++ee_tighter;}
        }
        return value;
    }
    I height(I k,I mu,I z,const StepPattern* p=nullptr,int known=0,I s=0)const{
        ++rc_trials;
        int kinds=known?known:unfolded()?bit(classes)-1:1;
        I top=exit_ranges&&p?span(*p):I(1);
        i64 best=0;
        EACH(a,kinds){
            if(unfolded()&&p&&!SecondLift(q,i,*p).fits(a))continue;
            ++rc_lifts;
            I norm=pos(square(scale(a))*k).lo();
            I value=reverse_cap(norm,limit);
            if(small_faces&&a){
                I b=reverse_cap(k,fibre_height(bit(a)));
                if(b.h<value.h){value=b.hi();++sf_supports;}
            }
            value=via(a,i,mu,z,norm,value,false);
            if(p)for(int l=0;l<p->count;++l)
                value=via(a,p->id[l],p->b[l],1,norm,value,true);
            if(exit_ranges&&p)value=stronger(a,*p,mu,z,s,norm,value);
            best=max(best,min(top.h,value.h));
            if(best>=unit)return 1;
        }
        return best?I::exact(best):I(1);
    }
    I known(I t,I A,const External& w,bool pure)const{
        if(w.z.l<unit/1024)return t;
        I k=pure?I(1):pos(square(A)-square(w.s))/square(w.z);
        if((w.projected.valid&bit(i))&&w.projected.pivot[i].l>k.l){
            k=pos(w.projected.pivot[i]);++ps_charge;
        }
        int domain=unfolded()?q.allowed_lifts(w.id):1;
        return band.price(t,height(k,w.b[i],w.z,nullptr,domain));
    }
    I bounded(I t,const StepPattern& p,I mu,I s)const{
        return band.price(t,height(p.k,mu,1,&p,0,s));
    }
    I open(I t,const StepPattern& p,i64 upper,I D)const{
        if(upper<=0||t.l>=unit-1)return t;
        i64 best=unit;
        // Test the same reciprocal in the tangent and the axial
        // ambient contact. The first interval includes arbitrary length.
        int cells=return_caps==1?1:(return_caps==2||return_caps==4)?3:6;
        if(p.k.h<unit*4/5||upper<unit/20)cells=1;
        for(int a=cells;a-->0;){
            ++rc_levels;
            I y=I::raw(upper*a/cells,upper*(a+1)/cells);
            I v=root(pos(1-p.k*square(y.hi())/D)).lo();
            if(v.l>=best)break;
            I s=exit_ranges?root(pos(D-p.k*square(y))):I(0);
            I cap=height(p.k,pos(1-p.rho*y),y,&p,0,s);
            I ask=band.price(v,cap);
            best=min(best,ask.l);
            if(best<=t.l)return t;
        }
        if(best>t.l)++rc_gains;
        return I::exact(max(best,t.l));
    }
};
