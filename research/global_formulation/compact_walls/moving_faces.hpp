#pragma once
// A fixed face bound gives a row at every known vertex on the face.
// Work with the local incident Gram matrix, with unit normals.
inline int moving_floor(int k){
    constexpr int known[]={0,0,0,2679,3090,4480,7150,8000,8500};
    return k>=3&&k<=8?known[k]:0;
}
inline long long mf_calls=0,mf_tests=0,mf_rows=0,mf_extra=0,mf_copied=0;
struct MovingFace {
    const Shift& q;
    Vec y{},f{};
    double h;
    I topH=1,invmin;
    MovingFace(const Shift& s,const Vec& x):q(s){
        invmin=I::exact(max(unit,q.time.h));
        Vec lo{};
        if(q.r.ranged){
            Vec g{};AXIS(i)g[i]=q.r.band[q.ids[i]];
            I lower=(1+dotI(q.mult,g))/q.time;
            if(q.released>=0){
                I v=(1-q.tangent*q.r.axial_band[q.released])/q.rho;
                if(v.l<=lower.h&&v.h>=lower.l)lower=both(v,lower);
            }
            if(lower.h>=unit/16&&lower.h<unit)topH=lower.hi();
            if(lower.l>=unit/128)
                invmin=I::exact(max(unit,min(invmin.h,(I(1)/lower.lo()).h)));
            AXIS(i)lo[i]=pos(g[i]).lo();
        }
        AXIS(i){
            I top=1;
            for(const auto& w:q.ext)if(w.v[i].l>0){
                I high=w.s;
                if(q.r.ranged&&w.v[i].l>unit/2048&&q.CC[i][i].l>=unit/4){
                    I r=w.v[i]/q.CC[i][i],loss=w.z*q.r.band[w.id].lo();
                    AXIS(j)if(j!=i&&lo[j].l>0)
                        loss+=pos(w.v[j]-r*q.CC[i][j]).lo()*lo[j];
                    high=pos(w.s-loss.lo()/topH).hi();
                }
                I rhs=high*q.length[i];
                if(rhs.h<w.v[i].l)
                    top=I::exact(min(top.h,(rhs.hi()/w.v[i].lo()).h));
            }
            y[i]=pos(top*q.length[i]).hi();
            int j=q.ids[i];
            f[i]=(q.r.s[j]-dotI(q.r.v[j],x))/q.r.z[j];
        }
        h=((1+dotI(q.mult,f))/q.time).mid();
    }
    int remap(int old)const{
        int S=0;
        AXIS(i)if(q.ids[i]<n&&(old&bit(q.ids[i])))S|=bit(i);
        return S;
    }
    // delta bounds the timelike square after projecting the fixed
    // functional off the chosen normal span. No maximum at q is used.
    bool row(Data& d,int S,I delta,bool audit=false)const{
        ++mf_tests;
        delta=delta.hi();
        if(delta.l<=unit/100000||delta.h>=unit||S==all)return false;
        if(!audit&&h*h<delta.mid()-.02)return false;
        // Compute Y_S by orthogonal projection, B_SS Y_S = -B_ST y_T.
        Vec Y=y;
        if(S){
            Mat inv{};
            int built=0;
            EACH(i,S){
                Vec u{};
                EACH(j,built)u[j]=-dotI(inv[j],q.B[i],built);
                I pivot=1+dotI(q.B[i],u,built);
                if(pivot.l<unit/1024)return false;
                u[i]=1;built|=bit(i);
                I a=I(1)/pivot;
                EACH(j,built)EACH(k,built){
                    inv[j][k]+=a*u[j]*u[k];
                    if(absI(inv[j][k]).h>512*unit)return false;
                }
            }
            Vec z{};
            EACH(i,S)z[i]=-dotI(q.B[i],y,all^S);
            EACH(i,S){
                Y[i]=pos(dotI(inv[i],z,S)).hi();
                if(Y[i].h>1024*unit)return false;
            }
        }
        I c=I::exact(max(unit,min(invmin.h,(I(1)/root(delta)).h)));
        I b=1+delta*c/topH,rhs=delta*(I(1)/topH+c);
        if(!audit&&b.mid()*h<rhs.mid()+dotI(f,Y).mid()-.017)return false;
        q.add(d,b,Y,rhs);
        ++mf_rows;
        return true;
    }
    void compare(Data& d,bool audit=false)const{
        if(!audit&&h<.38)return;
        if(prior>0)row(d,0,fracI(10000-prior,10000),audit);
        for(auto& a:through){
            int S=remap(all^a.active);
            if(S&&row(d,S,1-a.floor,audit))++mf_copied;
        }
        if(moving_faces<2)return;
        // Among connected spherical diagrams, one multiple bond or
        // a branch rules out A. A branch of size four gives D4.
        // Allcock's face theorem then applies for the subsets below.
        Marks seen{};
        int heavy=0;
        AXIS(i)AXIS(j)if(i!=j&&q.B[i][j].h<0){
            seen[i]|=bit(j);
            if(q.B[i][j].h<-unit/2)heavy|=bit(i);
        }
        auto charge=[&](int S){
            int b=moving_floor(n-countbits(S));
            if(b&&row(d,S,fracI(10000-b,10000),audit))++mf_extra;
        };
        AXIS(i){
            if(countbits(seen[i])==3)charge(seen[i]|bit(i));
            if(!(heavy&bit(i)))continue;
            EACH(j,seen[i]&(bit(i)-1))if(q.B[i][j].h<-unit/2){
                int S=bit(i)|bit(j);
                charge(S);
                EACH(k,(seen[i]|seen[j])&~S){
                    int T=S|bit(k);
                    charge(T);
                    EACH(l,(seen[i]|seen[j]|seen[k])&~T)charge(T|bit(l));
                }
            }
        }
        if(moving_faces<3||!prior||family=='X')return;
        bool ambient=(!fold&&(n==9||n==10))||(fold==7&&vertical);
        int units=0;
        AXIS(i)if(ambient||(1<=fold&&fold<=4&&lift_depth&&q.allowed_lifts(q.ids[i])==1))
            units|=bit(i);
        EACH(i,units){
            if(row(d,bit(i),fracI(13025-prior,10000),audit))++mf_extra;
            EACH(j,seen[i]&units&(bit(i)-1)){
                bool strong=q.B[i][j].h<-unit/2;
                int a=strong?2000:6125;
                if(row(d,bit(i)|bit(j),fracI(10000-prior+a,10000),audit))++mf_extra;
            }
        }
    }
};
inline void moving_face_rows(const Shift& q,Data& d,const Vec& x){
    if(d.impossible||q.time.l<unit/2||q.time.h>96*unit||++mf_calls%mf_period)return;
    MovingFace(q,x).compare(d);
}
