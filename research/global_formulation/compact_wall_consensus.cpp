// A conditional LP elimination. Fix a coordinate of one edge
// partition and intersect the projections of all the others.
// No decision depends on a particular frame name or numerical target.
#include "wall_transport.hpp"
namespace common {
using namespace transport;
using Index=vector<int>;
using List=vector<Event>;
long long inferences=0,points=0,losses=0,shadow=0,subcells=0;
int max_depth=1,rounds=1;
int order(const List& W){int m=0;for(auto& w:W)m|=w.mask;return m;}
bool measured(const List& W){
    return control&&all_of(W.begin(),W.end(),[](const auto& w){return w.observed>=0;});
}
bool check(const Data& d){
    if(d.impossible)return false;
    for(int i=0;i<d.size();++i){
        auto a=d.rows.data()+i*(n+1);
        I slack=-I::exact(a[n]);
        AXIS(j)slack+=I::exact(a[j])*actual[j];
        if(slack.h<0)return false;
    }
    return true;
}
bool scaled_contact(const Event& a,const Event& b,I& delta){
    if(a.mask&b.mask)return false;
    delta=cost(a,b);
    I floor;
    if(!contact(a,b,delta,floor))return false;
    delta.l=max(delta.l,(floor*a.z*b.z).l);
    return delta.l<=delta.h;
}
// If y is free, every fixed cosine leaves just a root. All larger
// cosines remain in the interval from zero to the first omitted root.
bool narrow(I& y,const Event& a,const Event& b){
    if(!a.p->dotted)return true;
    int i=a.p->anchor;
    I D=C[i][i],P=pos(b.v[i]),k=pos(1-a.p->q),L=pos(dotI(a.p->residual,b.beta,b.p->contact));
    I r=D*square(b.s)-square(P);
    if(r.h<0)return false;
    r=pos(r);
    I allowed{};bool have=false;
    for(int j=share_component(a,b)?2:3;j<=cutoff+1;++j){
        I B=L+cos_label(j)*b.z;
        I u=k*square(b.s)+square(B),v=P*B;
        if(u.h>4096*unit||r.h>4096*unit||v.h>4096*unit)return true;
        I left=u*square(y.lo())+2*v*y.lo();
        if(left.l>r.h)break;
        if(j<=cutoff&&(u*square(y.hi())+2*v*y.hi()).h<r.l)continue;
        I den=v+root(square(v)+u*r);
        I part=y;
        if(j<=cutoff&&den.h>0){
            if((den.hi()*y.hi()).h<r.l)continue;
            if(den.h>=r.l/2)part.l=max(part.l,(r.lo()/den.hi()).l);
        }
        if(den.l>0&&den.l>=r.h/2)part.h=min(part.h,(r.hi()/den.lo()).h);
        if(part.l>part.h)continue;
        allowed=have?either(allowed,part):part;
        have=true;
    }
    if(!have)return false;
    y=allowed;
    return true;
}
// Compare an unprojected pair and its images after clearing incident
// old normals. Only retain projections on which both squares are positive.
struct Side{Vec v; I norm;};
Side clear_wall(const Event& a,int S){
    Vec x=matvec(res[S].C,a.beta,S&a.p->contact);
    return {a.v-x,square(a.z)-dotI(a.beta,x,S&a.p->contact)};
}
// Project the first end of a common perpendicular onto the opposite
// wall or onto one of its old faces. The cross product of the two
// differently cleared normals is exactly the smaller squared length.
long long returned=0,feet_checked=0;
void return_rows(Data& d,const Event& a,bool all_old){
    auto project=[&](const Side& first,const Side& second){
        I A=pos(-first.norm),B=pos(second.norm);
        if(!A.h||!B.h||A.h>1024*unit||B.h>1024*unit)return;
        auto ratio=[](I x,I y){return x.l?x/(x+y):I(0);};
        I low=ratio(B.lo(),A.hi());
        I high=1-ratio(A.lo(),B.hi());
        I weight=I::raw(max<i64>(0,low.l),min(unit,high.h));
        I bound=root(A.hi()*(B.hi()/(A.hi()+B.hi())));
        Vec v=second.v+weight*(first.v-second.v);
        d.add(v,a.s-bound);
        ++returned;
        if(control&&a.observed>=0){
            if((a.s-bound-dotI(v,actual)).l>0)throw logic_error("common perpendicular at control");
            ++feet_checked;
        }
    };
    Side plain{a.v,square(a.z)};
    EACH(j,all^a.mask){
        // Clearing all but j gives a timelike vector on that edge.
        Side on_edge{a.A[j]*U[j],square(a.A[j])-square(a.s)};
        if(on_edge.norm.l>=0){d.impossible=true;return;}
        project(on_edge,plain);
        EACH(i,a.mask){
            // The selected wall meets all the old walls other than i.
            int T=all^bit(j)^bit(i);
            if(!(T&a.p->contact))continue;
            Side part=clear_wall(a,T);
            if(part.norm.h<=0){d.impossible=true;return;}
            project(on_edge,part);
        }
    }
    if(!all_old)return;
    for(int S=a.mask;S<all;S=(S+1)|a.mask){
        if(countbits(S)==n-1||!(S&a.p->contact))continue;
        bool use=true;
        for(auto part:res[S].parts)if(!(part&a.p->contact)){use=false;break;}
        if(!use)continue;
        Side first=clear_wall(a,S);
        if(first.norm.h>=0)continue;
        project(first,plain);
        EACH(i,a.mask){
            int T=S^bit(i);
            if(!(T&a.p->contact))continue;
            Side part=clear_wall(a,T);
            if(part.norm.h>0)project(first,part);
        }
    }
}
void simultaneous(Data& d,const Event& a,const Event& b,I delta,int S){
    Side c=clear_wall(a,S),f=clear_wall(b,S);
    I A=c.norm,B=f.norm;
    if(A.l<=0||B.l<=0)return;
    I g=delta;
    if(S)g+=pos(dotI(a.beta,matvec(res[S].C,b.beta,b.p->contact&S),a.p->contact&S));
    I x=B*a.s+g*b.s,y=A*b.s+g*a.s;
    I det=A*B-square(g),h=a.s*x+b.s*y;
    if(h.h>512*unit||g.h>32*unit)return;
    Vec V=x*c.v+y*f.v;
    if(det.l>0){
        I t=h.lo();
        if(t.l>0)d.add(V,t/(1+root(det.hi()/(det.hi()+t))));
    }else if(det.h<0){
        I t=root(-det);
        auto foot=[&](const Event& s,const Event& m,Side v,Side u){
            d.add(g*v.v+v.norm*u.v,g*s.s+v.norm*m.s-root(v.norm)*t);
        };
        foot(a,b,c,f);foot(b,a,f,c);
    }else d.add(V,h-root(absI(det)*h));
    ++points;
}
// The same height functional is projected onto the retained normals.
// On each two-face use cotangents of the half angles, with no assumption
// that a projected face is Coxeter. Right angles correspond to u=1 here.
long long circle_tests=0,side_tests=0,angle_caps=0;
I angular_width(I cosine){
    i64 w=min(unit-1,max<i64>(0,cosine.l));
    I u=I::exact(w);
    return root((1-u)/(1+u)).hi();
}
I angular_budget(const array<I,5>& u,int cnt){
    // First positive zero in z^2 of Im(prod (u_j+i*z))/z.
    // Use u_j >= tan(theta_j/2). No unbounded angular factors.
    array<I,6> a{}; a[0]=1;
    for(int j=0;j<cnt;++j){
        assert(u[j].l>0&&u[j].h<=unit);
        for(int k=j+1;k>=1;--k)a[k]+=u[j]*a[k-1];
    }
    if(cnt==3)return a[2].hi();
    if(cnt==4){
        if(a[1].l<unit/512)return I(1);
        return (a[3]/a[1]).hi();
    }
    assert(cnt==5);
    if(a[2].l<unit/512)return I(1);
    return (2*a[4]/(a[2]+root(pos(square(a[2])-4*a[4])))).hi();
}
// In the plane excluding S, the cosine is obtained by clearing the
// old side at j simultaneously with the new wall a.
I adjacent_angle(const Event& a,int j,int S,I norm){
    if(!norm.h)return 0;
    Vec h=matvec(res[S].C,a.beta,S&a.p->contact);
    I r=a.beta[j]-dotI(G[j],h,graph[j]&S);
    I D=res[S|bit(j)].C[j][j];
    if(norm.h<unit/65536)return 0;
    return pos(r*root(D)/root(norm.hi())).lo();
}
void angle_rows(Data& d,const Bounds& box,const Plane& cap,
                int i,int j,I a,I b,I c,int cnt){
    ++circle_tests;
    int S=all^bit(i)^bit(j);
    I k=K[i][j];
    array<I,5> u{angular_width(k),angular_width(a),angular_width(b),angular_width(c),I(1)};
    I cost=angular_budget(u,cnt);
    if(cost.l<unit/4096||cost.l>3*unit)return;
    // The upper bound on the squared Z is cost, even on a triangle
    // where it can exceed 1. The weights are proportional to
    // tan(theta/2)/(tan^2(theta/2)+cost).
    I total=0;
    for(int h=0;h<cnt;++h)total+=u[h]/(square(u[h])+cost);
    if(total.l<unit/4096)return;
    I test=pos(1-cost).lo();
    if(test.l)d.add(U[i]+U[j],(1+k)*root(test));
    // P=alpha X_i+beta X_j with alpha,beta nonnegative.
    // Bound X by its upper endpoints only after taking these coefficients.
    I gap=1-square(k);
    if(gap.l<unit/4096)return;
    Vec P=(box.x[i].hi()/gap)*(U[i]-k*U[j])+(box.x[j].hi()/gap)*(U[j]-k*U[i]);
    Vec tangent{},square_cost{};
    I offset=1,base=1-cost;
    auto edge=[&](int r,int h){
        I w=(u[h]/((square(u[h])+cost)*total)).lo();
        I t=box.t[r],axis=t.lo(),R=complement(axis);
        if(!axis.l||R.h<unit/65536)return;
        // 1-H >= sinh(L_min) (X - tanh(L_max/2)), or zero.
        I m=w*(axis/R.hi());
        I z=jhalf(t.hi()).hi();
        I sq=cost*m*(1+complement(t.hi()).lo());
        tangent=tangent+m*U[r];offset+=m*z;
        square_cost=square_cost+sq*U[r];base-=sq*z;
    };
    edge(i,1);edge(j,2);
    d.add(P-square_cost,base);
    ++side_tests;
    if(!cap.set())return;
    // Support of the norm on all retained coordinates at a known trial
    // direction. cap.image is an interval around the Gram image of that
    // chosen direction. Project it off the two released unit duals.
    Vec y=matvec(res[S].C,cap.image,S);
    I e=dotI(y,cap.image,S);
    if(e.h<=0||e.h>4*unit)return;
    I m=root(pos(e)*cost);
    d.add(-y-m*tangent,-m*offset);
    ++angle_caps;
}

bool pair_rows(Data& d,const Event& a,const Event& b,const Bounds& box,const Plane& cap){
    I delta;
    if(!scaled_contact(a,b,delta))return false;
    simultaneous(d,a,b,delta,0);
    EACH(i,a.mask)EACH(j,b.mask){
        int S=all^bit(i)^bit(j);
        simultaneous(d,a,b,delta,S);
        Side c=clear_wall(a,S),f=clear_wall(b,S);
        if(c.norm.h<=0||f.norm.h<=0)return false;
        I prod=root(pos(c.norm)*pos(f.norm));
        I h=delta+pos(dotI(a.beta,matvec(res[S].C,b.beta,b.p->contact&S),a.p->contact&S));
        I ca=adjacent_angle(a,j,S,c.norm),cb=adjacent_angle(b,i,S,f.norm);
        if(h.l>prod.h){
            angle_rows(d,box,cap,i,j,ca,cb,0,5);
        }else{
            I last=(h.h<prod.l&&prod.l>unit/65536)?(h.lo()/prod.hi()).lo():I(0);
            angle_rows(d,box,cap,i,j,ca,cb,last,4);
        }
        I k=K[i][j].lo();
        I t=root(1-k)/(root(1+k)+root(2));
        if(h.l<prod.h){
            I l=prod.h>0?(h.lo()/prod.hi()).lo():I(0);
            I e=root(pos((1-k)*(1-l))/((1+k)*(1+l)));
            t=I::exact(max(t.h,e.h));
        }
        d.add(U[i]+U[j],(1+k)*root(pos(1-t)/(1+t)));
    }
    return true;
}
// Support of a linear functional in the unit ball with one certified cap.
I cap_lower(const Plane& p,const Vec& u,I norm){
    if(!p.set()||norm.l<=0)return -norm.hi();
    I k=dotI(u,p.image)/norm;
    if(k.l< -p.h.l||k.l>unit)return -norm.hi();
    I s=k.lo();
    return (norm*(s*p.h-p.gap*root(pos(1-square(s))))).lo();
}
struct Ray{
    Vec coeff,dual;
    I size;
    Ray(Vec a):coeff(a),dual(matvec(G,a)),size(root(pos(dotI(a,dual)))){
        AXIS(i)dual[i]=roots[i]*dual[i];
    }
    i64 low(const Plane& p,const Bounds& box)const{
        return max({dotI(coeff,box.f).l,dotI(dual,box.x).l,cap_lower(p,coeff,size).l});
    }
};
struct Family{
    vector<Ray> rays;
    void standard(const List& fixed){
        // Each new direction is only a query. Its actual support is
        // computed with the interval Gram and every possible exit.
        AXIS(i)for(int j=0;j<i;++j){
            rays.emplace_back(U[i]+U[j]);
            if(K[i][j].l){
                rays.emplace_back(U[i]-U[j]);
                rays.emplace_back(U[j]-U[i]);
            }
        }
        for(auto& a:fixed){
            rays.emplace_back(a.v);
            rays.emplace_back(-a.v);
        }
    }
    void axis(const Plane& p){
        if(p.set()){
            rays.emplace_back(p.a);rays.emplace_back(-p.a);
        }
    }
};
bool box_price(Data& d,Bounds& b,Plane& cap,bool observe){
    for(int pass=0;pass<2;++pass){
        Vec lo{},hi{};
        I low=near_floor,high=near_floor;
        AXIS(i){
            I& x=b.x[i];I& t=b.t[i];I& f=b.f[i];
            if(!intersect(x,dotI(U[i],b.f)))return false;
            x.l=max(x.l,jhalf(t.lo()).l);x.h=min(x.h,t.h);
            if(x.l>x.h)return false;
            t.l=max(t.l,x.l);t.h=min(t.h,(2*x.hi()/(1+square(x.hi()))).h);
            if(t.l>t.h)return false;
            d.add(U[i],x.lo());d.add(-U[i],-x.hi());
            Vec e{};e[i]=1;
            d.add(e,f.lo());d.add(-e,-f.hi());
            lo[i]+=roots[i]*x.lo();hi[i]+=roots[i]*x.hi();
            lo=lo+(roots[i]*f.hi())*U[i];hi=hi+(roots[i]*f.lo())*U[i];
            low+=roots[i]*f.hi()*x.lo();high+=roots[i]*f.lo()*x.hi();
        }
        d.add(lo,low);d.add(hi,high);
        if(!propagate(d,b.f))return false;
    }
    Vec xx{},ff{};
    cap=Plane{};
    if(d.exclude(nullptr,nullptr,&xx,nullptr,&ff,nullptr,&cap))return false;
    AXIS(i)if(!intersect(b.f[i],ff[i])||!intersect(b.x[i],xx[i]))return false;
    if(observe){
        if(!check(d))throw logic_error("calibrated common row");
        AXIS(i)if(disjoint(b.f[i],actual[i])||disjoint(b.x[i],dotI(U[i],actual)))
            throw logic_error("calibrated height range");
    }
    return true;
}
// A spherical cap also tests negative thresholds. Only the nonnegative
// integer multipliers from a shifted projection survive in this check.
long long directions=0,prices_used=0,secants=0;
bool sharpen(const Data& d,const Vec& u,I& range,const vector<i64>& weights,int sign){
    if(d.verify(weights))return false;
    array<i128,N+1> z{};
    for(int j=0;j<d.size();++j)if(weights[j]){
        if(weights[j]<0||weights[j]>100000000000000LL)throw logic_error("invalid support multiplier");
        for(int i=0;i<=n;++i)z[i]+=i128(weights[j])*d.rows[j*(n+1)+i];
    }
    i128 top=0;
    for(int i=0;i<=n;++i)top=max({top,z[i],-z[i]});
    if(!top)return true;
    int bits=0;
    while(top>=(i128(1)<<40)){top>>=1;++bits;}
    Vec a{};
    AXIS(i)a[i]=I::exact(small(-((-z[i])>>bits)));
    I b=I::exact(small(z[n]>>bits));
    Vec image=matvec(G,a);
    I sq=dotI(a,image);
    if(sq.l<=unit/1000000)return true;
    I norm=root(sq),h=(b/norm).lo();
    if(h.l>unit)return false;
    if(h.l<=-unit)return true;
    I k=(I(sign)*dotI(u,image)/norm).lo();
    if(k.l< -h.l||k.l>unit)return true;
    I least=k*h-root(pos(1-square(k))*pos(1-square(h)));
    i64& end=sign>0?range.l:range.h;
    if(sign*end<least.l){
        end=sign*least.l;
        ++prices_used;
    }
    return range.l<=range.h;
}
// The choice of shift and the floating linear algebra never enter a
// geometric bound. The certified multipliers always use the unshifted rows.
bool support(const Data& d,const Vec& u,I& range){
    if(d.impossible)return false;
    if(range.h-range.l<unit/4096||d.size()>20000)return true;
    Vec g=matvec(G,u);
    vector<i64> copy=d.rows,weights(d.size());
    vector<double> offset(d.size());
    for(int i=0;i<d.size();++i){
        const i64* a=d.rows.data()+i*(n+1);
        AXIS(j)offset[i]+=g[j].mid()*double(a[j]);
    }
    for(int sign:{1,-1})for(double scale:{.25,1.,4.}){
        if(sign>0?range.l>=unit:range.h<=-unit)continue;
        for(int i=0;i<d.size();++i){
            int h=i*(n+1)+n;
            double t=double(d.rows[h])+scale*sign*offset[i];
            if(!isfinite(t)||abs(t)>0x1p60)return true;
            copy[h]=i64(t);
        }
        fill(weights.begin(),weights.end(),0);
        propose_prices(copy.data(),d.size(),weights.data(),(scale+1)*(scale+1));
        ++directions;
        if(!sharpen(d,u,range,weights,sign))return false;
    }
    return true;
}
// At each removal use the dual unit in the span of the remaining
// old normals. This is an orthonormal basis, in every removal order.
bool secant_prices(Data& d,Bounds& box,Plane& cap,bool observe){
    AXIS(i){
        Vec e{};e[i]=1;
        if(!support(d,e,box.f[i])||!support(d,U[i],box.x[i]))return false;
    }
    if(!box_price(d,box,cap,observe))return false;
    for(int pass=0;pass<3;++pass){
        Vec sum{};
        I threshold=near_floor;
        int S=all;
        AXIS(j){
            int i=pass==0?j:pass==1?n-1-j:first(S);
            if(pass==2)EACH(k,S)if(box.x[k].l>box.x[i].l)i=k;
            const auto& c=res[S].C;
            Vec v=(I(1)/root(c[i][i]))*c[i];
            I t=dotI(v,box.f);
            t.l=max<i64>({0,t.l,cap_lower(cap,v,1).l});
            t.h=min<i64>({unit,t.h,-cap_lower(cap,-v,1).l});
            if(t.h<t.l||!support(d,v,t))return false;
            sum=sum+(t.lo()+t.hi())*v;
            threshold+=t.lo()*t.hi();
            S^=bit(i);
        }
        d.add(sum,threshold);
        ++secants;
    }
    return true;
}
// Return the absolute ranges forced by all assigned walls.
bool attach(Data& d,Bounds& b,Choice& c,const List& fixed,const Plane& cap){
    if(!b.meet(c.a.box))return false;
    d.append(c.a.geometry);
    c.add(d);
    if(d.impossible||!b.meet(c.a.box))return false;
    EACH(i,c.a.mask)EACH(j,c.a.mask&(bit(i)-1)){
        int S=all^bit(i)^bit(j);
        auto cf=clear_wall(c.a,S);
        if(cf.norm.h<=0)return false;
        I ca=adjacent_angle(c.a,j,S,cf.norm),cb=adjacent_angle(c.a,i,S,cf.norm);
        angle_rows(d,b,cap,i,j,ca,cb,0,3);
    }
    for(auto& w:fixed)if(!pair_rows(d,w,c.a,b,cap))return false;
    return true;
}

struct Option{
    int id;
    I range;
    Bounds box;
    Plane cap;
};
struct Slice{
    List known;
    Index ids;
    vector<Option> options;
    Data rows;
    Bounds box;
    Plane cap;
    int uncovered()const{return all^order(known);}
    int least(const Network& g)const{
        Marks fan{};
        for(auto& opt:options)EACH(j,g.choices[opt.id].a.mask)++fan[j];
        int best=-1;
        EACH(j,uncovered())if(best<0||fan[j]<fan[best])best=j;
        return best;
    }
};
// All new walls can block a radial step. Walls not in the edge
// partitions still have a contact gap at every old normal.
long long radials=0,hidden_gains=0,radial_rows=0;
struct Obstruction{
    int mark;
    I low,high,own,others;
};
bool radial(Slice& s,const Network& g){
    Vec u{},w{};
    AXIS(i){u[i]=s.box.t[i].hi();w[i]=roots[i]*u[i];}
    Vec b=matvec(G,w);
    vector<Vec> heights;
    auto record=[&](const Event& a,const Bounds& box){
        if(a.s.l<=unit/65536)return false;
        Vec H{};
        AXIS(i){
            H[i]=pos(a.A[i].hi()/a.s.lo()).hi();
            if(a.mask&bit(i)){
                if(box.t[i].l>unit/65536)H[i]=I::exact(min(H[i].h,(1/box.t[i].lo()).h));
            }else H[i]=I::exact(min({u[i].h,box.t[i].h,H[i].h}));
            if(H[i].h>4096*unit)return false;
        }
        heights.push_back(H);
        return true;
    };
    for(auto& a:s.known)if(!record(a,s.box))return true;
    for(auto& v:s.options)if(!record(g.choices[v.id].a,v.box))return true;
    if(heights.empty())return false;
    auto ray=[&](const Vec& a,int mask){
        ++radials;
        Vec V{};
        EACH(i,mask)V=V+a[i]*U[i];
        I sq=pos(dotI(a,matvec(K,a),mask));
        if(sq.l<=0||sq.h>1024*unit)return true;
        I known=0;
        for(auto& h:heights)known.h=max(known.h,dotI(a,h,mask).h);
        known=known.hi();
        I full=dotI(a,u,mask).hi();
        I old=I::exact(max(known.h,full.h));
        if(old.h>4096*unit)return true;
        if(square(old).h<sq.l)return false;
        // Use a lower bound on d and the largest B before charging the gap.
        I d=root(sq).lo();
        I best=pos(old-root(pos(square(old)-sq.lo()))).lo();
        i64 prior=dotI(a,s.box.x,mask).l;
        if(best.l<prior)best=I::exact(prior);
        if(known.h<full.h&&best.l<d.l){
            vector<Obstruction> terms;
            EACH(i,mask){
                if(!graph[i]||(graph[i]&~mask)||b[i].l<=0)continue;
                I v=I(8192);
                EACH(j,graph[i])v=I::exact(min(v.l,(a[j]/(-G[i][j]*roots[j])).l));
                terms.push_back({bit(i)|graph[i],b[i].lo(),b[i].hi(),a[i]/roots[i],v});
            }
            i64 upper=d.l;
            if(square(known).h>=sq.l)
                upper=min(upper,(known-root(pos(square(known)-sq.lo()))).l);
            for(int step=0;step<8&&!terms.empty()&&upper>best.l+1;++step){
                I trial=I::exact((best.l+upper)/2);
                if(trial.l<unit/2048)break;
                I h=((square(d)-square(trial))/(4*d*trial)).lo();
                int covered=0;
                I cost=0;
                // Any disjoint set gives a price. The loop order is irrelevant.
                for(auto& t:terms)if(!(t.mark&covered)){
                    I loss=I::exact(min((t.own*t.low).l,(t.others*pos(h-t.high)).l));
                    if(loss.l>0){covered|=t.mark;cost+=loss;}
                }
                I cap=I::exact(max(known.h,(full-cost).h));
                if((2*cap*trial).h<(sq.lo()+square(trial)).l){best=trial;++hidden_gains;}
                else upper=trial.l;
            }
        }
        if(best.l>prior){s.rows.add(V,best);++radial_rows;}
        return true;
    };
    // All simple rays on pairs and connected sets of three to five
    // incident directions. Keep also each individual closed neighborhood.
    for(int m=1;m<=all;++m){
        int count=countbits(m);
        if(count<2||count>5)continue;
        if(count>2&&component(first(m),m)!=m)continue;
        Vec a{};
        EACH(i,m)a[i]=1;
        if(!ray(a,m))return false;
    }
    return true;
}
bool pair_ok(const Network& g,int i,int j){
    const auto& a=g.choices[i].near;
    const auto& b=g.choices[j].near;
    return binary_search(a.begin(),a.end(),j)&&binary_search(b.begin(),b.end(),i);
}
struct Layer{
    Network& g;
    vector<Bounds> ranges;
    vector<bool> seen;
    vector<Index> tags;
    int fan=0,leaves=0;
    long long slices=0,tries=0,rejected=0;
    Layer(Network& net):g(net),ranges(g.choices.size()),seen(g.choices.size()),tags(g.choices.size()){}
    Option entry(int id){
        const auto& c=g.choices[id];
        return {id,c.window,c.a.box,c.a.cap};
    }
    bool test(Option& v,const Slice& s,Slice* next=nullptr){
        ++inferences;
        const auto& origin=g.choices[v.id];
        if(!v.box.meet(s.box)||v.cap.disjoint(s.cap))return false;
        for(int id:s.ids)if(!pair_ok(g,v.id,id))return false;
        for(auto& a:s.known)if(!narrow(v.range,origin.a,a))return false;
        // Rebuild only the interval cell, without inheriting a trial vector.
        Event a(*origin.a.p,v.range);
        if(!a.active||!a.box.meet(v.box))return false;
        Choice c(std::move(a),v.id);c.price=origin.price;
        bool actual=measured(s.known)&&c.a.observed>=0;
        Data d=s.rows;
        Bounds b=v.box;
        if(!attach(d,b,c,s.known,s.cap))return false;
        return_rows(d,c.a,next!=nullptr);
        if(!box_price(d,b,v.cap,actual))return false;
        v.box=b;
        if(next){
            next->known=s.known;
            next->known.push_back(std::move(c.a));
            next->ids=s.ids;
            next->ids.push_back(v.id);
            next->rows=std::move(d);
            next->box=b;
            next->cap=v.cap;
            int rem=next->uncovered();
            for(auto& u:s.options){
                if(g.choices[u.id].a.mask&~rem)continue;
                if(pair_ok(g,u.id,v.id)&&u.box.possible(b)&&!u.cap.disjoint(v.cap))
                    next->options.push_back(u);
            }
        }
        return true;
    }
    // If A is selected, some still compatible alternative B must occur
    // in every remaining partition not already covered by A.
    bool complete(Slice& s){
        int rem=s.uncovered();
        int seen=0;
        for(auto& o:s.options)seen|=g.choices[o.id].a.mask;
        return seen==rem;
    }
    bool pairs(Slice& s){
        int rem=s.uncovered();
        if(s.options.size()>600)return true;
        auto first=s.options.begin();
        // Erase only after every option has inspected the same pool.
        vector<bool> keep;
        for(auto& a:s.options){
            int cov=g.choices[a.id].a.mask;
            for(auto& b:s.options){
                int mark=g.choices[b.id].a.mask;
                if(!(mark&~cov)||!pair_ok(g,a.id,b.id)||!a.box.possible(b.box)||a.cap.disjoint(b.cap))continue;
                cov|=mark;
                if(cov==rem)break;
            }
            keep.push_back(cov==rem);
            losses+=cov!=rem;
        }
        int k=0;
        for(auto& a:s.options)if(keep[k++])*first++=a;
        s.options.erase(first,s.options.end());
        return complete(s);
    }
    bool project(Slice& s){
        ++slices;
        if(!complete(s))return false;
        int rem=s.uncovered();
        if(!rem)return true;
        Family family;family.standard(s.known);family.axis(s.cap);
        // All direction bounds are obtained before averaging over cells.
        for(int trial=0;trial<rounds;++trial){
            auto cur=s.options.begin();
            for(auto& opt:s.options){
                ++tries;
                if(test(opt,s))*cur++=opt;
                else ++rejected;
            }
            s.options.erase(cur,s.options.end());
            if(!complete(s)||!pairs(s))return false;
            int have=0;
            Bounds all_bounds[N];
            auto& R=family.rays;
            vector<array<i64,N>> costs(R.size());
            for(auto& alt:s.options){
                int mask=g.choices[alt.id].a.mask;
                EACH(j,mask){
                    if(have&bit(j))all_bounds[j].join(alt.box);
                    else all_bounds[j]=alt.box;
                }
                for(size_t z=0;z<R.size();++z){
                    i64 p=R[z].low(alt.cap,alt.box);
                    EACH(j,mask)if(!(have&bit(j))||p<costs[z][j])costs[z][j]=p;
                }
                have|=mask;
            }
            if(have!=rem)return false;
            EACH(j,rem)if(!s.box.meet(all_bounds[j]))return false;
            for(size_t z=0;z<R.size();++z){
                i64 p=costs[z][first(rem)];
                EACH(j,rem)p=max(p,costs[z][j]);
                if(p>dotI(R[z].coeff,s.box.f).l)s.rows.add(R[z].coeff,I::exact(p));
            }
            if(!box_price(s.rows,s.box,s.cap,measured(s.known)))return false;
            if(!radial(s,g))return false;
            if(!secant_prices(s.rows,s.box,s.cap,measured(s.known))||
               !box_price(s.rows,s.box,s.cap,measured(s.known)))return false;
            family.axis(s.cap);
        }
        return true;
    }
    void note(int id,const Bounds& box){
        if(seen[id])ranges[id].join(box);
        else {ranges[id]=box;seen[id]=true;}
        if(tags[id].empty()||tags[id].back()!=leaves)tags[id].push_back(leaves);
    }
    void retain(const Slice& s){
        ++leaves;
        for(int id:s.ids)note(id,s.box);
        for(auto& v:s.options){
            Bounds b=v.box;
            if(b.meet(s.box)&&!v.cap.disjoint(s.cap))note(v.id,b);
        }
    }
    void push(const Slice& s,int level){
        int j=s.least(g);
        if(j<0||level==max_depth){retain(s);return;}
        for(auto v:s.options){
            if(!(g.choices[v.id].a.mask&bit(j)))continue;
            if(!level)++fan;
            Slice t;
            if(!test(v,s,&t))continue;
            ++subcells;
            if(project(t))push(t,level+1);
        }
    }
    bool together(int i,int j)const{
        const auto& a=tags[i];
        const auto& b=tags[j];
        auto x=a.begin(),y=b.begin();
        while(x!=a.end()&&y!=b.end()){
            if(*x==*y)return true;
            if(*x<*y)++x;
            else ++y;
        }
        return false;
    }
    void run(){
        Slice root;
        root.rows.basics(!control);
        int starting=0;
        for(int i=0;i<int(g.choices.size());++i){
            const auto& c=g.choices[i];
            if(!c.a.active)continue;
            root.options.push_back(entry(i));
            ++starting;
            if(!is_sorted(c.near.begin(),c.near.end()))throw logic_error("unsorted conditional graph");
        }
        if(project(root))push(root,0);
        for(int i=0;i<int(g.choices.size());++i){
            auto& c=g.choices[i];
            if(!seen[i]){c.a.active=false;continue;}
            if(!c.a.active||!c.a.box.meet(ranges[i]))throw logic_error("inconsistent regulated prices");
            erase_if(c.near,[&](int j){return !seen[j]||!together(i,j);});
        }
        cerr<<"input "<<starting<<" fan "<<fan<<" panels "<<slices<<" survivors "<<leaves
            <<" cells "<<tries<<" pruned "<<rejected<<" cuts "<<points
            <<" support "<<losses<<" subcells "<<subcells<<" polygons "<<circle_tests
            <<" angles "<<side_tests<<" caps "<<angle_caps<<" shifts "<<directions
            <<" gains "<<prices_used<<" secants "<<secants
            <<" return "<<returned<<" checked "<<feet_checked<<" rays "<<radials<<" improvements "<<hidden_gains<<" ray rows "<<radial_rows<<endl;
        g.check();
    }
};
// Exact interval data for the one-variable edge moment problem.
// All the retained labels of a closing wall are finite. A dotted
// opening disappears on deletion of the released direction.
void observations(const Network& g,const string& file){
    ofstream out(file);
    if(!out)throw runtime_error("contact output file");
    out<<n<<" "<<unit<<'\n';
    for(int id=0;id<int(g.choices.size());++id){
        const auto& a=g.choices[id].a;
        if(!a.active)continue;
        EACH(i,a.mask){
            if(a.p->dotted&&a.p->anchor!=i)throw logic_error("unremoved dotted opening");
            int S=all^bit(i);
            const Vec& b=a.p->b;
            Vec r=matvec(res[S].C,b,a.p->contact&S);
            I q=pos(dotI(r,b,a.p->contact&S));
            if(q.l>=unit)throw logic_error("nonspherical replacement");
            I k=root(pos(1-q));
            I x=a.A[i];
            if(x.l<=unit/65536)throw logic_error("closing coefficient too small");
            I L=pos(a.z/x);
            I T=a.box.t[i];
            I R=complement(T);
            if(disjoint(R,L*k))throw logic_error("circle interval mismatch");
            // Height on the primary vertex and affine terms for F(R_i).
            out<<id<<" "<<i<<" "<<a.mask<<" "<<a.p->dotted<<" "<<a.observed
               <<" "<<a.p->m[i]<<" "<<T.l<<" "<<T.h<<" "<<L.l<<" "<<L.h<<" "<<k.l<<" "<<k.h;
            AXIS(j){
                if(i==j)out<<" 0 0 0 0";
                else out<<" "<<b[j].l<<" "<<b[j].h<<" "<<r[j].l<<" "<<r[j].h;
            }
            out<<'\n';
        }
    }
    if(!out)throw runtime_error("incomplete contact file");
}
}
int main(int argc,char** argv){
    using namespace common;
    assert(argc==8);
    max_depth=stoi(argv[6]);rounds=stoi(argv[7]);
    cutoff=10;
    string name=argv[1];control=name=="X8";
    int outside=stoi(argv[2]),slices=stoi(argv[3]),passes=stoi(argv[4]);
    if(control)for(int i=0;i<8;++i)for(int j=0;j<i;++j)cin>>supplied_labels[i][j];
    init_old(name,outside);
    setup_prices();fast=4;
    if(control){
        AXIS(i){i64 f;cin>>f;actual[i]=I::raw(f,f+1);}
        int cnt;cin>>cnt;
        for(int k=0;k<cnt;++k){
            Observed a{}; cin>>a.mask>>a.y;
            AXIS(i)cin>>a.m[i];
            witness.push_back(a);
        }
        if(!cin)throw runtime_error("positive control data");
    }
    assert(control||n==9||n==10);
    near_floor=fracI(control?9442:n==9?9917:9979,10000).lo();
    auto raw=profiles();
    setup();Network g;g.make(raw,slices);
    cout<<name<<" side "<<side<<" profiles "<<raw.size()<<" individual "<<g.choices.size()<<flush;
    g.run(passes);Layer grouped(g);grouped.run();observations(g,string(argv[5])+".contacts");g.emit(argv[5]);
    cerr<<" conditional pair visits "<<tests<<" narrowed "<<shortened<<" refreshed "<<refreshes<<endl;
}
