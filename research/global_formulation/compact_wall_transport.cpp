// All pairs of cells share a single centre and one set of edge tangents.
// wall_events.hpp is the frozen definitions of compact_wall_flow.cpp
// up to (but excluding) its driver, as extracted by the table builder.
#include "wall_events.hpp"

namespace transport {
using namespace occupation;
Mat K{},pair_floor{},far_floor{};
long long tests=0,refreshes=0,shortened=0;
void setup(){
    AXIS(i)AXIS(j){
        if(i==j){K[i][j]=1;continue;}
        I k=pos(U[i][j]/roots[j]);
        assert(k.h<unit);
        K[i][j]=k;
        I a=k.lo();
        pair_floor[i][j]=((1+a)*root(jhalf(a))).lo();
        I h=root(1-a)/(root(1+a)+root(2));
        far_floor[i][j]=((1+a)*root(pos((1-h)/(1+h)))).lo();
    }
}
I complement(I a){
    return root(pos(1-square(a)));
}
// Contract old heights in each linear comparison. For an upper
// estimate on the sum, each term takes the endpoint of its sign.
bool propagate(const Data& rows,Vec& f){
    if(rows.impossible)return false;
    for(int row=0;row<rows.size();++row){
        const i64* a=rows.rows.data()+row*(n+1);
        i128 slack=-i128(a[n])*unit;
        AXIS(i)slack+=i128(a[i])*(a[i]>=0?f[i].h:f[i].l);
        if(slack<0)return false;
        AXIS(i)if(a[i]){
            i128 j=a[i],span=f[i].h-f[i].l;
            if(j>0&&span*j>slack)f[i].l=f[i].h-i64(slack/j);
            if(j<0&&-span*j>slack)f[i].h=f[i].l+i64(slack/(-j));
        }
    }
    return true;
}
bool share_component(const Event& a,const Event& b){
    for(int g:res[all].parts)if((a.p->contact&g)&&(b.p->contact&g))return true;
    return false;
}
I cost(const Event& a,const Event& b){
    auto prod=[](const Event& c,const Event& d){
        if(!c.p->dotted)return dotI(c.beta,d.v,c.p->contact);
        return d.v[c.p->anchor]+c.y*dotI(c.p->residual,d.beta,d.p->contact);
    };
    return a.s*b.s-both(prod(a,b),prod(b,a));
}
// If delta is forced positive, no contact with zero cosine is possible.
// Return a lower bound for the actual scaled cosine and a marker for rejection.
bool contact(const Event& a,const Event& b,I delta,I& floor){
    if(delta.h<0)return false;
    floor=0;
    if(delta.l<=0&&share_component(a,b))return true;
    I z=a.z*b.z;
    for(int i=3;i<=cutoff;++i){
        I g=cos_label(i);
        if(!disjoint(delta,g*z)){floor=g.lo();return true;}
    }
    floor=cos_label(cutoff+1).lo();
    return delta.h>=(floor*z).l;
}
struct Choice{
    Event a;
    I window;
    int index;
    Mat price{};
    vector<int> near;
    Choice(Event&& v,int i):a(std::move(v)),window(a.y),index(i),price(pair_floor){}
    // A wall's i-th axial coefficient is d_i when scaled by y.
    // Spherical replacement supplies r_i^2=(1-q_i)z^2/A_i^2.
    bool contract(){
        if(!a.p->dotted)return true;
        int i=a.p->anchor;
        I k=root(pos(1-a.p->q));
        if(!k.l)return true;
        I raw=roots[i]*complement(a.box.t[i]);
        I w=window;
        if(disjoint(k*w,raw))return false;
        if(k.l>unit/1024&&!intersect(window,raw/k))return false;
        return true;
    }
    bool refresh(){
        if(!contract())return false;
        if(window.l==a.y.l&&window.h==a.y.h)return true;
        if(max(window.l-a.y.l,a.y.h-window.h)<unit/1000000)return true;
        ++refreshes;
        Event b(*a.p,window);
        if(!b.active||!b.box.meet(a.box))return false;
        a=std::move(b);
        return true;
    }
    void add(Data& d){
        I den=root(square(a.s)+square(a.z));
        if(den.l>0)d.add(a.v,a.s.lo()/(1+a.z.hi()/den.lo()));
        // The opposite projects into the old component alone with
        // spatial square strictly larger than its own Lorentz square.
        int block=component(a.p->anchor,all);
        if(block!=all){
            Vec v=a.v;EACH(j,all^block)v[j]=0;
            I b=dotI(v,a.beta,a.p->contact&block)-square(a.z);
            if(b.h<=0){d.impossible=true;return;}
            d.add(-v,-root(pos(b)));
        }
        EACH(i,a.mask){
            int S=all^bit(i);
            Vec R=a.p->dotted?a.p->residual:matvec(res[S].C,a.beta,a.p->contact&S);
            I q=a.p->dotted?a.p->q:dotI(R,a.beta,a.p->contact&S);
            if(q.l>=unit){d.impossible=true;return;}
            I k=root(pos(1-q));
            d.add(k*U[i]-R,0);
            if(a.A[i].l>unit/4096){
                I r=(k*a.z)/a.A[i];
                if(r.l>=unit||!intersect(a.box.t[i],complement(r))){d.impossible=true;return;}
            }
            EACH(j,all^a.mask){
                // Project the shadow on j onto the cleared opposite.
                I s2=square(a.s),D=pos(s2-square(a.A[j]));
                I u=pos(a.A[i]-K[i][j]*a.A[j]);
                I R2=pos(square(u)-D*pos(1-square(K[i][j])));
                d.add(D*U[i]+(a.A[i]*a.A[j]-K[i][j]*s2)*U[j],a.s*u-root(D*R2));
                d.add(U[i]+U[j],price[i][j]);
            }
        }
    }
    bool price_box(){
        if(!refresh())return false;
        Data d=a.geometry;
        add(d);
        if(d.impossible)return false;
        AXIS(i){
            d.add(U[i],a.box.x[i].lo());d.add(-U[i],-a.box.x[i].hi());
            Vec e{};e[i]=1;
            d.add(e,a.box.f[i].lo());d.add(-e,-a.box.f[i].hi());
        }
        // Use both upper envelopes for E=sum d_i f_i X_i. At each
        // direction retain one of the two independently valid bounds.
        Vec top{},bias{};
        I offset=near_floor;
        AXIS(i){
            I& t=a.box.t[i]; I& x=a.box.x[i];
            if(!intersect(x,dotI(U[i],a.box.f)))return false;
            x.l=max(x.l,jhalf(t.lo()).l);
            x.h=min(x.h,t.h);
            if(x.l>x.h)return false;
            I h=x.hi();
            t.h=min(t.h,(2*h/(1+square(h))).h);
            t.l=max(t.l,x.l);
            if(t.l>t.h)return false;
            d.add(U[i],x.lo());d.add(-U[i],-x.hi());
            I f=a.box.f[i];
            top[i]=roots[i]*x.lo();
            bias=bias+(roots[i]*f.hi())*U[i];
            offset+=roots[i]*f.hi()*x.lo();
        }
        d.add(top+bias,offset);
        if(!propagate(d,a.box.f))return false;
        auto original=std::move(a.geometry);
        a.geometry=std::move(d);
        bool possible=a.price();
        a.geometry=std::move(original);
        if(!possible)return false;
        AXIS(i)if(!intersect(a.box.x[i],dotI(U[i],a.box.f)))return false;
        return contract();
    }
};
// For a dotted opening y the inequality delta >= g z_a z_b
// reads s_b sqrt(D_i-(1-q_i)y^2) >= P+Ly. Both P and L are
// nonnegative. Enclose the positive endpoint by rational operations.
bool aperture(const Choice& w,const Event& b,I floor,I& y){
    const Event& a=w.a;
    y=w.window;
    if(!a.p->dotted)return true;
    int i=a.p->anchor;
    I p=pos(b.v[i]),l=pos(dotI(a.p->residual,b.beta,b.p->contact)+floor*b.z);
    I r=square(b.s.hi())*C[i][i].hi()-square(p.lo());
    if(r.h<0)return false;
    I A=square(l.lo())+square(b.s.hi())*pos(1-a.p->q).lo();
    I B=p.lo()*l.lo();
    if(A.l<=0)return true;
    if((A.lo()*square(y.lo())+2*B.lo()*y.lo()).l>r.h)return false;
    if((A.lo()*square(y.hi())+2*B.lo()*y.hi()).l<=r.h)return true;
    I divisor=root(square(B.lo())+A.lo()*r.hi())+B.lo();
    if(divisor.l>0&&divisor.l>r.h/2){
        i64 c=(r.hi()/divisor.lo()).h;
        if(c<y.l)return false;
        if(c<y.h){y.h=c;++shortened;}
    }
    return true;
}
struct Network{
    vector<Choice> choices;
    int cover()const{
        int seen=0;
        for(auto& c:choices)if(c.a.active)seen|=c.a.mask;
        return seen;
    }
    void check()const{
        if(!control)return;
        int seen=0;
        for(auto& c:choices)if(c.a.active&&c.a.observed>=0)seen|=c.a.mask;
        if(seen!=all)throw logic_error("positive control lost");
    }
    void make(const vector<Profile>& raw,int slices){
        int cur=0;
        for(auto& p:raw){
            if(p.mask&~component(p.anchor,all))continue;
            if(side&&(p.mask&~native)&&
              ((p.contact&native)||p.mask!=(all^native)||(side==1&&!p.dotted)))continue;
            int parts=p.dotted?slices:1;
            for(int j=0;j<parts;++j){
                I y=p.dotted?I::raw(i128(p.zmax.h)*j/parts,i128(p.zmax.h)*(j+1)/parts):I(1);
                Event a(p,y);
                if(!a.active)continue;
                Choice c(std::move(a),cur++);
                if(c.price_box())choices.push_back(std::move(c));
            }
        }
        check();
        if(cover()!=all)return;
        for(int i=0;i<int(choices.size());++i){
            auto& a=choices[i];
            for(int j=0;j<i;++j){
                auto& b=choices[j];
                if((a.a.mask&b.a.mask)||!a.a.box.possible(b.a.box)||a.a.cap.disjoint(b.a.cap))continue;
                I floor;
                if(!contact(a.a,b.a,cost(a.a,b.a),floor))continue;
                a.near.push_back(j);b.near.push_back(i);
            }
        }
    }
    bool reduce(Choice& c){
        auto& a=c.a;
        auto& edges=c.near;
        auto out=edges.begin();
        int seen=a.mask;
        Bounds boxes[N];
        I aperture_max[N]{};
        Mat cheapest{};
        for(int id:edges){
            auto& r=choices[id];
            const auto& b=r.a;
            if(!b.active||!a.box.possible(b.box)||a.cap.disjoint(b.cap))continue;
            I floor,v,w,g=cost(a,b);
            ++tests;
            if(!contact(a,b,g,floor)||!aperture(c,b,floor,v)||!aperture(r,a,floor,w))continue;
            *out++=id;
            bool far=g.l>=(a.z*b.z).h;
            EACH(j,b.mask){
                if(seen&bit(j)){
                    boxes[j].join(b.box);
                    aperture_max[j]=either(aperture_max[j],v);
                }else{
                    boxes[j]=b.box;aperture_max[j]=v;
                }
                EACH(i,a.mask){
                    I h=far?far_floor[i][j]:pair_floor[i][j];
                    if(!(seen&bit(j))||cheapest[i][j].l>h.l)cheapest[i][j]=h;
                }
            }
            seen|=b.mask;
        }
        edges.erase(out,edges.end());
        if(seen!=all)return false;
        EACH(j,all^a.mask){
            if(!a.box.meet(boxes[j])||!intersect(c.window,aperture_max[j]))return false;
            EACH(i,a.mask)if(cheapest[i][j].l>c.price[i][j].l)c.price[i][j]=cheapest[i][j];
        }
        return c.price_box();
    }
    void run(int passes){
        for(int t=0;t<passes&&cover()==all;++t){
            for(auto& c:choices)if(c.a.active)c.a.active=reduce(c);
            check();
        }
        if(cover()!=all)for(auto& c:choices)c.a.active=false;
        check();
    }
    void emit(const string& file){
        Graph g;
        for(auto& c:choices){c.a.neighbours=std::move(c.near);g.E.push_back(std::move(c.a));}
        g.emit(file);
    }
};
}
int main(int argc,char** argv){
    using namespace transport;
    assert(argc==6);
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
            Observed a; cin>>a.mask>>a.y;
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
    g.run(passes);g.emit(argv[5]);
    cerr<<" conditional pair visits "<<tests<<" narrowed "<<shortened<<" refreshed "<<refreshes<<endl;
}
