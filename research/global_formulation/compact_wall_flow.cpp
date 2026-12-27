// Project each possible opposite onto the SAME moments at the maximum.
// No step selects an orientation, a first axis, a subregion or a face price.
#include "compact_walls/price.hpp"
#include <fstream>
#include <map>
#include <numeric>

namespace occupation {
constexpr i64 one=unit;
const I whole=I::raw(0,one);
I near_floor;
bool control=false;
Vec actual{};
struct Observed { int mask; i64 y; Marks m; };
vector<Observed> witness;
I jhalf(I t){return t/(1+root(pos(1-square(t))));}
bool disjoint(I a,I b){return a.l>b.h||b.l>a.h;}
bool intersect(I& a,I b){
    if(disjoint(a,b))return false;
    a=both(a,b);
    return true;
}
bool contact_possible(I b,I scale){
    if(b.h<0)return false;
    if(!b.l||b.l<0||b.h>=(scale*cos_label(cutoff+1)).l)return true;
    for(int m=3;m<=cutoff;++m)
        if(!disjoint(b,cos_label(m)*scale))return true;
    return false;
}
// All three sets of intervals are conditional on a single event.
// They enclose the n old heights, n dual heights, and n edge tangents.
struct Bounds{
    Vec f{},x{},t{};
    Bounds(){f.fill(whole);x.fill(whole);t.fill(whole);}
    bool meet(const Bounds& b){
        AXIS(i)if(!intersect(f[i],b.f[i])||!intersect(x[i],b.x[i])||
                   !intersect(t[i],b.t[i]))return false;
        return true;
    }
    void join(const Bounds& b){
        AXIS(i){
            f[i]=either(f[i],b.f[i]);
            x[i]=either(x[i],b.x[i]);
            t[i]=either(t[i],b.t[i]);
        }
    }
    bool possible(const Bounds& b)const{
        AXIS(i)if(disjoint(x[i],b.x[i])||disjoint(t[i],b.t[i])||
                  disjoint(f[i],b.f[i]))return false;
        return true;
    }
};
struct Event {
    const Profile* p;
    int mask,observed=-1;
    bool active=true;
    I y,z,s;
    Vec v{},beta{},A{};
    Data geometry;
    Bounds box;
    Plane cap;
    vector<int> neighbours;
    Event(const Profile& a,I arg):p(&a),mask(a.mask),y(arg){
        int i=a.anchor;
        for(auto& test:witness)if(mask==test.mask&&a.m==test.m&&
             (test.y<0?!a.dotted:a.dotted&&test.y+1>=y.l&&test.y<=y.h)){
            observed=int(&test-witness.data());
        }
        I cost;
        if(a.dotted){
            z=y;beta=y*a.b;beta[i]=pos(1-y*a.rho);
            v=C[i]+y*a.residual;
            cost=C[i][i]-pos(1-a.q)*square(y);
        }else{
            z=1;beta=a.b;v=matvec(C,beta);
            cost=dotI(beta,v)-1;
        }
        if(cost.h<=0){active=false;return;}
        s=root(pos(cost));
        Data& d=geometry;
        d.basics(!control);
        // F of an exterior wall lies in [0,h]. Apply F at a
        // vertex of that wall. The optional sharper h is uniform.
        I h=control?I(1):fracI(11,20);
        d.add(-v,-s); d.add(v,s-z*h);
        AXIS(j){
            box.f[j].h=h.h;
            A[j]=pos(v[j]/roots[j]);
            if(mask&bit(j)){
                if(!A[j].h||s.l>A[j].h){active=false;return;}
                if(A[j].l)active=intersect(box.t[j],s/A[j]);
                else box.t[j].l=(s.lo()/A[j].hi()).l;
            }else if(s.h){
                // At the far endpoint of j the normal of this
                // wall makes a nonpositive product with its opposite.
                box.t[j].l=(A[j].lo()/s.hi()).l;
            }
            if(!active||box.t[j].l>one){active=false;return;}
        }
        // Project away old normals. Both signs give comparisons
        // with F(p)=1. Test every old subset meeting the new wall.
        for(int S=1;S<all;++S){
            int J=S&a.contact;
            if(!J)continue;
            bool use=true;
            for(int b:res[S].parts)if(!(b&J)){use=false;break;}
            if(!use)continue;
            Vec r=matvec(res[S].C,beta,J);
            I k=square(z)-dotI(r,beta,J);
            if(k.h<0)d.add(v-r,s-root(-k));
            if(k.l>0){
                // F(w') <= s sqrt(k)/(sqrt(s^2+k)+sqrt(k))
                // for the wall projected off the old span.
                d.add(v-r,s.lo()/(1+root(k.hi()/(pos(cost).lo()+k.hi()))));
            }
        }
    }
    bool price(){
        Data d=geometry;
        Vec top{},bias{};
        I offset=near_floor;
        AXIS(j){
            I t=box.t[j],x=box.x[j];
            x.l=max(x.l,jhalf(t.lo()).l);
            x.h=min(x.h,t.h);
            if(x.l>x.h)return false;
            box.x[j]=x;
            box.t[j].h=min(t.h,(2*x.hi()/(1+square(x.hi()))).h);
            if(box.t[j].h<t.l)return false;
            d.add(U[j],x.lo());d.add(-U[j],-x.hi());
            Vec e{};e[j]=1;
            d.add(e,box.f[j].lo());d.add(-e,-box.f[j].hi());
            // E = sum d_j f_j X_j. Use a product majorant on
            // each interval and keep the same centre in the sum.
            top[j]=roots[j]*x.hi();
            bias=bias+(roots[j]*box.f[j].lo())*U[j];
            offset+=roots[j]*box.f[j].lo()*x.hi();
        }
        d.add(top+bias,offset);
        Vec x{},f{};
        cap=Plane{};
        if(d.exclude(nullptr,nullptr,&x,nullptr,&f,nullptr,&cap))return false;
        AXIS(j)if(!intersect(box.x[j],x[j])||!intersect(box.f[j],f[j]))return false;
        if(observed>=0){
            for(int k=0;k<d.size();++k){
                auto a=d.rows.data()+k*(n+1);
                I slack=-I::exact(a[n]);
                AXIS(j)slack+=I::exact(a[j])*actual[j];
                if(slack.h<0)throw domain_error("bad H8 mass inequality");
            }
            AXIS(j)if(disjoint(box.f[j],actual[j])||disjoint(box.x[j],dotI(U[j],actual)))
                throw domain_error("bad H8 height enclosure");
        }
        return true;
    }
    bool consistent(const Event& b)const{
        if((mask&b.mask)||!box.possible(b.box))return false;
        I product=both(dotI(v,b.beta,b.p->contact),dotI(beta,b.v,p->contact));
        I delta=s*b.s-product;
        if(!contact_possible(delta,z*b.z))return false;
        return !cap.disjoint(b.cap);
    }
};
struct Graph {
    vector<Event> E;
    void control_check()const{
        int seen=0;
        for(auto& a:E)if(a.active){
            if(a.observed>=0)seen|=a.mask;
        }
        if(control&&seen!=all)throw domain_error("H8 marginal removed");
    }
    bool span()const{
        int covered=0;
        for(auto& a:E)if(a.active)covered|=a.mask;
        return covered==all;
    }
    void initialize(const vector<Profile>& raw,int slices){
        for(auto& a:raw){
            if(a.mask&~component(a.anchor,all))continue;
            if(side&&(a.mask&~native)){
                if((a.contact&native)||a.mask!=(all^native)||(side==1&&!a.dotted))continue;
            }
            int parts=a.dotted?slices:1;
            for(int j=0;j<parts;++j){
                I y=a.dotted?I::raw(i128(a.zmax.h)*j/parts,i128(a.zmax.h)*(j+1)/parts):I(1);
                Event w(a,y);
                if(!w.active||!w.price())continue;
                E.push_back(std::move(w));
            }
        }
        control_check();
    }
    void connect(){
        if(!span())return;
        for(int i=0;i<int(E.size());++i)
            for(int j=0;j<i;++j)if(E[i].consistent(E[j])){
                E[i].neighbours.push_back(j);
                E[j].neighbours.push_back(i);
            }
    }
    // Conditional marginal equations imply support in the union
    // along *every* axis. Intersect their interval hulls.
    bool update(Event& a){
        int seen=a.mask;
        Bounds boxes[N];
        auto& v=a.neighbours;
        auto it=v.begin();
        for(int id:v){
            const auto& b=E[id];
            if(!b.active||!a.box.possible(b.box)||a.cap.disjoint(b.cap))continue;
            *it++=id;
            EACH(i,b.mask){
                if(seen&bit(i))boxes[i].join(b.box);
                else boxes[i]=b.box;
            }
            seen|=b.mask;
        }
        v.erase(it,v.end());
        if(seen!=all)return false;
        EACH(i,all^a.mask)if(!a.box.meet(boxes[i]))return false;
        return a.price();
    }
    void propagate(int passes){
        for(int pass=0;pass<passes&&span();++pass){
            for(auto& a:E)if(a.active)a.active=update(a);
            control_check();
        }
        if(!span())for(auto& a:E)a.active=false;
        control_check();
    }
    void emit(const string& file)const{
        ofstream out(file); if(!out)throw runtime_error("output file");
        auto emit=[&](const Vec& v){AXIS(i)out<<" "<<v[i].l<<" "<<v[i].h;out<<'\n';};
        out<<n<<" "<<near_floor.l<<" "<<one<<'\n';
        AXIS(i)emit(C[i]);
        int count=0;
        for(auto& a:E)if(a.active)++count;
        out<<count<<'\n';
        long long pairs=0;
        for(int i=0;i<int(E.size());++i)if(E[i].active){
            const auto& a=E[i];
            out<<i<<" "<<a.mask<<" "<<a.p->contact<<" "<<a.p->dotted<<" "<<a.observed<<'\n';
            emit(a.box.f);emit(a.box.x);emit(a.box.t);
            int present=a.mask;
            for(int j:a.neighbours)if(E[j].active&&a.consistent(E[j])){
                out<<' '<<j;
                if(i<j)++pairs;
                present|=E[j].mask;
            }
            out<<'\n';
            if(control&&a.observed>=0&&present!=all)throw domain_error("actual H8 pairing");
        }
        if(!out)throw runtime_error("incomplete output");
        cout<<" active "<<count<<" pairs "<<pairs<<" prices "<<checks<<" certified "<<accepted<<endl;
    }
};
}
int main(int argc,char** argv){
    using namespace occupation;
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
    Graph g;g.initialize(raw,slices);
    cout<<name<<" side "<<side<<" profiles "<<raw.size()<<" individual "<<g.E.size()<<flush;
    g.connect();g.propagate(passes);g.emit(argv[5]);
}
