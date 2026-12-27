// Joint first-edge coverage near the ridge of any large finite released angle.
#include "axis_profile_functions.hpp"

namespace {
using namespace occupation;

bool possible_owner(const Graph& original, Profile owner, int i, int order) {
    const I angle=fracI(22,7)/I(order);
    const I gamma=I::raw((1-square(angle)/I(2)).l,unit);
    owner.b[i]=gamma;
    if (!owner.update_retained()) return false;
    const Vec spatial=matvec(C,owner.b);
    const I height2=dotI(owner.b,spatial)-1;
    if (height2.h<=0) return false;
    if (height2.l<=0) return true;  // Inconclusive enclosure.
    const I height=root(height2);
    const I denom=root(height2+pos(1-square(gamma)));
    const I tol=root(2*angle/height.lo());
    const I change=I::raw(-tol.h,tol.h);
    Bounds ranges;
    Vec projection{};
    AXIS(j) if(j!=i) projection[j]=(owner.b[j]-gamma*G[i][j])/denom;
    AXIS(j) {
        if(!intersect(ranges.f[j],projection[j]+change) ||
           !intersect(ranges.x[j],dotI(U[j],projection)+change)) return false;
    }
    Graph local;
    Event selected(owner,I(1));
    if(!selected.active || !selected.box.meet(ranges) ||
       !possible(selected.geometry,selected.box.f) || !selected.price()) return false;
    local.E.push_back(std::move(selected));
    for(const auto& a:original.E) {
        if((a.mask&owner.mask) || !a.box.possible(ranges)) continue;
        Bounds box=a.box;
        if(!box.meet(ranges) || !possible(a.geometry,box.f)) continue;
        if(!local.E[0].consistent(a)) continue;
        Event b=a;
        b.box=box;
        if(b.price()) local.E.push_back(std::move(b));
    }
    local.connect();
    local.propagate(5);
    if(!local.E[0].active) return false;
    for(auto& a:local.E) sort(a.neighbours.begin(),a.neighbours.end());
    vector<int> pool, chosen;
    for(int id:local.E[0].neighbours) {
        const auto& a=local.E[id];
        if(a.active && binary_search(a.neighbours.begin(),a.neighbours.end(),0)) pool.push_back(id);
    }
    return cover(local,owner.mask,pool,chosen);
}
}

int main(int argc,char** argv) {
    using namespace occupation;
    assert(argc==4);
    string name=argv[1];
    assert(name=="D9" || name=="E8");
    int m=stoi(argv[2]),slices=stoi(argv[3]);
    assert(16000<=m && m<=10000000 && 0<slices && slices<=128);
    cutoff=10;
    init_old(name,name=="D9"?0:1);
    setup_prices();
    near_floor=fracI(9917,10000).lo();
    fast=4;
    auto raw=profiles();
    Graph base;
    base.initialize(raw,slices);
    for(const auto& p:raw) if(!p.dotted) {
        EACH(i,p.mask) if(p.m[i]>cutoff && (!p.last[i] || p.last[i]>=m)) {
            bool survives=possible_owner(base,p,i,m);
            cout<<i<<" "<<p.str()<<" "<<survives<<endl;
        }
    }
}
