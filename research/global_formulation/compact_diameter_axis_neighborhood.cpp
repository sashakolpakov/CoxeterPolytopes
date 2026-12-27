// Retain the original geometric comparisons, with one common endpoint direction.
#include "wall_events.hpp"

namespace {
using namespace occupation;

bool possible(const Data& data, const Vec& box) {
    if (data.impossible) return false;
    for (int row = 0; row < data.size(); ++row) {
        const auto* a = data.rows.data() + row * (n+1);
        i128 upper = -i128(a[n]) * unit;
        AXIS(i) upper += i128(a[i]) * (a[i] >= 0 ? box[i].h : box[i].l);
        if (upper < 0) return false;
    }
    return true;
}

bool cover(const Graph& g, int mask, const vector<int>& pool, vector<int>& selected) {
    if (mask == all) return true;
    int missing = __builtin_ctz(unsigned(all ^ mask));
    for (int id : pool) {
        const auto& a = g.E[id];
        if (!(a.mask & bit(missing)) || (a.mask & mask)) continue;
        vector<int> next;
        for (int k : pool) {
            const auto& b = g.E[k];
            if (!(b.mask & (mask | a.mask)) && a.box.possible(b.box) &&
                binary_search(a.neighbours.begin(), a.neighbours.end(), k) &&
                binary_search(b.neighbours.begin(), b.neighbours.end(), id)) next.push_back(k);
        }
        selected.push_back(id);
        if (cover(g, mask | a.mask, next, selected)) return true;
        selected.pop_back();
    }
    return false;
}
}

int main(int argc, char** argv) {
    using namespace occupation;
    if (argc != 5) return 1;
    string name=argv[1];
    int axis=stoi(argv[2]), denom=stoi(argv[3]), slices=stoi(argv[4]);
    assert(denom>0 && slices>0 && slices<=256);
    control=name=="X8";
    assert(control || name=="D9");
    if (control) for(int i=0;i<8;++i) for(int j=0;j<i;++j) cin>>supplied_labels[i][j];
    cutoff=10;
    init_old(name,0);
    setup_prices();
    fast=4;
    assert(axis>=0 && axis<n);
    if (control) {
        AXIS(i) { i64 h; cin>>h; actual[i]=I::raw(h,h+1); }
        int count; cin>>count;
        for (int k=0;k<count;++k) {
            Observed a{}; cin>>a.mask>>a.y;
            AXIS(i) cin>>a.m[i];
            witness.push_back(a);
        }
        assert(cin);
    }
    near_floor=fracI(control?9442:9917,10000).lo();
    const I tolerance=fracI(1,denom);
    const I change=I::raw(-tolerance.h,tolerance.h);
    Bounds ranges;
    AXIS(i) {
        const I field=control?actual[i]:(i==axis?I(1)/roots[i]:I(0));
        const I height=control?dotI(U[i],actual):U[i][axis]/roots[axis];
        assert(intersect(ranges.f[i],field+change));
        assert(intersect(ranges.x[i],height+change));
    }
    auto raw=profiles();
    Graph g;
    g.initialize(raw,slices);
    const int originally=g.E.size();
    // Every genuine wall must satisfy its own comparisons on this same box.
    g.E.erase(remove_if(g.E.begin(),g.E.end(),[&](Event& e){
        return !e.box.meet(ranges) || !possible(e.geometry,e.box.f) || !e.price();
    }),g.E.end());
    g.control_check();
    const int localized=g.E.size();
    g.connect();
    g.propagate(6);
    vector<int> pool, selected;
    for (int i=0;i<int(g.E.size());++i) if(g.E[i].active) pool.push_back(i);
    for (auto& e:g.E) sort(e.neighbours.begin(),e.neighbours.end());
    const bool feasible=cover(g,0,pool,selected);
    assert(!control || feasible);
    cout<<originally<<" "<<localized<<" "<<pool.size()<<" "<<feasible;
    for (int k:selected) cout<<" "<<k<<":"<<g.E[k].mask;
    cout<<endl;
    return 0;
}
