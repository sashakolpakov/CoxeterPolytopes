// Enumerate divisor orthogonality flats for the full-dimensional transverse sections.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Row=std::array<int,11>;
using Mask=std::uint32_t;
constexpr int Prime=1000000007;
constexpr int Walls=22;
constexpr int D=11;
constexpr Mask Limit=1u<<Walls;
int pop(Mask m) { return __builtin_popcount(m); }
int first(Mask m) { return __builtin_ctz(m); }
int inverse(int x) {
    long long a=x,z=1;
    for (int p=Prime-2;p;p>>=1) {
        if(p&1) z=z*a%Prime;
        a=a*a%Prime;
    }
    return int(z);
}
struct Basis {
    std::array<Row,D> rows{};
    std::array<bool,D> used{};
    bool insert(Row v) {
        for(int i=0;i<D;++i) {
            if(!v[i]) continue;
            if(!used[i]) {
                long long q=inverse(v[i]);
                for(int j=i;j<D;++j) rows[i][j]=int(q*v[j]%Prime);
                used[i]=true;
                return true;
            }
            long long q=v[i];
            for(int j=i;j<D;++j) {
                long long w=(v[j]-q*rows[i][j])%Prime;
                v[j]=int(w<0?w+Prime:w);
            }
        }
        return false;
    }
};
std::array<Row,Walls> walls;
std::vector<unsigned char> rank_table(Limit);
void independent(int start,Mask mask,int r,const Basis& basis) {
    rank_table[mask]=r;
    if(r==D) return;
    for(int j=start;j<Walls;++j) {
        Basis trial=basis;
        if(trial.insert(walls[j])) independent(j+1,mask|(1u<<j),r+1,trial);
    }
}
struct Edge { int a,b; Mask walls; };
struct DSU {
    std::vector<int> p;
    int n;
    explicit DSU(int n):p(n),n(n) { std::iota(p.begin(),p.end(),0); }
    int find(int a) {
        while(p[a]!=a) { p[a]=p[p[a]]; a=p[a]; }
        return a;
    }
    void join(int a,int b) {
        a=find(a);b=find(b);
        if(a!=b) {p[a]=b;--n;}
    }
};
int main() {
    for(auto& row:walls) for(int& z:row) {
        std::cin>>z;
        z=(z%Prime+Prime)%Prime;
    }
    int sym,vertices,nedges;
    std::cin>>sym>>vertices>>nedges;
    std::vector<std::array<int,Walls>> action(sym);
    for(auto& p:action) for(int& z:p) std::cin>>z;
    std::vector<Edge> edges(nedges);
    std::vector<std::array<unsigned char,512>> admissible(nedges);
    for(int i=0;i<nedges;++i) {
        auto &e=edges[i];
        std::cin>>e.a>>e.b>>e.walls;
        unsigned m;
        for(unsigned j=0;j<512;++j) {std::cin>>m;admissible[i][j]=m;}
    }
    if(!std::cin) return 1;
    independent(0,0,0,Basis{});
    for(Mask mask=1;mask<Limit;++mask) if(rank_table[mask]==0) {
        unsigned r=0;
        for(Mask bits=mask;bits;bits&=bits-1)
            r=std::max(r,unsigned(rank_table[mask^(bits&-bits)]));
        rank_table[mask]=r;
    }
    if(rank_table[Limit-1]!=D) return 2;
    std::vector<unsigned char> visited(Limit);
    std::array<int,D> totals{},remaining{},total_reps{},remaining_reps{};
    for(Mask mask=1;mask<Limit;++mask) {
        int r=rank_table[mask];
        if(r<6 || r>10 || visited[mask]) continue;
        bool flat=true;
        for(Mask bits=Limit-1-mask;bits;bits&=bits-1)
            if(rank_table[mask|(bits&-bits)]==r) { flat=false;break; }
        if(!flat) continue;
        int orbit=0;
        for(auto& p:action) {
            Mask image=0;
            for(Mask bits=mask;bits;bits&=bits-1) image|=1u<<p[first(bits)];
            if(!visited[image]) {visited[image]=1;++orbit;}
        }
        if(!visited[mask] || !orbit) return 3;
        ++total_reps[r]; totals[r]+=orbit;
        DSU ds(vertices);
        for(int j=0;j<nedges;++j) {
            auto& e=edges[j];
            Mask non=e.walls&~mask;
            bool bad=pop(non)>3;
            if(!bad) {
                unsigned local=0,bit=1;
                for(Mask bits=e.walls;bits;bits&=bits-1,bit<<=1)
                    if(non&(bits&-bits)) local|=bit;
                bad=!admissible[j][local];
            }
            if(bad) ds.join(e.a,e.b);
            if(ds.n==1) break;
        }
        if(ds.n>1) {
            ++remaining_reps[r]; remaining[r]+=orbit;
            std::cout<<"R "<<mask<<" "<<r<<" "<<orbit<<" "<<ds.n<<"\n";
        }
    }
    for(int r=6;r<=10;++r)
        std::cout<<"S "<<r<<" "<<totals[r]<<" "<<total_reps[r]<<" "<<remaining[r]<<" "<<remaining_reps[r]<<"\n";
}
