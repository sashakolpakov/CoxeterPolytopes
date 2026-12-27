// Six-axis signed Gram-kernel support census. The wrapper supplies the checked
// complete corner table and seed orbit multiplicities. This process is serial.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

using Mask = unsigned;
using Crossings = std::array<Mask, 15>;
constexpr Mask all_walls = 4095;
constexpr int walls = 12;
static std::array<std::pair<int,int>,15> axes;
static std::array<std::array<Mask,15>,64> signs;
static std::array<unsigned char,32768> table;
using Signed = std::pair<Mask,Mask>;
struct Black { Mask mask; std::vector<Signed> ordinary, geometric; };
static std::vector<Black> tests;

int weight(Mask s) { return __builtin_popcount(s); }
int lowest(Mask s) { return __builtin_ctz(s); }
bool axis_pair(Mask s) { return (s & (s >> 1) & 0x555) != 0; }

void init(const char *name) {
    std::ifstream f(name, std::ios::binary);
    f.read(reinterpret_cast<char*>(table.data()), table.size());
    if (f.gcount() != static_cast<std::streamsize>(table.size()) || f.peek()!=EOF)
        throw std::runtime_error("Invalid six-mark oracle table");
    int k=0;
    for (int i=0;i<6;++i) for (int j=i+1;j<6;++j) {
        axes[k]={i,j};
        for (int x=0;x<64;++x) signs[x][k]=1u<<(2*((x>>i)&1)+((x>>j)&1));
        ++k;
    }
    for (Mask b=0;b<=all_walls;++b) if (weight(b)==4) {
        Black test{b,{},{}};
        Mask white=all_walls^b;
        for (Mask p=white;p;p=(p-1)&white) {
            Mask rest=white^p;
            for (Mask n=rest;n;n=(n-1)&rest) if (p<n) {
                test.ordinary.emplace_back(p,n);
                if (axis_pair(p) && axis_pair(n)) test.geometric.emplace_back(p,n);
            }
        }
        auto by_size=[](const Signed &a,const Signed &b) {
            return weight(a.first|a.second) < weight(b.first|b.second);
        };
        std::stable_sort(test.ordinary.begin(),test.ordinary.end(),by_size);
        std::stable_sort(test.geometric.begin(),test.geometric.end(),by_size);
        tests.push_back(std::move(test));
    }
    std::sort(tests.begin(),tests.end(),[](const Black& a,const Black& b) {
        return std::make_pair(a.geometric.size(),a.mask)<std::make_pair(b.geometric.size(),b.mask);
    });
}

uint64_t key(const Crossings &m) {
    uint64_t value=0;
    for (int k=0;k<15;++k) value|=static_cast<uint64_t>(m[k])<<(4*k);
    return value;
}

struct Decision {
    int stage, corner, black;  // 0 local, 1 ordinary forcing, 2 sign, 3 geometric sign, 4 survives
};

Decision inspect(const Crossings &m) {
    int corner=1;
    for (int x=0;x<64;++x) {
        int word=0;
        for (int k=0;k<15;++k) if (m[k] & signs[x][k]) word|=1<<k;
        if (!table[word]) return {0,0,-1};
        if (!(table[word]&1)) corner=2;
    }
    std::array<Mask,walls> row{};
    for (int i=0;i<walls;++i) row[i]=1u<<(i^1);
    for (int k=0;k<15;++k) {
        auto [i,j]=axes[k];
        for (Mask s=m[k];s;s&=s-1) {
            int tag=lowest(s), a=2*i+tag/2, b=2*j+tag%2;
            row[a]|=1u<<b;
            row[b]|=1u<<a;
        }
    }
    for (const auto &test: tests) {
        Mask b=test.mask, white=all_walls^b;
        for (;;) {
            Mask before=white;
            for (Mask u=all_walls^white;u;u&=u-1) {
                Mask left=row[lowest(u)] & white;
                if ((left & (left-1)) == 0) white^=left;
            }
            if (!white) return {1,corner,static_cast<int>(b)};
            if (white==before) break;
        }
    }
    std::array<Mask,4096> neigh{};
    for (Mask s=1;s<=all_walls;++s) neigh[s]=neigh[s&(s-1)] | row[lowest(s)];
    std::array<int8_t,4096> conn{}; // 0 unknown, 1 connected, -1 disconnected
    auto connected=[&](Mask s) {
        if (!conn[s]) {
            Mask seen=s & -s;
            for (;;) {
                Mask next=seen | (neigh[seen] & s);
                if (next==seen) break;
                seen=next;
            }
            conn[s]=(seen==s)?1:-1;
        }
        return conn[s]>0;
    };
    auto witness=[&](const Black &t, bool geometric) {
        for (auto [p,n]: geometric ? t.geometric : t.ordinary) {
            if ((p | neigh[n]) != (n | neigh[p])) continue;
            if (!geometric || (connected(p) && connected(n))) return true;
        }
        return false;
    };
    const Black *failed=nullptr;
    for (const auto &t: tests) if (!witness(t,true)) { failed=&t; break; }
    if (!failed) return {4,corner,-1};
    if (!witness(*failed,false)) return {2,corner,static_cast<int>(failed->mask)};
    for (const auto &t: tests) if (&t!=failed && !witness(t,false))
        return {2,corner,static_cast<int>(t.mask)};
    return {3,corner,static_cast<int>(failed->mask)};
}

static std::set<std::pair<int,int>> examples;
struct Census {
    std::array<std::array<int64_t,3>,5> counts{};
    int stage_total=0;
    std::unordered_map<uint64_t,Decision> *known;
    void add(int id, const Crossings &m) {
        auto k=key(m);
        auto it=known->find(k);
        Decision z;
        if (it!=known->end()) z=it->second;
        else {
            z=inspect(m);
            if (z.stage) known->emplace(k,z);
        }
        ++counts[z.stage][z.corner]; ++stage_total;
        if (z.stage && examples.insert({z.stage,z.corner}).second) {
            std::cout<<"EXAMPLE "<<id<<" "<<z.stage<<" "<<z.corner<<" "<<z.black;
            for (auto v:m) std::cout<<" "<<v;
            std::cout<<"\n";
        }
    }
};

void enumerate(int id,const std::array<int,6>& part,Census &scan) {
    Crossings base{};
    std::array<std::array<int,4>,6> options{};
    for (int i=0;i<6;++i) {
        options[i][0]=-1;
        int k=1;
        for (int j=0;j<6;++j) if (j!=i && !(part[i]&(1<<j))) options[i][k++]=j;
        if (k!=4) throw std::runtime_error("Seed needs a 2+3 sign split");
    }
    for (int k=0;k<15;++k) {
        auto [i,j]=axes[k];
        int sig=2*((part[i]>>j)&1)+((part[j]>>i)&1);
        base[k]=1u<<sig;
    }
    auto z=inspect(base);
    std::cout<<"BASE "<<id<<" "<<z.stage<<" "<<z.corner<<" "<<z.black<<"\n";
    for (int tuple=0;tuple<4096;++tuple) {
        std::array<int,6> extra;
        for (int i=0;i<6;++i) extra[i]=options[i][(tuple>>(2*i))&3];
        auto m=base;
        std::vector<int> mutual;
        for (int k=0;k<15;++k) {
            auto [i,j]=axes[k];
            bool a=extra[i]==j, b=extra[j]==i;
            if (a && b) mutual.push_back(k);
            else if (a) m[k]|=base[k]<<2;
            else if (b) m[k]|=base[k]<<1;
        }
        auto expand=[&](auto&& self,size_t pos)->void {
            if (pos==mutual.size()) { scan.add(id,m); return; }
            for (Mask both: {7u,9u,11u,13u,15u}) {
                m[mutual[pos]]=both;
                self(self,pos+1);
            }
        };
        expand(expand,0);
    }
}

int main(int argc, char **argv) {
    if (argc!=3) return 2;
    init(argv[1]);
    std::ifstream seeds(argv[2]);
    if (!seeds) return 3;
    std::unordered_map<uint64_t,Decision> known;
    int id, multiplicity;
    while (seeds>>id>>multiplicity) {
        std::array<int,6> part;
        for (int &x:part) if (!(seeds>>x)) return 4;
        Census census{};
        census.known=&known;
        enumerate(id,part,census);
        std::cout<<"ORBIT "<<id<<" "<<multiplicity<<" "<<census.stage_total;
        for (const auto &row:census.counts) for (auto n:row) std::cout<<" "<<n;
        std::cout<<std::endl;
    }
    if (!seeds.eof()) return 5;
    return 0;
}
