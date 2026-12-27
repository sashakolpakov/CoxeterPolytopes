#pragma once
// Every invocation covers one fixed old Gram and one set of options.
// Cache just the rows for individual, depth-one comparisons. The key
// contains every contact label including both ends of each range.
// Hash collisions only evict old entries. Equality is tested in full.
inline int memo=0;
inline uint64_t requests=0,hits=0,full_hits=0,full_requests=0;
struct WallKey{
    Marks lower{},upper{};
    int axis=-1,closed=0;
    bool dotted=false;
    i64 lo=0,hi=0;
    WallKey()=default;
    explicit WallKey(const Wall& w):lower(w.p->m),upper(w.p->last),axis(w.anchor),
        closed(w.mask),dotted(w.p->dotted),lo(w.y.l),hi(w.y.h){}
    bool operator==(const WallKey&)const=default;
    uint64_t mix()const{
        uint64_t a=uint64_t(lo)*0x9e3779b97f4a7c15ull+hi;
        a=37*a+unsigned(axis+1);
        a=37*a+dotted;
        AXIS(i)if(lower[i])a=131*a+unsigned(lower[i]+i*257)+unsigned(upper[i])*17033ull;
        a*=0x94d049bb133111ebull;
        return a^(a>>32);
    }
};
struct StoredRows{
    WallKey left,right;
    Data d;
    vector<pair<int,i64>> caps;
};
inline void cached(Data& d,const Wall& w,const Wall* a=nullptr){
    if(!memo||!w.possible||(a&&(!a->possible||restricted(w.anchor,a->anchor)))){
        if(!a)w.add(d,1);else pair_rows(d,*a,w,1);
        return;
    }
    constexpr size_t entries=32768;
    static vector<StoredRows> values(entries);
    ++requests;
    WallKey left(w),right=a?WallKey(*a):WallKey{};
    auto& item=values[(left.mix()+31*right.mix())&(entries-1)];
    if(item.left==left&&item.right==right)++hits;
    else{
        item.left=left;
        item.right=right;
        item.d.rows.clear();item.d.impossible=false;
        if(a&&memo>=3&&complements){
            // Reproduce the lower bounds on the two-dimensional
            // projections before the next complementary cone test.
            Mat c{};
            Mat* old=collecting;
            collecting=&c;
            pair_rows(item.d,*a,w,1);
            collecting=old;
            item.caps.clear();
            EACH(i,w.mask)EACH(j,a->mask){
                int u=max(i,j),v=min(i,j);
                if(c[u][v].l>0)item.caps.emplace_back(u*N+v,c[u][v].l);
            }
        }else if(a)pair_rows(item.d,*a,w,1);
        else w.add(item.d,1);
    }
    if(collecting&&a&&memo>=3)for(auto [key,value]:item.caps){
        I& r=(*collecting)[key/N][key%N];
        if(value>r.l)r=I::exact(value);
    }
    d.append(item.d);
}

inline void assigned_pair(Data& d,const Wall& a,const Wall& b){
    if(memo>=3&&pair_depth==1){
        cached(d,b,&a);
        if(unit_cap()&&rotation&&rotation<3&&!d.impossible)
            sine_rows(d,a,b,pos(contact(a,b)),fracI(height_per_mille,1000));
        if(joint==1&&a.p->dotted&&b.p->dotted&&!d.impossible)
            joint_rows(d,a,b,pos(contact(a,b)));
    }else pair_rows(d,a,b);
}

// Unchanged assigned walls recur when another distance is subdivided.
// There is one value of single_depth for the whole search. No cached
// item contains any cap or proposal from the other selected walls.
inline void assigned_rows(Data& d,const Wall& a){
    if(memo<2||!a.possible){a.add(d);return;}
    if(single_depth==1){cached(d,a);return;}
    constexpr int size=8192;
    static vector<StoredRows> table(size);
    ++full_requests;
    WallKey key(a);
    auto& record=table[key.mix()&(size-1)];
    if(record.left==key){++full_hits;d.append(record.d);return;}
    Data result;a.add(result);
    d.append(result);
    if(result.size()<2049){
        record.left=key;record.d=std::move(result);
    }
}
