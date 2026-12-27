#pragma once
// A proposed vertex contains a record of the current old slots and the
// axes closed by each added normal. It records no numerical information.
// All requirements on a later call are proved again in the new box.
inline int favorites=0,favorite_trace=0,early_vertices=0;
inline long long recalled_tests=0,recalled_vertices=0,recalled_drops=0;
struct VertexHint{
    Index tags{};
    int level=0,parts=0,tree=0;
    explicit VertexHint(const Shift& q):level(move_level),parts(moved_parts),tree(trees){
        AXIS(i)if(q.ids[i]!=i)tags[i]=q.r.source[q.ids[i]]->mask;
    }
    bool build(const Star& r,Index& id)const{
        int taken=0;
        AXIS(i){
            id[i]=i;
            if(!tags[i])continue;
            for(int a=n;a<r.total;++a)if(r.source[a]->mask==tags[i]){
                id[i]=a;break;
            }
            if(id[i]==i||(taken&bit(id[i])))return false;
            taken|=bit(id[i]);
        }
        return true;
    }
    bool operator==(const VertexHint& b)const{return tags==b.tags;}
    void impose(Data& d,const Shift& q,const Vec& p)const{
        int l=move_level,m=moved_parts,t=trees;
        move_level=max(l,level);moved_parts=max(m,parts);trees=max(t,tree);
        q.add(d,1,{},1);q.rows(d,nullptr,trees?&p:nullptr);
        move_level=l;moved_parts=m;trees=t;
    }
};
struct VertexOrder{
    struct Block{
        int start,end;
        VertexHint hint;
    };
    vector<Block> blocks;
    static inline vector<VertexHint> last;
    void track(const Shift& q,int before,int after){
        if(!favorites||!q.valid||before==after)return;
        blocks.push_back({before,after,VertexHint(q)});
    }
    bool check(const Data& d,Vec* hint=nullptr,double* cost=nullptr)const{
        vector<i64> proof;
        if(!d.exclude(hint,cost,nullptr,nullptr,nullptr,favorites?&proof:nullptr))return false;
        if(!favorites||proof.empty())return true;
        vector<VertexHint> next;
        auto keep=[&](const VertexHint& a){
            if(int(next.size())>=favorites)return;
            for(auto& b:next)if(a==b)return;
            next.push_back(a);
        };
        for(auto& b:blocks){
            for(int i=b.start;i<b.end;++i)if(proof.at(i)){
                if(favorite_trace){
                    cout<<" complete mult "<<proof[i]<<" at";
                    AXIS(k)if(b.hint.tags[k])cout<<" "<<k+1<<"="<<b.hint.tags[k];
                    cout<<" row "<<i-b.start<<" rhs "<<I::exact(d.rows[i*(n+1)+n])<<" lhs";
                    AXIS(k)cout<<" "<<I::exact(d.rows[i*(n+1)+k]);
                    cout<<endl;
                }
                keep(b.hint);
            }
        }
        for(auto& a:last)keep(a);
        last.swap(next);
        return true;
    }
    static bool retry(Data& d,const vector<Wall>& ws){
        if(!favorites||last.empty()||d.size()>38000)return false;
        CostMeter clocked(CostMeter::shift);
        Star r(ws);
        Index id{};
        Vec proposed{},height{};
        bool first=true;
        for(auto& a:last)if(a.build(r,id)){
            if(first){
                if(d.exclude(&proposed,nullptr,&height))return true;
                ++recalled_tests;first=false;
            }
            Shift q(r,id);
            if(!q.valid)continue;
            ++recalled_vertices;
            if(q.released>=0&&chord>=2)
                q.edge=EndChord(q.rho,q.tangent,height[q.released]);
            a.impose(d,q,proposed);
            if(d.size()>39000)break;
        }
        if(first||!d.exclude())return false;
        ++recalled_drops;
        return true;
    }
};
