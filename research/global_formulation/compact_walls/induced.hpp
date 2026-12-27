#pragma once
// Optional stronger use of the SAME list of original and closing
// normals. Every nonsingular spherical n-subset yields an actual vertex.
// Further comparisons never require this list to contain every vertex.
inline int all_depth=0,all_limit=100,all_stage=0,all_rows=1;
inline int all_mode=0,all_trace=0,all_price=0;
inline int try_recent=0;
inline long long recent_calls=0,recent_saves=0;
struct RecentEdge{
    int removed=-1,added=-1,missing=-1;
    bool first(int D,int J,int vacant)const{
        return try_recent&&missing>=0&&D==removed&&J==added&&(vacant&bit(missing));
    }
};
inline RecentEdge recent;
inline optional<VertexHint> recent_corner;
inline long long quick_edge=0,quick_edge_uses=0;
inline bool retry_open_edge(Data& d,const vector<Wall>& ws){
    if(try_recent<2||!recent_corner||recent.missing<0||d.size()>35000)return false;
    Star r(ws);Index id{};
    if(!recent_corner->build(r,id))return false;
    Shift q(r,id);
    if(!q.valid)return false;
    int i=recent.missing;
    for(auto& w:q.ext)if((w.v[i]/q.length[i]).h>=w.s.l)return false;
    ++quick_edge_uses;
    Vec hint{};
    if(d.exclude(&hint))return true;
    if(try_recent>=3){
        recent_corner->impose(d,q,hint);
        if(d.exclude(&hint))return true;
    }
    Data base=d.shortlist(hint);
    Continuation test(q,d,base,i);
    if(test.visit(0,0,0))return false;
    ++quick_edge;return true;
}
inline long long all_saved=0,all_prunes=0,all_calls=0,all_found=0;
inline long long all_searched=0,all_tests=0,all_hits=0,all_joined=0;
struct InducedCorner{
    Shift q;
    int removed,added;
    int vacant=0;
    double score=0;
    explicit InducedCorner(const Star& star,Index id,int removed,int added):
        q(star,id),removed(removed),added(added){}
    void mark(const Vec& hint){
        ++all_found;
        score=1;
        AXIS(j){
            int k=q.ids[j];
            score+=q.mult[j].mid()*((q.r.s[k]-dotI(q.r.v[k],hint))/q.r.z[k]).mid();
            bool clear=true;
            for(auto& w:q.ext)if((w.v[j]/q.length[j]).h>=w.s.l){clear=false;break;}
            if(clear)vacant|=bit(j);
        }
        score/=q.time.mid();
    }
    void add(Data& d,const Vec& hint)const{
        q.add(d,1,{},1);
        if(all_rows>=2)q.rows(d,nullptr,&hint);
        else if(all_rows){
            Index fixed;Vec lower{};
            q.shadow(d,fixed,lower);
        }
    }
    // The extra wall is exterior to each of these subsets. Its time
    // and all its dual coordinates at each vertex use the same contacts.
    bool project(ExtraChoice& a)const{
        Vec b{};
        AXIS(j)b[j]=a.contacts[q.ids[j]]/q.r.z[q.ids[j]];
        Vec v=matvec(q.CC,b);
        I time=(a.s+dotI(q.mult,b))/q.time;
        I sq=dotI(v,b)-square(a.z);
        if(sq.h<=0||!cross_interval(time,root(pos(sq))))return false;
        if(schur_gaps>=2&&sq.h<(square(a.z)/64).l&&separated_band(-1,b,a.z,q.B))return false;
        for(auto& w:q.ext){
            I product=time*w.s-dotI(v,w.b),z=w.z*a.z;
            I joint=product*q.r.z[w.id];
            if(!cross_interval(joint,w.z*a.contacts[w.id]))return false;
            if(!spectrum(product,z))return false;
        }
        AXIS(j){
            I t=v[j]/q.length[j];
            if(time.h<=0||t.h<=0)continue;
            if(schur_gaps>=2&&a.z.l>0&&time.h<200*unit&&t.h<200*unit){
                I d=square(time)-square(t),m=square(a.z);
                if(d.h<(m/64).l&&d.l>-(m/256).l&&separated_band(j,b,a.z,q.B))return false;
            }
            if(t.l>=time.h){
                for(auto& w:q.ext)if((w.v[j]/q.length[j]).l>w.s.h)return false;
            }
            I floor=1;
            if(time.l<t.h)floor=(time.lo()/t.hi()).lo();
            if(t.l<time.h)floor=I::exact(min(floor.l,(t.lo()/time.hi()).l));
            q.axis(a.add,j,floor);
        }
        return !a.add.impossible;
    }
};
using Corners=vector<InducedCorner>;
inline Corners spherical_subsets(const Star& r,const Vec& hint){
    Corners live;
    live.reserve(min(18,all_limit));
    int checked=0;
    // A pair disjoint in the original chamber cannot belong
    // to a common vertex. Skipping optional trials is harmless.
    Index disjoint{};
    if(r.total<=2*n){
        for(int h=n;h<r.total;++h)for(int j=n;j<h;++j)
            if(r.angles[h][j].l>=(r.z[h]*r.z[j]).h)disjoint[h-n]|=bit(j-n);
    }
    // Index the old deletions by D and additions by J. If the
    // ordering of J is changed the set of incident walls is unchanged.
    for(int k=0;k<=min(all_depth,r.total-n);++k){
        for(int J=0;J<bit(r.total-n);++J)if(countbits(J)==k){
            bool allow=true;
            if(r.total<=2*n)EACH(j,J)if(J&disjoint[j]){allow=false;break;}
            if(!allow)continue;
            int compulsory=0;
            EACH(j,J)AXIS(i)if(r.angles[i][n+j].l>=r.z[n+j].h)compulsory|=bit(i);
            for(int D=0;D<=all;++D){
                if(countbits(D)!=k||(D&compulsory)!=compulsory)continue;
                if(int(live.size())>=all_limit||++checked>24000||stop_now())return live;
                Index id{};
                AXIS(i)id[i]=i;
                int rest=D;
                EACH(j,J){int i=first(rest);rest^=bit(i);id[i]=n+j;}
                ++all_searched;
                live.emplace_back(r,id,D,J);
                if(!live.back().q.valid)live.pop_back();
                else live.back().mark(hint);
            }
        }
    }
    return live;
}
inline bool corner_support(Data& d,const List& ws){
    CostMeter clocked(CostMeter::extension);
    ++all_calls;
    Vec hint{};
    if(d.exclude(&hint))return true;
    Star r(ws);
    Corners live=spherical_subsets(r,hint);
    vector<int> order;
    VertexOrder marks;
    int start=d.size();
    for(int i=0;i<int(live.size());++i){
        auto& a=live[i];
        int before=d.size();
        if(before<39500)a.add(d,hint);
        marks.track(a.q,before,d.size());
        if(all_trace>3&&marks.check(d)){
            if(all_trace>4){
                Data sep=d;
                sep.rows.resize(start*(n+1));
                a.add(sep,hint);
                cout<<" complete alone "<<sep.exclude()<<" removed "<<a.removed<<" added "<<a.added
                    <<" t "<<a.q.time<<" base "<<hint<<endl;
                Data test;
                a.q.rows(test,&hint,&hint);
            }
            cout<<" complete sufficient "<<a.removed<<"+"<<a.added
                <<" index "<<i<<" vertices "<<live.size()<<" H "<<a.score<<endl;
            ++all_saved;return true;
        }
        if(a.vacant)order.push_back(i);
    }
    if(all_trace)cout<<" complete corners "<<live.size()<<" unfilled "<<order.size()
        <<" rows "<<d.size()<<" searched "<<all_searched<<endl;
    double cost;
    if(marks.check(d,&hint,&cost)){++all_saved;return true;}
    if(all_trace)cout<<" complete comparison "<<cost<<" xi "<<hint<<endl;
    if(!extension_price)return false;
    sort(order.begin(),order.end(),[&](int a,int b){return live[a].score>live[b].score;});
    auto known=recent;
    if(try_recent)for(int& b:order)if(known.first(live[b].removed,live[b].added,live[b].vacant)){
        swap(b,order.front());break;
    }
    Data base=d.shortlist(hint);
    TwoLists manager(base);
    int limit=support_count?support_count:32;
    for(int k:order){
        auto& here=live[k];
        auto& q=here.q;
        bool learned=known.first(here.removed,here.added,here.vacant);
        int rest=here.vacant;
        while(rest){
            int j=learned&&(rest&bit(known.missing))?known.missing:first(rest);
            rest^=bit(j);
            bool picked=learned&&j==known.missing;
            recent_calls+=picked;
            if(stop_now())return false;
            if(all_mode==1&&(q.ids[j]!=j||graph[j]))continue;
            if(all_mode==2&&q.ids[j]!=j)continue;
            ++all_tests;
            Continuation c(q,d,base,j);
            Choices nodes;
            c.collect=&nodes;
            bool complete=!c.visit(0,0,0);
            if(all_trace>1)cout<<(complete?" complete ":" omitted ")<<here.removed
                <<"+"<<here.added<<"/"<<j+1<<" H "<<here.score
                <<" work "<<c.spent<<" nodes "<<nodes.size()<<endl;
            if(!complete)continue;
            ++all_hits;
            if(all_price){
                auto reject=[&](ExtraChoice& a){
                    for(auto& other:live){
                        if(a.add.size()>3000)break;
                        if(!other.project(a))return true;
                    }
                    Data check=base;check.append(a.add);
                    if(check.exclude())return true;
                    if(all_price>=2&&d.size()+a.add.size()<49000){
                        check=d;check.append(a.add);return check.exclude();
                    }
                    return false;
                };
                auto end=remove_if(nodes.begin(),nodes.end(),reject);
                all_prunes+=nodes.end()-end;
                nodes.erase(end,nodes.end());
            }
            auto remember=[&](){
                if(try_recent){
                    recent={here.removed,here.added,j};
                    if(try_recent>=2)recent_corner.emplace(here.q);
                }
                recent_saves+=picked;
                ++all_saved;return true;
            };
            if(nodes.empty())return remember();
            if(!support_degree)continue;
            if(!manager.add(c,std::move(nodes))||!manager.consistent())return remember();
            ++all_joined;
            if(all_trace>1){
                cout<<" complete surviving";
                for(auto& domain:manager.domains)cout<<" "<<count_if(domain.begin(),domain.end(),[](auto& a){return a.live;});
                cout<<endl;
            }
            if(all_trace>2&&manager.domains.back().size()<=12){
                for(auto& a:manager.domains.back())if(a.live)
                    cout<<" complete contacts "<<a.b<<" z "<<a.z<<" s "<<a.s<<endl;
            }
            if(int(manager.domains.size())>=limit)break;
        }
        if(int(manager.domains.size())>=limit)break;
    }
    return false;
}
