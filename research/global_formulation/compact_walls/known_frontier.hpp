#pragma once
// The collection is allowed to stop at any number of genuine corners.
// An unrepresented neighbour is always a possible boundary edge.
inline long long frontier_calls=0,fs_vertices=0,fs_boundary=0,fs_saturated=0;
inline long long fs_new=0,fs_closed=0,fs_lost=0,fs_specs=0,fs_priced=0;
inline long long fs_single=0,fs_many=0,fs_advances=0;
struct KnownCorners{
    const Star& r;
    struct Recorded { Index ids;int mask; };
    vector<Recorded> vertices;
    vector<int> boundary;
    static int support(const Index& ids){
        int s=0;AXIS(i)s|=bit(ids[i]);return s;
    }
    bool contains(int s)const{
        for(auto& v:vertices)if(v.mask==s)return true;
        return false;
    }
    // Two different occurrences of the same (n-1)-set give the
    // endpoints of that edge. A single occurrence is left open.
    void frontier(){
        vector<int> edges;
        for(auto& v:vertices)EACH(h,v.mask)edges.push_back(v.mask^bit(h));
        sort(edges.begin(),edges.end());
        for(int j=0;j<int(edges.size());){
            int k=j+1;while(k<int(edges.size())&&edges[k]==edges[j])++k;
            if(k!=j+2)boundary.push_back(edges[j]);
            j=k;
        }
        fs_boundary+=boundary.size();fs_vertices+=vertices.size();
    }
    KnownCorners(const Star& data,Index seed,int budget=64):r(data){
        ++frontier_calls;
        int S=support(seed);assert(countbits(S)==n);
        EACH(h,S)if(r.omit[h])return;
        Shift start(r,seed);
        if(!start.valid)return;
        vertices.push_back({seed,S});
        for(int a=0;a<int(vertices.size())&&int(vertices.size())<budget;++a){
            auto v=vertices[a];
            Shift q(r,v.ids);
            if(!q.valid)continue;
            for(auto& w:q.ext)AXIS(i){
                if(w.s.h<=0||(w.v[i]/q.length[i]).l<=w.s.h)continue;
                int s=(v.mask^bit(v.ids[i]))|bit(w.id);
                if(contains(s)||int(vertices.size())>=budget)continue;
                Index ids=v.ids;ids[i]=w.id;
                // Directly certify the next finite vertex, independently
                // of the decision to test this exchange.
                if(Shift(r,ids).valid)vertices.push_back({ids,s});
            }
        }
        frontier();
    }
    bool closed(int J)const{
        for(int s:boundary)if(!(J&~s))return false;
        return true; // used only for subsets of a certified vertex
    }
    // If the missing wall meets a face through a recorded vertex,
    // some boundary edge of that face must remain. First try the
    // perpendicular contacts. Then use spherical enlargements.
    bool excludes(const Star& child,int a)const{
        if(vertices.empty()||child.z[a].l<=0)return false;
        int orth=0,live=0;
        array<I,XN> h{};
        for(int j=0;j<r.total;++j)if(!r.omit[j]&&j!=a&&r.z[j].l>0){
            I c=pos(child.angles[a][j]),b=child.z[a]*r.z[j];
            if(c.h<(b*cosines[3]).l){orth|=bit(j);live|=bit(j);}
            else if(c.h<b.l){
                live|=bit(j);h[j]=(c.hi()/b.lo()).hi();
            }
        }
        for(auto& v:vertices){
            int fixed=orth&v.mask;
            if(closed(fixed)){++fs_saturated;return true;}
            int options=live&v.mask&~fixed;
            if(!options||!closed(fixed|options))continue;
            Shift q(r,v.ids);
            if(!q.valid)continue;
            Vec b{};int sites=0;
            AXIS(j)if(options&bit(v.ids[j])){
                b[j]=h[v.ids[j]];sites|=bit(j);
            }
            // The full inverse majorizes the inverse on a retained
            // subset. The proposed extra contacts outside it are zero.
            auto meets=[&](int set){
                int full=fixed;EACH(j,set)full|=bit(v.ids[j]);
                if(!closed(full))return false;
                return dotI(b,matvec(q.CC,b,set),set).h<unit;
            };
            if(meets(sites)){++fs_saturated;return true;}
            EACH(j,sites)if(meets(bit(j))){++fs_saturated;return true;}
        }
        return false;
    }
    // The same normalized functional is evaluated at all witnessed
    // vertices. Gaps from an exterior wall along a missed axis and
    // gaps from a genuine closure have different formulas.
    struct Edge{double score;int corner,axis;};
    vector<Edge> requests(Data& d,const Vec& hint)const{
        vector<Edge> agenda;
        for(int a=0;a<int(vertices.size());++a){
            if(d.size()>28000)break;
            auto& v=vertices[a];
            Shift q(r,v.ids);
            if(!q.valid)continue;
            TurnPrice chart(q,0);
            chart.upper(d,{1,{}},1);
            Vec f{};
            AXIS(i){
                int k=q.ids[i];
                f[i]=(r.s[k]-dotI(r.v[k],hint))/r.z[k];
            }
            double H=((1+dotI(q.mult,f))/q.time).mid();
            Index owner{};owner.fill(-1);
            AXIS(i){
                bool possible=false;I floor=0;
                for(auto& w:q.ext){
                    I A=pos(w.v[i]/q.length[i]);
                    if(A.h>=w.s.l||w.s.l<=0)possible=true;
                    if(A.h<=0||w.s.h<=0)continue;
                    I v=I(1);
                    if(w.s.l<A.h)v=pos(w.s.lo()/A.hi()).lo();
                    if(A.l<w.s.h)v=I::exact(min(v.l,(A.lo()/w.s.hi()).l));
                    if(v.l>floor.l)floor=v;
                    if(A.l>w.s.h){
                        if(owner[i]>=0&&owner[i]!=w.id){d.impossible=true;return {};}
                        owner[i]=w.id;
                        chart.upper(d,{-(w.s.hi()/A.lo()).hi(),q.UU[i]},0);
                    }
                }
                if(floor.l>0)chart.upper(d,{1,-floor*q.UU[i]},root(pos(1-square(floor))));
                if(owner[i]>=0){
                    for(int j=0;j<i;++j)if(owner[j]>=0&&owner[j]!=owner[i]){
                        I k=q.K[i][j].lo();
                        if(k.l<=0||k.l>=unit)continue;
                        I t=root(2*k/(1+k)).lo();
                        chart.upper(d,{1,-released_slope(k,t)*(q.UU[i]+q.UU[j])},
                                    root(pos(1-square(t))));
                    }
                }
                if(possible||q.ext.size()>N)continue;
                double t=floor.mid(),Y=dotI(q.UU[i],f).mid();
                double score=t*H-Y-double(height_per_mille)/1000*sqrt(max(0.,1.-t*t));
                // Prefer a continuation with few possible attachments.
                if(q.B[i][i].l==unit&&q.CC[i][i].h<=unit+5000)score+=.075;
                if(isfinite(score))agenda.push_back({-score,a,i});
            }
        }
        sort(agenda.begin(),agenda.end(),[](auto a,auto b){return a.score<b.score;});
        return agenda;
    }
};
// True means excluded. A singleton pattern is carried as a whole
// length interval, with its contacts against all previous normals.
inline bool follow_forced(Data& d,const vector<Wall>& ws,int passes){
    if(fold||n<9||n>10||flag_tail||!ray_terms||!ray_clip||!unit_cap()||
       cutoff<6||ws.empty()||ws.size()>N||d.size()>23500)return false;
    Star r(ws);
    Index seed{};AXIS(j)seed[j]=j;
    Vec hint{};
    if(d.exclude(&hint))return true;
    for(int iter=0;iter<passes;++iter){
        if(stop_now()||r.total>=XN||r.total>n+N||d.size()>26000)break;
        KnownCorners graph(r,seed);
        auto agenda=graph.requests(d,hint);
        if(d.exclude(&hint)){++fs_closed;return true;}
        bool changed=false;
        int jobs=0;
        for(auto [priority,k,i]:agenda){
            if(stop_now()||++jobs>26||d.size()>29000)break;
            auto& v=graph.vertices[k];
            Shift q(r,v.ids);if(!q.valid)continue;
            TurnPrice step(q,i);
            TurnEnvelope family(step);
            Data added;
            bool priced=family.apply(added,d,hint,true,3,530);
            if(!family.complete)continue;
            if(priced){
                d.append(added);
                if(d.exclude(&hint)){++fs_priced;return true;}
            }
            int yes=0;
            Star only=r;
            for(auto& band:family.bands){
                if(band.z.l<unit/96||band.z.h-band.z.l>unit/20){++yes;continue;}
                Star child=r;
                int a=child.total;
                step.transport(band.beta,band.z,child);
                if(child.s[a].h<0)continue;
                if(child.s[a].h>64*unit){++yes;continue;}
                child.s[a]=pos(child.s[a]);
                bool good=true;
                for(int j=0;j<a;++j)if(!spectrum(child.angles[a][j],child.z[j]*child.z[a])){
                    good=false;break;
                }
                if(!good){++fs_specs;continue;}
                if(graph.excludes(child,a))continue;
                ++yes;
                if(yes==1)only=child;
            }
            if(!yes){++fs_lost;return true;}
            if(yes!=1){++fs_many;continue;}
            ++fs_single;
            if(only.total==r.total)continue;
            // The new vertex is now genuine even if the interval
            // Gram test fails to certify its pivots a second time.
            Index next=q.ids;next[i]=r.total;
            if(!Shift(only,next).valid)continue;
            ++fs_new;
            r=only;
            changed=true;
            break;
        }
        if(!changed)break;
        ++fs_advances;
    }
    return false;
}
