#pragma once
// Reinsert a still possible return into one common Gram array. All
// tests below are local to this band. In particular the extra rows
// must never be transferred to different choices of this return.
inline long long jr11_trials=0,jr11_finite=0,jr11_test=0,jr11_cap=0,jr11_solved=0;
inline long long jr11_live=0,jr11_drop=0,jr11_saved=0,jr11_count=0;
inline long long jr11_axes[N][N]{};
struct JointReturns{
    const TurnPrice& step;
    const Shift& q;
    explicit JointReturns(const TurnPrice& a):step(a),q(a.q){}
    // The hidden index is for the measured H8 checks only. Any
    // unfinished request leaves the whole band in consideration.
    bool extend(const Vec& beta,I z,Data& test,const Vec& hint,int limit,int hidden=-1)const{
        if(q.r.total>=XN||q.r.ranged||q.ext.size()>=N||q.time.h>24*unit||
           z.l<unit/64||z.h-z.l>unit/32||test.size()>23000)return true;
        AXIS(j)if(q.r.z[q.ids[j]].l<unit/128)return true;
        ++jr11_trials;
        Star child=q.r;
        int a=child.total;
        if(hidden>=0)child.omit[hidden]=true;
        step.transport(beta,z,child);
        if(child.s[a].h<=0)return false;
        if(child.s[a].h>64*unit)return true;
        child.s[a]=pos(child.s[a]);
        for(int j=0;j<a;++j)if(!child.omit[j]){
            I g=child.angles[a][j],k=z*child.z[j];
            if(!spectrum(g,k))return false;
            if(g.h<(k*cosines[3]).l)child.angles[a][j]=child.angles[j][a]=0;
            else if(k.l>unit/4096&&g.h<=40*unit){
                I c=snap(g/k)*k;
                if(c.l>g.h||c.h<g.l)return false;
                child.angles[a][j]=child.angles[j][a]=both(c,g);
            }
        }
        if(hidden<0&&!ReverseContact(child,a).apply(test))return false;
        Index next=q.ids;
        next[step.i]=a;
        KnownCorners corners(child,next,hidden<0?18:48);
        if(corners.vertices.empty())return true;
        ++jr11_finite;
        int before=test.size();
        auto agenda=corners.requests(test,hint);
        if(!test.impossible){
            Shift end(child,next);
            Index fixed{};
            Vec lower{};
            if(end.valid)end.shadow(test,fixed,lower,&hint);
        }
        jr11_saved+=test.size()-before;
        Vec point{};
        if(test.exclude(&point)){++jr11_cap;return false;}
        if(hidden>=0)return true;
        ++jr11_live;
        int tried=0;
        for(auto [score,k,i]:agenda){
            if(tried>=limit||stop_now()||test.size()>27000)break;
            Shift r(child,corners.vertices[k].ids);
            if(!r.valid||r.time.h>32*unit||r.ext.size()>N)continue;
            ++tried;++jr11_test;
            TurnPrice comparison(r,i);
            Data cuts;
            TurnEnvelope all_turns(comparison);
            bool added=all_turns.apply(cuts,test,point,unit_cap(),3,340);
            if(!all_turns.complete)continue;
            if(added){
                jr11_saved+=cuts.size();test.append(cuts);
                if(test.exclude(&point)){
                    ++jr11_solved;
                    ++jr11_axes[step.i][i];return false;
                }
            }
            if(all_turns.bands.size()<2||all_turns.bands.size()>5)continue;
            int live=0;
            const Data* unique=nullptr;
            for(auto& band:all_turns.bands){
                Data trial=test;
                trial.append(band.rows);
                if(!trial.exclude()){++live;unique=&band.rows;}
                if(live>=2)break;
            }
            if(!live){++jr11_solved;++jr11_axes[step.i][i];return false;}
            if(live==1){test.append(*unique);jr11_saved+=unique->size();}
        }
        return true;
    }
    bool prune(TurnEnvelope& family,const Data& d,const Vec& hint,int limit,int budget=0)const{
        if(!family.complete||d.size()>16100||family.bands.size()>6)return false;
        auto bad=[&](TurnEnvelope::Band& b){
            if(stop_now())return false;
            if(budget>0&&b.z.h-b.z.l>unit/32){
                auto price=[&](auto&& self,I z,int depth)->bool{
                    if(stop_now()||--budget<0)return false;
                    if(!step.narrow(b.beta,z))return true;
                    Data test;
                    if(!step.impose(b.beta,z,test,unit_cap()))return true;
                    if(test.size()+d.size()>24000)return false;
                    test.append(d);
                    Vec trial{};
                    if(test.exclude(&trial))return true;
                    if(z.h-z.l<=unit/32){
                        if(!extend(b.beta,z,test,trial,limit))return true;
                        if(z.h-z.l<=unit/256)return false;
                    }
                    if(depth>=6)return false;
                    i64 mid=(z.l+z.h)/2;
                    return self(self,I::raw(mid,z.h),depth+1)&&self(self,I::raw(z.l,mid),depth+1);
                };
                if(price(price,b.z,0)){++jr11_drop;return true;}
            }
            int old=d.rows.size();
            Data test=d;test.append(b.rows);
            ++jr11_count;
            if(!extend(b.beta,b.z,test,hint,limit)){
                ++jr11_drop;return true;
            }
            if(test.size()<12500&&test.rows.size()>b.rows.rows.size()+old)
                b.rows.rows.assign(test.rows.begin()+old,test.rows.end());
            return false;
        };
        erase_if(family.bands,bad);
        return family.bands.empty();
    }
};
