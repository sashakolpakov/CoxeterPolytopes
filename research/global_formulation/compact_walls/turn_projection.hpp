#pragma once
// Project a complete disjunction on one new edge back into the old
// coordinates. The LP for a proposed common cut must exclude its
// reverse in EVERY surviving band. A partial covering is discarded.
#include "across_corners.hpp"
inline long long te_queries=0,te_lp=0,te_saved=0,te_unions=0,te_direct=0;
inline long long te_infeasible=0,te_blocks=0,te_budget=0,te_joined=0;
struct TurnEnvelope{
    const TurnPrice& step;
    const Shift& q;
    int i;
    struct Band {int pattern;I z;Data rows;Vec beta;};
    bool complete=false;
    vector<Band> bands;
    explicit TurnEnvelope(const TurnPrice& price):step(price),q(price.q),i(price.i){}
    static Vec contacts(const StepPattern& p){
        Vec beta{};for(int a=0;a<p.count;++a)beta[p.id[a]]=p.b[a];
        return beta;
    }
    // The old and new rows are already rounded for nonnegative xi.
    // Pick a proposed supporting direction at a floating trial point.
    // Certify a lower level by adding the *opposite* row in each LP.
    bool common(Data& added,const Data& relaxed,const Vec& hint)const{
        struct Suggest {double score;int id,row;};
        vector<Suggest> requests;
        for(int l=0;l<int(bands.size());++l){
            const Data& d=bands[l].rows;
            double best=0;int key=-1;
            for(int j=0;j<d.size();++j){
                auto* a=d.rows.data()+j*(n+1);
                double gap=a[n],size=0;
                AXIS(h){
                    gap-=a[h]*hint[h].mid();
                    size+=double(a[h])*a[h];
                    EACH(k,graph[h]&(bit(h)-1))size+=2.*a[h]*a[k]*G[h][k].mid();
                }
                double score=gap/sqrt(max(1.,size));
                if(isfinite(score)&&score>best){best=score;key=j;}
            }
            if(key<0||best<.00002)return false;
            requests.push_back({best,l,key});
        }
        sort(requests.begin(),requests.end(),[](auto a,auto b){return a.score<b.score;});
        int count=0;
        for(auto item:requests){
            if(++count>3)break;
            auto a=bands[item.id].rows.rows.data()+item.row*(n+1);
            Vec v{};AXIS(h)v[h]=I::exact(a[h]);
            I at=dotI(v,hint),rhs=I::exact(a[n]);
            if(at.h>=rhs.l)continue;
            for(int div:{1,4,32}){
                I level=I::exact(at.h+(rhs.h-at.h)/div);
                bool ok=true;
                for(int j=0;j<int(bands.size());++j)if(j!=item.id){
                    Data d=relaxed;d.append(bands[j].rows);
                    d.add(-v,-level);
                    ++te_lp;
                    if(!d.exclude()){ok=false;break;}
                }
                if(ok){
                    added.add(v,level);
                    ++te_joined;
                    return true;
                }
            }
        }
        return false;
    }
    // Gather a cover of the still possible contacts. Intervals are
    // joined within a single pattern only, keeping the same beta box.
    bool apply(Data& added,const Data& parent,const Vec& hint,bool ceiling,
               int depth=3,int budget=124,bool fixture=false,const AcrossCorners* peers=nullptr){
        if(!q.valid||q.ext.size()>N||!bands.empty())return false;
        I high=1;
        for(auto& e:q.ext){
            I a=e.v[i]/q.length[i];
            if(a.h>=e.s.l||e.s.l<=0)return false;
            I t=pos(a.lo()/e.s.hi()).lo();
            high=I::exact(min(high.h,root(pos(1-square(t))).h));
        }
        StepList catalog;
        catalog.build(q.CC,q.B,i,n);
        if(!catalog.complete)return false;
        ++te_queries;
        Data lean=parent.shortlist(hint);
        for(int id=0;id<int(catalog.patterns.size());++id){
            Vec beta=contacts(catalog.patterns[id]);
            if(!step.spherical(beta)){++ct_lost;continue;}
            i64 lo=unit+1,hi=-1;
            auto visit=[&](auto&& self,I z,int level)->bool{
                if(--budget<0||(!fixture&&stop_now()))return false;
                if(!step.narrow(beta,z))return true;
                Data test=lean;
                if(!step.impose(beta,z,test,ceiling))return true;
                if(peers&&!peers->lift(step,beta,z,test,true))return true;
                ++te_lp;
                if(test.exclude())return true;
                if(level>0&&z.h-z.l>unit/8192){
                    i64 h=(z.l+z.h)/2;
                    return self(self,I::raw(h,z.h),level-1)&&self(self,I::raw(z.l,h),level-1);
                }
                if(peers&&parent.size()+test.size()<23300){
                    test.append(parent);
                    if(test.exclude())return true;
                }
                lo=min(lo,z.l);hi=max(hi,z.h);
                return true;
            };
            if(!visit(visit,I::raw(0,high.h),depth)){++te_budget;return false;}
            if(lo>hi)continue;
            I hull=I::raw(lo,hi);
            Data rows;
            if(!step.impose(beta,hull,rows,ceiling))continue;
            if(peers&&!peers->lift(step,beta,hull,rows,true))continue;
            bands.push_back({id,hull,std::move(rows),beta});
            if(!fixture&&bands.size()>9){++te_budget;return false;}
        }
        ++te_unions;complete=true;
        if(bands.empty()){added.impossible=true;++te_infeasible;return true;}
        if(bands.size()==1){
            ++te_direct;
            added.append(bands[0].rows);
            return true;
        }
        return common(added,lean,hint);
    }
};
// Select pairs of assigned axes only to order valid LP projections.
// The second closer need not be among the currently assigned walls.
inline bool project_next_edges(Data& d,const vector<Wall>& ws,int kept=-1){
    if(n<9||n>10||fold||flag_tail||cutoff<6||ws.size()<2||ws.size()>N)return false;
    Vec hint{};if(d.exclude(&hint))return true;
    int merged=0;
    for(auto& w:ws)merged|=w.mask;
    if(kept>=0)merged&=~bit(kept);
    Star star(ws);
    Index ids{};AXIS(i)ids[i]=i;
    struct Trial {double priority;int item,from,axis;};
    vector<Trial> trials;
    for(int k=0;k<int(ws.size());++k)EACH(a,ws[k].mask&merged){
        ids[a]=n+k;
        Shift q(star,ids);
        ids[a]=a;
        if(!q.valid)continue;
        Vec f{};
        AXIS(j){
            int h=q.ids[j];
            f[j]=(star.s[h]-dotI(star.v[h],hint))/star.z[h];
        }
        double H=((1+dotI(q.mult,f))/q.time).mid();
        EACH(i,merged&~ws[k].mask){
            bool ready=true;double t=0.;
            for(auto& e:q.ext){
                I A=e.v[i]/q.length[i];
                if(A.h>=e.s.l||e.s.l<=0){ready=false;break;}
                t=max(t,A.mid()/e.s.mid());
            }
            if(!ready)continue;
            double Y=dotI(q.UU[i],f).mid();
            double value=t*H-Y-.44*sqrt(max(0.,1.-t*t));
            if(!graph[i]||!graph[a])value+=.1;
            if(!graph[i]&&!ws[k].p->dotted)value+=.15;
            if(isfinite(value))trials.push_back({-value,k,a,i});
        }
    }
    sort(trials.begin(),trials.end(),[](auto a,auto b){return a.priority<b.priority;});
    int jobs=0;
    for(auto [priority,k,a,i]:trials){
        if(++jobs>(ws.size()<4?6:3)||stop_now())break;
        ids[a]=n+k;Shift q(star,ids);ids[a]=a;
        if(!q.valid)continue;
        TurnPrice step(q,i,kept);
        Data rows;
        if(!TurnEnvelope(step).apply(rows,d,hint,unit_cap(),ws.size()<4?4:2))continue;
        if(d.size()+rows.size()>38500)break;
        d.append(rows);te_saved+=rows.size();
        if(d.exclude(&hint)){++te_blocks;return true;}
    }
    return false;
}
