#pragma once
inline int enforce_sharing=0;
inline long long forced_pairs=0,count_incidence=0,link_lengths=0,link_rows=0,link_candidates=0;
struct ExtraEdge{
    int mask=0,count=0;
    Index ids{};
    Mat inv{};
    Vec scales{};
    explicit ExtraEdge(const Continuation& e):mask(e.other),count(e.q.r.total),
            ids(e.q.ids),inv(e.inv){
        EACH(j,mask)scales[j]=e.q.r.z[ids[j]];
    }
    // If this extra wall meets the edge, it must be the missing
    // endpoint wall. The opposite endpoint is already known.
    bool forced(const ExtraChoice& w)const{
        Vec b{};
        EACH(j,mask){
            if(scales[j].l<unit/1024||w.contacts[ids[j]].h>80*scales[j].l)return false;
            b[j]=w.contacts[ids[j]]/scales[j];
        }
        return dotI(b,matvec(inv,b,mask),mask).h<=square(w.z).l;
    }
};
struct TwoLists{
    Data& common;
    explicit TwoLists(Data& base):common(base){}
    vector<Choices> domains;
    vector<ExtraEdge> where;
    Vec box{};
    bool initialized=false;
    bool add(const Continuation& e,Choices&& eligible){
        assert(!eligible.empty());
        domains.push_back(std::move(eligible));
        if(!enforce_sharing)return true;
        auto& group=domains.back();
        where.emplace_back(e);
        if(common.size()>5000||stop_now())return true;
        ++link_lengths;
        const auto& q=e.q;
        int j=e.axis;
        I h=group.front().range;
        for(auto& a:group)h=either(h,a.range);
        q.axis(common,j,h.lo());
        if(h.h<unit)q.add(common,-h.hi(),-q.UU[j],0);
        if(common.exclude())return false;
        if(enforce_sharing<2)return true;
        Vec shared{};
        int survivors=0;
        int sole=-1;
        for(int i=0;i<int(group.size());++i){
            auto& a=group[i];
            ++link_candidates;
            Vec p{};p.fill(I::raw(0,unit));
            if(a.add.size()+common.size()<45000){
                Data trial=common;trial.append(a.add);
                if(trial.exclude(nullptr,nullptr,&p)){a.live=false;continue;}
            }
            sole=i;
            if(!survivors)shared=p;
            else AXIS(k)shared[k]=either(shared[k],p[k]);
            ++survivors;
        }
        if(!survivors)return false;
        if(!initialized){box.fill(I::raw(0,unit));initialized=true;}
        int before=common.size();
        AXIS(k){
            if(shared[k].l>box[k].l)common.add(U[k],shared[k].lo());
            if(shared[k].h<box[k].h)common.add(-U[k],-shared[k].hi());
            if(!cross_interval(box[k],shared[k]))return false;
        }
        if(survivors==1&&group[sole].add.size()+common.size()<3000)
            common.append(group[sole].add);
        link_rows+=common.size()-before;
        return !common.exclude();
    }
    bool test(int i,int j,bool& changed){
        auto& A=domains[i];auto& B=domains[j];
        bool live=false;
        for(auto& a:A)if(a.live){
            bool found=false;
            bool mandatory=enforce_sharing&&where[j].forced(a);
            for(auto& b:B)if(b.live){
                bool force=mandatory||(enforce_sharing&&where[i].forced(b));
                forced_pairs+=force;
                ++count_incidence;
                if(a.possible(b,common,force,enforce_sharing?where[i].count:0)){
                    found=true;break;
                }
            }
            if(!found){a.live=false;changed=true;++continued_removals;}
            else live=true;
        }
        return live;
    }
    bool consistent(){
        int last=int(domains.size())-1;
        if(!last)return true;
        int from=last;
        for(int round=0;round<6;++round){
            bool changed=false;
            for(int i=from;i<=last;++i)for(int j=0;j<i;++j){
                if(stop_now())return true;
                if(!test(i,j,changed)||!test(j,i,changed))return false;
            }
            if(!changed)return true;
            from=0;
        }
        return true;
    }
};
#include "induced.hpp"
// Test a necessary two-edge marginal on different lists of continuations.
// The same additional wall may be used more than once.
inline bool bridge_support(const Data& d,const List& ws){
    CostMeter clocked(CostMeter::extension);
    if(!support_degree||!extension_price)return false;
    Vec hint{};
    if(d.exclude(&hint))return true;
    Data common=d.shortlist(hint);
    Star r(ws);
    Index id{};AXIS(j)id[j]=j;
    TwoLists manager(common);
    ++continued_sets;
    for(int a=0;a<int(ws.size());++a)EACH(i,ws[a].mask){
        id[i]=n+a;
        Shift q(r,id);
        id[i]=i;
        if(!q.valid)continue;
        AXIS(j)if(j!=i){
            if(stop_now())return false;
            bool missing=true;
            for(auto& w:q.ext)if((w.v[j]/q.length[j]).h>=w.s.l){missing=false;break;}
            if(!missing)continue;
            Continuation c(q,d,common,j);
            Choices eligible;
            c.collect=&eligible;
            if(c.visit(0,0,0)){
                if(support_trace>1)cout<<" omitted "<<i+1<<"/"<<j+1<<" work "<<c.spent<<" live "<<eligible.size()<<endl;
                continue;
            }
            if(support_trace)cout<<" complete "<<i+1<<"/"<<j+1<<" work "<<c.spent<<" live "<<eligible.size()<<endl;
            continued_nodes+=eligible.size();
            if(eligible.empty()){++continued_drops;return true;}
            if(!manager.add(c,std::move(eligible))||!manager.consistent()){++continued_drops;return true;}
            if(support_count&&int(manager.domains.size())>=support_count)return false;
        }
    }
    return false;
}
