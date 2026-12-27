#pragma once
// Continue a surviving disjunction on an actual edge at the vertex
// just obtained. Noncompletion of the next list keeps the candidate.
inline int extra_levels=0,extra_axes=0,extra_count=0,extra_limit=0;
inline long long further_drops=0,further_calls=0,further_trials=0,further_nodes=0;
struct NextWalk{
    const Star& r;
    const Data& rows;
    int budget=0;
    bool check(const Shift& q,int axis,int level){
        if(stop_now()||level<1||q.r.total+1>=XN||rows.size()>37000||budget>=extra_limit)return false;
        for(auto& w:q.ext)if((w.v[axis]/q.length[axis]).h>=w.s.l)return false;
        ++budget;++further_trials;
        Vec point{};
        if(rows.exclude(&point))return true;
        Data base=rows.shortlist(point);
        Continuation c(q,rows,base,axis);
        Choices nodes;
        c.collect=&nodes;
        if(c.visit(0,0,0))return false;
        ++further_calls;
        for(auto& a:nodes){
            if(stop_now()||budget>=extra_limit)return false;
            if(a.z.l<unit/1024||a.s.h>48*a.z.l)return false;
            ++further_nodes;
            Data trial=base;
            trial.append(a.add);
            Star child=q.r;
            int add=child.total++;
            child.s[add]=a.s;child.z[add]=a.z;child.v[add]=a.v;
            for(int k=0;k<add;++k)child.angles[add][k]=child.angles[k][add]=a.contacts[k];
            Index where=q.ids;
            where[axis]=add;
            Shift here(child,where);
            if(!here.valid)return false;
            here.rows(trial,nullptr,&point);
            if(trial.exclude())continue;
            if(level<2)return false;
            NextWalk path{child,trial,budget};
            bool cut=path.search(here,axis,level-1);
            budget=path.budget;
            if(!cut)return false;
        }
        ++further_drops;
        return true;
    }
    bool search(const Shift& q,int skip,int level){
        int rest=all;
        if(skip>=0)rest^=bit(skip);
        int order=0;
        // First follow a side of the polygon that led to this vertex.
        for(int pass=0;pass<2;++pass){
            AXIS(i)if((rest&bit(i))&&(q.ids[i]==i)==bool(pass)){
                if(order>=extra_axes||budget>=extra_limit||stop_now())return false;
                bool empty=true;
                for(auto& w:q.ext)if((w.v[i]/q.length[i]).h>=w.s.l){empty=false;break;}
                if(!empty)continue;
                ++order;
                if(check(q,i,level))return true;
            }
        }
        return false;
    }
};
inline bool deeper_walk(const Data& d,const List& ws){
    if(!extension_price||extra_levels<1||!extra_limit||ws.empty()||stop_now())return false;
    Vec point{};
    if(d.exclude(&point))return true;
    Star r(ws);
    NextWalk walk{r,d};
    Corners live=spherical_subsets(r,point);
    int count=0;
    for(auto& a:live)if(a.vacant&&a.removed){
        if(count++>=extra_count||walk.budget>=extra_limit||stop_now())return false;
        if(walk.search(a.q,-1,extra_levels))return true;
    }
    return false;
}
