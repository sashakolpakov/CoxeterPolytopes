#pragma once
#include <chrono>
// Optional disjoint wall-clock counters. They never feed a price or
// a branch restriction. Timeouts retain the original incomplete status.
inline int timing=0;
struct CostMeter{
    enum Area {other,price,pair,wall,contract,shift,extension,arc,angles,
               reprice,pack,chart,marginal,foot,polygon,three,fixed,parts,pivot,move,shadow,tree,count};
    using Clock=chrono::steady_clock;
    inline static long long total[count]{};
    inline static Area active=other;
    inline static auto previous=Clock::now();
    Area old=other;
    static void select(Area a){
        auto now=Clock::now();
        total[active]+=chrono::duration_cast<chrono::nanoseconds>(now-previous).count();
        active=a;previous=now;
    }
    explicit CostMeter(Area a){
        if(timing){old=active;select(a);}
    }
    ~CostMeter(){if(timing)select(old);}
    static void show(){
        if(!timing)return;
        select(other);
        static const char* labels[]={"other","price","pair","wall","contract","shift",
            "extension","arc","angles","reprice","pack","chart","marginal","foot",
            "polygon","three","fixed","parts","pivot","move","shadow","tree"};
        cout<<"costs ms";
        for(int i=0;i<count;++i)cout<<" "<<labels[i]<<"="<<total[i]/1000000;
        cout<<endl;
    }
};
