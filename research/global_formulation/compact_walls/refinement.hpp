#pragma once
#include "continuation_lp.hpp"
#include "turn_projection.hpp"
#include "known_frontier.hpp"
#include "shared_returns.hpp"
#include "direction_support.hpp"
#include "pending_steps.hpp"
#include "additional_exits.hpp"
#include "corner_exits.hpp"
#include "earlier_turn.hpp"
// Reuse the common spherical cap after all closing walls are assigned.
// A limit ends this contraction and returns to the full interval cover.
inline int active_contract(vector<Wall>& ws,Data& d){
    Vec hint{},X{};
    Vec f{};
    if(d.exclude(&hint,nullptr,&X,nullptr,secants>=3&&prior?&f:nullptr))return -1;
    triangular_norm(d,ws,hint);
    if(polish||recap>=3)
        refine_heights(d,hint,X,all,max(polish,recap-1));
    if(!propagate_heights(d,X))return -1;
    if(tilts&&!tilted_prices(d,hint,X,secants>=3&&prior?&f:nullptr))return -1;
    if(propagate)impose_heights(d,X);
    {
        DiameterScope near_price(ws);
        if(prior&&secants)at_origin(d,X,secants>=3?&f:nullptr,&hint);
        if(secants>=3&&multiply)product_rows(d,X,f,hint,ws.size());
        for(auto& face:through)face.impose(d,X);
        if(secants>=3&&prior&&face_frames)face_supports(d,X,f,hint,ws.size());
    }
    if(ray_terms)ray_prices(d,ws,{},hint,X);
    bool substantial=false;
    i64 widths[N]{};
    for(size_t k=0;k<ws.size();++k)widths[k]=ws[k].y.h-ws[k].y.l;
    for(auto& w:ws){
        i64 width=w.y.h-w.y.l;
        if(!cut_chart(X,w))return -1;
        substantial|=width>unit/1000000&&4*(w.y.h-w.y.l)<3*width;
    }
    if(!contract(ws))return -1;
    for(size_t k=0;k<ws.size();++k)
        substantial|=widths[k]>=2&&4*(ws[k].y.h-ws[k].y.l)<3*widths[k];
    if(substantial||recap==1)return int(substantial);
    Data subset=d.shortlist(hint);
    for(size_t i=0;i<ws.size();++i){
        Wall& w=ws[i];
        if(!w.p->dotted||w.y.h-w.y.l<unit/16384)continue;
        auto rest=ws;rest.erase(rest.begin()+i);
        Range r;
        strip(subset,w,rest,recap>=3?2:1,r);
        if(r.empty())return -1;
        if(r.lo==w.y.l&&r.hi==w.y.h)continue;
        substantial|=4*(r.hi-r.lo)<3*(w.y.h-w.y.l);
        w=Wall(*w.p,r.iv());
        if(!w.possible)return -1;
    }
    return int(substantial);
}
inline bool final_test(Data& d,const vector<Wall>& ws,bool last){
    CostMeter clocked(CostMeter::reprice);
    ++challenged;
    // Restore the flags even if this box closes part way through.
    struct Restore{
        int& key;int saved;
        Restore(int& x,int value):key(x),saved(x){key=max(value,key);}
        ~Restore(){key=saved;}
    };
    Restore a(motion,2),b(move_level,2),c(trees,3),e(moved_parts,2);
    Restore f(feet,2),g(polygon,2),h(look,1),j(look_slots,5);
    auto test=[&](){
        for(auto& w:ws)w.add(d,2);
        if(d.exclude())return true;
        if(section_tests&&section_cuts_at(d,ws))return true;
        if((point_pass>=2||last)&&cone_points(d,ws))return true;
        move_rows(d,ws);
        if(d.exclude()){++move_saves;return true;}
        bool use_corners=(last||all_stage)&&all_depth;
        if(eager_corner&&use_corners&&corner_support(d,ws))return true;
        if(cross_depth&&(cross_stage||last)&&sector_cuts(d,ws))return true;
        if(line_depth&&(line_stage||last)&&edge_gaps(d,ws))return true;
        if(around&&arc_rows(d,ws))return true;
        if(foot_rows(d,ws)||polygon_rows(d,ws))return true;
        if(marked_fork()&&last&&ray_clip&&ray_terms){
            Vec trial{};
            if(d.exclude(&trial)||test_next_turn(d,ws,trial)){
                ++fo11_direct;return true;
            }
        }
        if(missing_wall(d,ws))return true;
        if(last&&rescue>=2){
            for(size_t i=0;i<ws.size();++i){
                for(size_t k=0;k<i;++k)pair_rows(d,ws[k],ws[i],3);
                if(d.rows.size()>size_t(43000*(n+1)))break;
            }
            if(d.exclude())return true;
        }
        if(!eager_corner&&use_corners&&corner_support(d,ws))return true;
        if(last&&support_degree&&bridge_support(d,ws))return true;
        if(last&&rescue>=3){
            Restore expanded(triples,5);
            if(triple_rows(d,ws))return true;
        }
        if(last&&extra_levels&&deeper_walk(d,ws))return true;
        if(last&&ray_terms&&ray_clip&&!fold&&(n==9||n==10)){
            Vec proposal{},box{};
            if(d.exclude(&proposal,nullptr,&box))return true;
            ray_prices(d,ws,{},proposal,box,false,true);
            if(d.exclude())return true;
            if(test_next_turn(d,ws,proposal))return true;
            if(follow_forced(d,ws,5))return true;
        }
        return false;
    };
    bool done=test();
    if(done)++rescued;
    return done;
}
