#pragma once
#include "memorize.hpp"
#include "contract.hpp"
#include "foot.hpp"
#include "cone_points.hpp"
#include "radians.hpp"
#include "transverse.hpp"
#include "rigid.hpp"
#include "polygon.hpp"
#include "extension.hpp"
#include "faces.hpp"
#include "triple.hpp"
#include "cliques.hpp"
inline int late=0,period=1;
inline int high_limit=4096,seconds_limit=0;
inline int budget=15000,maximum=12,leaves=1,first_target=0,choose_anchor=0;
inline int64_t nodes=0,complete=0,boxes=0,countopen=0;
inline bool stop_now(){return countopen>=leaves||nodes+boxes>=budget||(seconds_limit>0&&elapsed()>=seconds_limit);}
#include "unfold.hpp"
inline void open_report(const vector<Wall>& ws,const Data& d,int depth){
    // A final price request also retests any earlier skipped proposal.
    Vec xi;double score;
    if(d.exclude(&xi,&score))return;
    ++countopen;
    cout<<"OPEN #"<<countopen<<" depth "<<depth<<" price? "<<score<<" xi "<<xi
        <<" X "<<matvec(U,xi)<<" rows "<<d.size()<<endl;
    for(auto& w:ws)cout<<w.str()<<" s="<<w.s<<" F="<<w.s-dotI(w.v,xi)<<endl;
    if(show_motion){Data extra;move_rows(extra,ws,&xi);}
    cout<<"contacts";
    for(int i=0;i<int(ws.size());++i){
        auto& a=ws[i];
        for(int j=0;j<i;++j){
            auto& b=ws[j];
            cout<<" ("<<a.anchor+1<<","<<b.anchor+1<<")";
            if(a.z.l&&b.z.l)cout<<contact(a,b)/(a.z*b.z);
            else cout<<"*";
        }
    }
    cout<<endl;
}
#include "split.hpp"
inline int recap=0,rescue=0,retry=0,retry_every=6,eager_bits=0,eager_corner=0;
inline long long urgent_tests=0;
inline int sample_boxes=0;
inline long long move_saves=0;
inline long long retuned=0,rescued=0,challenged=0;
inline int active_contract(vector<Wall>& ws,Data& d);
inline bool final_test(Data& d,const vector<Wall>& ws,bool last=true);
inline bool canonical(const vector<Wall>& ws);
inline bool section_cuts_at(Data& d,const vector<Wall>& ws);
inline bool retry_open_edge(Data& d,const vector<Wall>& ws);
inline bool follow_forced(Data&,const vector<Wall>&,int);
inline bool compare_crossings(Data&,const vector<Wall>&,int);
inline bool directed_support(Data&,const vector<Wall>&,int);
inline bool repeat_turn(const Data&,const vector<Wall>&,int);
inline bool try_other_directions(const Data&,const vector<Wall>&,int);
inline bool earlier_turn(const Data&,const vector<Wall>&,int);
// Given closed boxes, move only to subsets that still cover every possible
// actual input. Surviving boxes record uncertainty, never a geometric example.
void refine(vector<Wall> ws,int depth,int local_depth=0,const Data& inherited={}){
    if(stop_now())return;
    ++boxes;
    if(sample_boxes&&boxes%sample_boxes==0&&(boxes<10*sample_boxes||!(boxes%(4*sample_boxes)))){
        cout<<"refining "<<boxes<<" depth "<<depth<<" seconds "<<elapsed();
        for(auto& w:ws)cout<<" "<<w.str();
        cout<<endl;
    }
    if(!contract(ws)||!all_links(ws)||!canonical(ws)||!lifted_assignment(ws)||cell_obstruction(ws))return;
    Data d=base;
    d.append(inherited);
    Mat radii{};
    if(complements)collecting=&radii;
    for(size_t i=0;i<ws.size();++i){
        assigned_rows(d,ws[i]);
        for(size_t j=0;j<i;++j)assigned_pair(d,ws[i],ws[j]);
    }
    collecting=nullptr;
    if(!separate_budgets(d)||d.exclude())return;
    if(!local_depth&&earlier_turn(d,ws,depth))return;
    if(compare_crossings(d,ws,depth))return;
    if(favorites&&VertexOrder::retry(d,ws))return;
    if(point_history&&cone_points(d,ws,true))return;
    if(guided>=2&&depth%guided==0){
        if(missing_wall(d,ws,true)||retry_open_edge(d,ws))return;
    }
    if(complements&&!complement(d,radii))return;
    if(rigid){rigid_rows(d,ws);if(d.exclude())return;}
    int choice=-1;
    double best=0;
    for(int i=0;i<int(ws.size());++i){
        auto& w=ws[i];
        if(w.p->dotted&&w.y.h-w.y.l>=2){
            double t=double(w.y.h-w.y.l)/w.p->zmax.h;
            if(t>best){choice=i;best=t;}
        }
    }
    int label_choice=-1;
    for(int i=0;i<int(ws.size());++i){
        auto& w=ws[i];
        EACH(j,w.p->contact){
            int m=w.p->m[j];
            if(m>cutoff&&m!=w.p->last[j]&&m<high_limit){
                double t=double(w.p->b[j].h-w.p->b[j].l)/unit;
                if(t>best){choice=i;label_choice=j;best=t;}
            }
        }
    }
    if(unfold_level&&(choice<0||depth>=maximum||depth%unfold_period==0)&&unfolded(d,ws,choice<0||depth>=maximum))return;
    if(depth>=maximum||choice<0||(depth>=late&&(depth-late)%period==0)){
        if(section_cuts_at(d,ws))return;
        if(point_pass>=3&&cone_points(d,ws))return;
        if(triple_rows(d,ws))return;
        if(cones&&face_rows(d,ws))return;
        if(transverse){transverse_rows(d,Star(ws));if(d.exclude())return;}
        if(around&&arc_rows(d,ws))return;
        if(polygon&&polygon_rows(d,ws))return;
        if(feet&&foot_rows(d,ws))return;
        if(motion){
            move_rows(d,ws);
            if(d.exclude())return;
        }
        if(feet&&motion&&foot_rows(d,ws))return;
        if(look&&missing_wall(d,ws))return;
    }
    if(!local_depth&&directed_support(d,ws,depth))return;
    if(!local_depth&&depth>=5&&depth%5==0&&repeat_turn(d,ws,depth))return;
    if(!local_depth&&try_other_directions(d,ws,depth))return;
    if((depth==0&&(complete<=3||complete%80==0))||
       (depth==9&&boxes<1200)||(depth>=16&&depth%5==1&&boxes%41==0)){
        if(follow_forced(d,ws,4))return;
    }
    Data carry;
    bool tiny=eager_bits&&choice>=0&&depth<maximum&&best<=ldexp(1.,-eager_bits);
    if(tiny){
        ++urgent_tests;
        if(final_test(d,ws,true))return;
    }else if(retry&&choice>=0&&depth<maximum&&(depth>=retry-1)
            &&(depth-retry+1)%retry_every==0&&final_test(d,ws,false))return;
    if(relay>1&&d.exclude(nullptr,nullptr,nullptr,&carry))return;
    if(recap&&choice>=0&&local_depth<recap){
        int action=active_contract(ws,d);
        if(action<0)return;
        if(action>0){
            ++retuned;
            refine(ws,depth,local_depth+1,carry);return;
        }
    }
    if(depth<maximum&&contact_split&&split_contacts(ws,[&](){refine(ws,depth+1,0,carry);}))return;
    if(depth>=maximum||choice<0){
        if(rescue&&final_test(d,ws))return;
        if(!stop_now())open_report(ws,d,depth);
        return;
    }
    Wall saved=ws[choice];
    if(label_choice>=0){
        int j=label_choice,lo=saved.p->m[j],hi=saved.p->last[j];
        int mid=hi?(hi+lo)/2:2*lo-1;
        for(int k:{0,1}){
            Profile p=*saved.p;
            if(!p.band(j,k==0?lo:mid+1,k==0?mid:hi))continue;
            if(saved.y.l>p.zmax.h)continue;
            ws[choice]=Wall(p,I::raw(saved.y.l,min(saved.y.h,p.zmax.h)));
            if(ws[choice].possible)refine(ws,depth+1,0,carry);
            if(stop_now())break;
        }
        return;
    }
    i64 a=saved.y.l,b=saved.y.h,c=(a+b)/2;
    // Branch across genuine gaps before bisecting the surviving domain.
    i64 left=c,right=c;
    for(auto& other:ws)if(&other!=&ws[choice]){
        vector<Range> parts;
        allowed_y(saved,other,&parts);
        for(size_t k=1;k<parts.size();++k)if(parts[k].lo-parts[k-1].hi>right-left){
            left=parts[k-1].hi;right=parts[k].lo;
        }
    }
    for(auto y:{I::raw(right,b),I::raw(a,left)}){
        ws[choice]=Wall(*saved.p,y);
        if(ws[choice].possible)refine(ws,depth+1,0,carry);
        if(stop_now())break;
    }
    ws[choice]=saved;
}
struct Search{
    const Supports& table;
    vector<Wall> ws;
    int tree[1<<N]{};
    int target;
    Search(const Supports& s,int t):table(s),target(t){}
    int released(const Set& pool,int remaining)const{
        if(!remaining)return -1;
        if(ws.empty()&&first_target&&(remaining&bit(first_target-1)))return first_target-1;
        int axis=-1,best=INT32_MAX;
        EACH(i,remaining){
            Set r=table.axes[i];r.intersect(pool);
            if(r.size()<best){best=r.size();axis=i;}
        }
        return axis;
    }
    void visit(const Set& pool,int remaining,const Data& prior){
        if(stop_now())return;
        ++nodes;
        ++tree[remaining];
        if(!remaining){++complete;refine(ws,0);return;}
        int i=released(pool,remaining);
        assert(i>=0);
        Set choices=table.axes[i];choices.intersect(pool);
        for(int k:choices.ids()){
            const Wall& w=cells[k].w;
            int r=remaining&~w.mask;
            Set candidates=pool;candidates.intersect(table.link[k]);
            if(!table.covers(candidates,r))continue;
            vector<Wall> trial=ws;
            trial.push_back(w);
            if(!contract(trial))continue;
            Data d=prior;
            trial.back().add(d);
            for(size_t j=0;j<ws.size();++j){
                if(ws[j].y.l!=trial[j].y.l||ws[j].y.h!=trial[j].y.h)trial[j].add(d);
                pair_rows(d,trial[j],trial.back());
            }
            if(!table.support(d,candidates,r)||d.exclude())continue;
            ws.swap(trial);
            visit(candidates,r,d);
            ws.swap(trial);
            if(stop_now())return;
        }
    }
    void run(){
        visit(table.active,target,base);
        cout<<"target "<<target<<" nodes "<<nodes<<" complete "<<complete<<" boxes "<<boxes
            <<" open "<<countopen<<" checks "<<checks<<" exact "<<accepted<<" recovered "<<recovered<<" seconds "<<elapsed()<<endl;
        cout<<(stop_now()?"STOPPED":countopen?"INCOMPLETE":"COVERED")<<endl;
    }
};
