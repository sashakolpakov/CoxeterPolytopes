#include "wall.hpp"
#include <iomanip>
#include <map>
#include <set>
#include <chrono>
using Time=chrono::steady_clock;
const auto start=Time::now();
double elapsed(){return double(chrono::duration_cast<chrono::milliseconds>(Time::now()-start).count())/1000.;}
int slices=4,detail=0,phase=0,passes=3;
int pure_side=1,low_rank_rows=1;
I side_bound(){
    if(n==7&&product()&&rank_main==5&&side==2)return fracI(energy_limit-5600,10000);
    if(n==8&&product())return fracI(energy_limit-(side==1?7000:6100),10000);
    if(n==7&&side==1)return fracI(energy_limit-6100,10000);
    if(n==7&&side>1)return fracI(262,1000);
    if(n>=9&&n<=10&&energy_limit>=9000)
        return fracI(energy_limit-(side==1?7730:7321),10000);
    return side==1?fracI(227,1000):fracI(2679,10000);
}
#include "stratum.hpp"
#include "budgets.hpp"
string requested_region;
struct Cell{
    Wall w;
    Data rows;
    Cell(Wall w,Data d):w(w),rows(std::move(d)){}
};
vector<Cell> cells;
Data base;
void tally(const vector<int>& live,string name){
    set<const Profile*> surv;
    array<int,N> sizes{},dotted{},multis{};
    for(int id:live){
        auto& w=cells[id].w;surv.insert(w.p);
        EACH(j,w.mask){
            ++sizes[j];dotted[j]+=w.p->dotted;multis[j]+=countbits(w.mask)>1;
        }
    }
    cout<<name<<" profiles "<<surv.size()<<" cells "<<live.size()<<" sizes";
    AXIS(i)cout<<" "<<sizes[i]<<"/"<<dotted[i]<<"/"<<multis[i];
    cout<<" checks "<<checks<<" exact "<<accepted<<" seconds "<<elapsed()<<endl;
    if(detail){
        AXIS(j){
            int cnt=0;
            for(int id:live){
                auto& w=cells[id].w;
                if(w.anchor!=j)continue;
                if(++cnt>detail)break;
                cout<<id<<" "<<w.str()<<" s="<<w.s<<" J="<<w.minJ<<endl;
            }
        }
    }
}
vector<int> initial(const vector<Profile>& P){
    vector<int> live;
    base.basics(use_cap);
    start_budgets(base);
    initial_lifts(base);
    if(flag_tail)AXIS(i){
        if(C[i][i].l>unit)base.add(U[i],j_lower(root(pos(1-I(1)/C[i][i].lo()))));
        for(int j=0;j<i;++j)if(distinct_price[i][j].l>0)
            base.add(U[i]+U[j],distinct_price[i][j]);
    }
    AXIS(i)EACH(j,graph[i])if(i<j&&old_labels[i][j]>=4){
        Vec u{},v{};u[i]=-1;v[j]=-1;
        two_heights(base,0,u,1,0,v,1,-G[i][j]);
    }
    if(n==7&&energy_limit<=7500&&low_rank_rows){
        // Spend the compulsory energy on the orthogonal complement.
        auto restrict_cost=[](int mask,int thousandths){
            I top=fracI(energy_limit-10*thousandths,10000);
            if(top.h<=0){base.impossible=true;return;}
            EACH(i,mask)base.add(-U[i],-root(top));
        };
        int rest=all^native;
        if(side==1&&rank_main==6)restrict_cost(rest,610);
        if(side>2&&side<=10&&rank_main==5){
            restrict_cost(native,90);restrict_cost(rest,448);
        }
        if(side>11&&side<100&&rank_main==4){
            restrict_cost(native,298);restrict_cost(rest,309);
        }
        if(side>=103&&side<=110&&rank_main==4){
            restrict_cost(native,317);restrict_cost(rest,309);
            restrict_cost(48,448);
        }
        if(side==111&&rank_main==4){
            restrict_cost(native,401);restrict_cost(rest,576);
        }
        if(side>=131&&side<=135&&rank_main==3){
            restrict_cost(7|56,440);restrict_cost(64,596);
        }
        if(side>=303&&rank_main==3){
            restrict_cost(7,357);restrict_cost(24,565);restrict_cost(96,388);
        }
    }
    if(n==7&&product()&&energy_limit>7500&&low_rank_rows){
        // The other ranks either contain a component of rank >= 3
        // or contain at least two components, whenever they total >= 3.
        I top=root(pos(fracI(energy_limit-2670,10000)));
        for(int part:res[all].parts)if(countbits(part)<=4)
            EACH(i,part)base.add(-U[i],-top);
    }
    int common_mask=0;
    bool pure_low=false;
    if(n==8&&product()&&energy_limit<=7900&&low_rank_rows){
        auto restrict_cost=[](int mask,int thousandths){
            I top=fracI(energy_limit-10*thousandths,10000);
            if(top.h<=0){base.impossible=true;return;}
            EACH(i,mask)base.add(-U[i],-root(top));
        };
        int r=order(types[1].first,types[1].second);
        int a=native,b=(bit(r)-1)<<rank_main,c=all^a^b;
        if(rank_main==7&&r==1)restrict_cost(b,700);
        else if(rank_main==6&&r==2){
            restrict_cost(a,90);restrict_cost(b,610);
        }else if(rank_main==4&&r==4){
            restrict_cost(a|b,309);
        }else if(rank_main==4&&r==3){
            restrict_cost(a,440);restrict_cost(b,448);restrict_cost(c,607);
        }else if(rank_main==4&&r==2&&types.size()==3){
            restrict_cost(a,357);restrict_cost(b,576);restrict_cost(c,399);
            common_mask=b;pure_low=true;
        }else if(rank_main==4&&r==2&&types.size()==4){
            restrict_cost(a,451);restrict_cost(b,576);restrict_cost(c,626);
            common_mask=b;
        }else if(rank_main==3&&r==3){
            restrict_cost(a|b,388);restrict_cost(c,596);
            common_mask=c;pure_low=true;
        }else throw invalid_argument("outside dimension-eight reduction");
    }
    if(pure_side&&side){
        EACH(j,all^native)base.add(-U[j],-root(side_bound()));
    }
    if(fold&&side){
        I bound=side==1?fracI(227,1000):fracI(2679,10000);
        if(fold==1&&rank_main==3&&old_labels[3][4]==7)bound=fracI(1,5);
        EACH(j,all^native)base.add(-U[j],-root(bound));
    }
    for(auto& p:P){
        if(p.mask&~component(p.anchor,all))continue;
        if(common_mask&p.mask){
            if(p.mask!=common_mask||(pure_low&&(p.contact&~common_mask)))continue;
        }
        if(n==7&&energy_limit<=7100&&low_rank_rows&&side>=103&&side<=109&&rank_main==4&&(p.mask&48)&&p.mask!=48)continue;
        if(n==7&&energy_limit<=7500&&low_rank_rows&&side>=303&&rank_main==3&&(p.mask&24))
            if(p.mask!=24||(p.contact&~24))continue;
        if((pure_side||fold)&&side&&(p.mask&~native)){
            if((p.contact&native)||p.mask!=(all^native))continue;
            if(side==1&&!p.dotted)continue;
        }
        int count=p.dotted?slices:1;
        for(int k=0;k<count;++k){
            I z=p.dotted?I::raw(i128(p.zmax.h)*k/count,i128(p.zmax.h)*(k+1)/count):I(1);
            if(!restrict_region(p,z))continue;
            Wall w(p,z);if(!w.possible)continue;
            Data rows=base;w.add(rows);
            if(rows.exclude())continue;
            live.push_back(int(cells.size()));
            cells.emplace_back(w,std::move(rows));
        }
    }
    return live;
}
#include "supports.hpp"
#include "explore.hpp"
#include "condition.hpp"
#include "facet.hpp"
#include "example.hpp"
int goal=-1;
string recorded_sample;
void replay_open(const vector<Profile>& profiles){
    istringstream stream(recorded_sample);
    string key;
    List ws;
    int covered=0;
    while(getline(stream,key,'|')){
        size_t at=key.find('@');
        auto p=find_if(profiles.begin(),profiles.end(),[&](const Profile& x){
            return x.str()==key.substr(0,at);
        });
        if(p==profiles.end()||(p->mask&covered))throw domain_error("check sample labels");
        I y=1;
        if(at!=string::npos){
            string range=key.substr(at+1);
            size_t split=range.find(':');
            double lo=stod(range),hi=split==string::npos?lo:stod(range.substr(split+1));
            y=I::raw(max<i64>(0,i64((lo-0.000002)*unit)),
                     min(p->zmax.h,i64((hi+0.000002)*unit)));
        }
        covered|=p->mask;
        ws.emplace_back(*p,y);
    }
    if(covered!=all)throw domain_error("sample does not cover all axes");
    refine(ws,0);
    cout<<"DIAGNOSTIC ONLY boxes "<<boxes<<" open "<<countopen<<" cutoff "<<stop_now()<<endl;
}
void arguments(int argc,char** argv){
    if(argc<2)throw invalid_argument("give family");
    for(int i=2;i<argc;++i){
        string s=argv[i];size_t j=s.find('=');
        if(j==string::npos)throw invalid_argument(s);
        if(s.substr(0,j)=="region"){assert(requested_region.empty());requested_region=s.substr(j+1);continue;}
        if(s.substr(0,j)=="sample"){recorded_sample=s.substr(j+1);continue;}
        int value=stoi(s.substr(j+1));s=s.substr(0,j);
        if(s=="side")side=value;
        else if(s=="minor")low_rank_rows=value;
        else if(s=="pure")pure_side=value;
        else if(s=="labels")cutoff=value;
        else if(s=="high")high_limit=value;
        else if(s=="slices")slices=value;
        else if(s=="single")single_depth=value;
        else if(s=="pair")pair_depth=value;
        else if(s=="distinct")force_pair=value!=0;
        else if(s=="simple")simple_faces=value;
        else if(s=="trees")trees=value;
        else if(s=="boost")boost=value;
        else if(s=="chord")chord=value;
        else if(s=="paths")paths=value;
        else if(s=="path_stage")path_stage=value;
        else if(s=="around")around=value;
        else if(s=="timing")timing=value;
        else if(s=="angle_steps")angle_steps=value;
        else if(s=="chart")chart=value;
        else if(s=="look")look=value;
        else if(s=="guided")guided=value;
        else if(s=="hot_stage")hot_stage=value;
        else if(s=="look_at")look_at=value;
        else if(s=="look_slots"){assert(value>0&&value<=1000);look_slots=value;}
        else if(s=="look_cap")look_cap=value;
        else if(s=="look_trace")look_trace=value;
        else if(s=="late")late=value;
        else if(s=="rescue")rescue=value;
        else if(s=="recap")recap=value;
        else if(s=="polish")polish=value;
        else if(s=="propagate")propagate=value;
        else if(s=="period"){assert(value>0);period=value;}
        else if(s=="fold")fold=value;
        else if(s=="vertical"){assert(value>=1&&value<=3);vertical=value;}
        else if(s=="hidden")lift_depth=value;
        else if(s=="unfold"){assert(value>=1&&value<=4);unfold_level=value;}
        else if(s=="u_period"){assert(value>=1&&value<=120);unfold_period=value;}
        else if(s=="u_pack"){assert(value>=1&&value<=2);unfold_pack=value;}
        else if(s=="u_join"){assert(value>=1&&value<=200000);unfold_join=value;}
        else if(s=="u_move"){assert(value>=1&&value<=4);unfold_move=value;}
        else if(s=="u_limit"){assert(value>=1&&value<=500);unfold_limit=value;}
        else if(s=="local5")local_floor[5]=value;
        else if(s=="local6")local_floor[6]=value;
        else if(s=="local7")local_floor[7]=value;
        else if(s=="companion5")companion[5]=value;
        else if(s=="companion6")companion[6]=value;
        else if(s=="b5")floor5=value;
        else if(s=="b6")floor6=value;
        else if(s=="b7")floor7=value;
        else if(s=="b8")floor8=value;
        else if(s=="energy")energy_limit=value;
        else if(s=="prior")prior=value;
        else if(s=="near"){assert(value==0||value==1);near_diameter=value;}
        else if(s=="secants")secants=value;
        else if(s=="moving_faces"){assert(value>=1&&value<=3);moving_faces=value;}
        else if(s=="mf_period"){assert(value>=1&&value<=500);mf_period=value;}
        else if(s=="moved_strips"){assert(value>=1&&value<=2);moved_strips=value;}
        else if(s=="strip_price"){assert(value>=1&&value<=2);strip_price=value;}
        else if(s=="small_faces"){assert(value==1);small_faces=value;}
        else if(s=="exit_ranges"){assert(value>=1&&value<=2);exit_ranges=value;}
        else if(s=="return_caps"){assert(value>=1&&value<=5);return_caps=value;}
        else if(s=="tie_level"){assert(value==1||value==2);tie_level=value;}
        else if(s=="tie_space"){assert(value>=1&&value<=1000);tie_space=value;}
        else if(s=="fork_steps"){assert(value==1||value==2);fork_steps=value;}
        else if(s=="hidden_returns"){assert(value>=1&&value<=3);hidden_returns=value;}
        else if(s=="hidden_lengths"){assert(value>=1&&value<=3);hidden_lengths=value;}
        else if(s=="hidden_limit"){assert(value>=1&&value<=1200);hidden_limit=value;}
        else if(s=="hidden_period"){assert(value>=1&&value<=2000);hidden_period=value;}
        else if(s=="second_lifts"){assert(value>=1&&value<=6);second_lifts=value;}
        else if(s=="multiply"){assert(value>=1&&value<=4);multiply=value;}
        else if(s=="mp_stage"){assert(value>=0&&value<=12);multiply_stage=value;}
        else if(s=="mp_period"){assert(value>=1&&value<=1000);multiply_period=value;}
        else if(s=="triangle_ends"){assert(value>=0&&value<=6);triangle_ends=value;}
        else if(s=="arms"){assert(value>=0&&value<=3);arm_prices=value;}
        else if(s=="cell_dimension"){assert(value==0||(value>=2&&value<=4));cell_dimension=value;}
        else if(s=="finite_links"){assert(value==0||value==1);finite_links=value;}
        else if(s=="filled_edges"){assert(value>=0&&value<=3);filled_edges=value;}
        else if(s=="changed_axes"){assert(2<=value&&value<=4);changed_axes=value;}
        else if(s=="projected_steps"){assert(1<=value&&value<=2);projected_steps=value;}
        else if(s=="moved_energy"){assert(1<=value&&value<=2);moved_energy=value;}
        else if(s=="me_period"){assert(1<=value&&value<=100);me_period=value;}
        else if(s=="scale_rows"){assert(value==1);scale_rows=value;}
        else if(s=="ratios"){assert(1<=value&&value<=2);normalized_vertex=value;}
        else if(s=="fibre_rows"){assert(1<=value&&value<=48);fibre_rows=value;}
        else if(s=="fibre_period"){assert(1<=value&&value<=500);fibre_period=value;}
        else if(s=="ray_clip"){assert(value==1);ray_clip=value;}
        else if(s=="ray_terms"){assert(value>=2&&value<=4);ray_terms=value;}
        else if(s=="ray_shift"){assert(value>=2&&value<=4);ray_shift=value;}
        else if(s=="ray_period"){assert(value>=1&&value<=1000);ray_period=value;}
        else if(s=="face_frames"){assert(value>=1&&value<=4);face_frames=value;}
        else if(s=="ff_period"){assert(value>=1&&value<=1000);ff_period=value;}
        else if(s=="frames"){assert(value>=0&&value<=4);frames=value;}
        else if(s=="height")height_per_mille=value;
        else if(s=="cap")use_cap=value!=0;
        else if(s=="face")use_face=value!=0;
        else if(s=="detail")detail=value;
        else if(s=="phase")phase=value;
        else if(s=="passes")passes=value;
        else if(s=="root")choose_anchor=value;
        else if(s=="report")report=value;
        else if(s=="probe")probe=value;
        else if(s=="cuts")cuts=value;
        else if(s=="strips")strips=value;
        else if(s=="interim")interim=value;
        else if(s=="strong")strong=value;
        else if(s=="thin"){assert(value>=0&&value<=5000);thin=value;}
        else if(s=="feet")feet=value;
        else if(s=="trans")transverse=value;
        else if(s=="rigid")rigid=value;
        else if(s=="adjacent")adjacent=value;
        else if(s=="polygon")polygon=value;
        else if(s=="cross_strip"){assert(value>=1&&value<=4);cross_strip=value;}
        else if(s=="angular")angular=value;
        else if(s=="complements")complements=value;
        else if(s=="links")linkage=value;
        else if(s=="split")contact_split=value;
        else if(s=="half")half=value;
        else if(s=="cap_rounds")cap_rounds=value;
        else if(s=="radial")radial=value;
        else if(s=="memo")memo=value;
        else if(s=="relay")relay=value;
        else if(s=="joint")joint=value;
        else if(s=="pieces"){assert(value>=1&&value<=4);pieces=value;}
        else if(s=="curves"){assert(value>=1&&value<=3);curves=value;}
        else if(s=="rotation")rotation=value;
        else if(s=="warm")warm=value;
        else if(s=="common")support_degree=value;
        else if(s=="common_limit"){assert(value>0&&value<=256);support_limit=value;}
        else if(s=="common_count")support_count=value;
        else if(s=="common_trace")support_trace=value;
        else if(s=="early_corner")eager_corner=value;
        else if(s=="slack")relaxed_shift=value;
        else if(s=="tiny"){assert(value>=0&&value<=35);eager_bits=value;}
        else if(s=="window"){assert(value>=0&&value<=25);window_steps=value;}
        else if(s=="window_low"){assert(value>=0&&value<=25);window_lower=value;}
        else if(s=="favorites"){assert(value>=0&&value<=16);favorites=value;}
        else if(s=="favorite_trace")favorite_trace=value;
        else if(s=="early_vertices")early_vertices=value;
        else if(s=="points")point_pass=value;
        else if(s=="points_work")point_work=value;
        else if(s=="points_stage")point_stage=value;
        else if(s=="points_cap"){assert(value>=0&&value<=512);point_cap=value;}
        else if(s=="points_trace")point_trace=value;
        else if(s=="points_keep"){assert(value>=0&&value<=512);point_history=value;}
        else if(s=="corners_all")all_depth=value;
        else if(s=="corners_limit")all_limit=value;
        else if(s=="corners_stage")all_stage=value;
        else if(s=="corners_rows")all_rows=value;
        else if(s=="corners_mode")all_mode=value;
        else if(s=="corners_trace")all_trace=value;
        else if(s=="corners_price")all_price=value;
        else if(s=="blocks")component_caps=value;
        else if(s=="join")domain_join=value;
        else if(s=="extend")extension_price=value;
        else if(s=="look_early")look_early=value;
        else if(s=="exchange")edge_exchange=value;
        else if(s=="normals")normal_caps=value;
        else if(s=="mutual")mutual=value;
        else if(s=="share")share=value;
        else if(s=="strip_limit")strip_limit=value;
        else if(s=="edges")line_depth=value;
        else if(s=="edges_stage")line_stage=value;
        else if(s=="edges_limit")line_limit=value;
        else if(s=="edges_slots")line_slots=value;
        else if(s=="edges_trace")line_trace=value;
        else if(s=="outside")opposite_tests=value;
        else if(s=="opposite_side"){assert(value>=0&&value<=4);opposite_side=value;}
        else if(s=="jumps")jump_steps=value;
        else if(s=="steps"){assert(value>=0&&value<=20000);step_limit=value;}
        else if(s=="step_rounds"){assert(value>=0&&value<=20);step_rounds=value;}
        else if(s=="step_margin"){assert(value>=0&&value<=1000);step_margin=value;}
        else if(s=="step_width"){assert(value>=0&&value<=1000);step_width=value;}
        else if(s=="pivots")schur_gaps=value;
        else if(s=="recent")try_recent=value;
        else if(s=="simultaneous")simultaneous_limit=value;
        else if(s=="simultaneous_price")simultaneous_price=value;
        else if(s=="simultaneous_size")simultaneous_size=value;
        else if(s=="simultaneous_start")simultaneous_start=value;
        else if(s=="tubes")tubes=value;
        else if(s=="section")section_tests=value;
        else if(s=="section_start")section_start=value;
        else if(s=="section_limit")section_limit=value;
        else if(s=="follow")extra_levels=value;
        else if(s=="follow_limit")extra_limit=value;
        else if(s=="follow_count")extra_count=value;
        else if(s=="follow_axes")extra_axes=value;
        else if(s=="gap_depth")cross_depth=value;
        else if(s=="gap_stage")cross_stage=value;
        else if(s=="gap_limit")cross_limit=value;
        else if(s=="gap_price")cross_price=value;
        else if(s=="require_same")enforce_sharing=value;
        else if(s=="sparse_shift")sparse_shift=value;
        else if(s=="tilts")tilts=value;
        else if(s=="tilt_size")tilt_size=value;
        else if(s=="tilt_start")tilt_start=value;
        else if(s=="partners")partners=value;
        else if(s=="vectors")vector_steps=value;
        else if(s=="planes")planes=value;
        else if(s=="fan"){assert(0<=value&&value<=32);fan_steps=value;}
        else if(s=="grid"){assert(value>=2&&value<=16);contact_grid=value;}
        else if(s=="retry")retry=value;
        else if(s=="every"){assert(value>0);retry_every=value;}
        else if(s=="fast")fast=value;
        else if(s=="reach")reach=value;
        else if(s=="cones")cones=value;
        else if(s=="triples")triples=value;
        else if(s=="hull")hull=value;
        else if(s=="spend")spend=value;
        else if(s=="focused")focused=value;
        else if(s=="force_first")force_first=value;
        else if(s=="marks")marks=sample_boxes=value;
        else if(s=="axial"){assert(value>=0&&value<=4096);axial=value;}
        else if(s=="corners")corners=value;
        else if(s=="visible")visible=value;
        else if(s=="symmetry")symmetry=value;
        else if(s=="pg_early")polygon_early=value;
        else if(s=="pg_limit")polygon_limit=value;
        else if(s=="pg_trace")polygon_trace=value;
        else if(s=="footinfo")foot_details=value;
        else if(s=="move")motion=value;
        else if(s=="bundles"){assert(value==0||(value>=2&&value<=5));bundles=value;}
        else if(s=="bundle_rays"){assert(value==0||(value>=2&&value<=5));bundle_rays=value;}
        else if(s=="parts")moved_parts=value;
        else if(s=="early")early=value;
        else if(s=="tight")tight=value;
        else if(s=="deep")deep_filter=value;
        else if(s=="bands")bands=value;
        else if(s=="ladder")ladder=value;
        else if(s=="hi_first")high_first=value;
        else if(s=="level")move_level=value;
        else if(s=="shiftinfo")show_motion=value;
        else if(s=="cycles")rounds=value;
        else if(s=="rounds")contraction_rounds=value;
        else if(s=="goal")goal=value;
        else if(s=="facet")facet_floor=value;
        else if(s=="facet_power")facet_power=value;
        else if(s=="facet_level")facet_level=value;
        else if(s=="facet_two")facet_two=value;
        else if(s=="facet_full")facet_full=value;
        else if(s=="budget")budget=value;
        else if(s=="seconds")seconds_limit=value;
        else if(s=="depth")maximum=value;
        else if(s=="open")leaves=value;
        else if(s=="first")first_target=value;
        else throw invalid_argument(s);
    }
    assert(cutoff>=6&&cutoff<=200&&slices>0&&slices<=65536);
}
int main(int argc,char** argv){
    arguments(argc,argv);
    string name=argv[1];
    int marked=-1;
    if(facet_floor){
        auto t=name.find('.');
        assert(t!=string::npos&&phase==5);
        marked=stoi(name.substr(t+1))-1;
        name.resize(t);
    }
    if(auto colon=name.find(':');colon!=string::npos){
        side=stoi(name.substr(colon+1));
        name.resize(colon);
    }
    if(name=="X8")for(int i=0;i<8;++i)for(int j=0;j<i;++j){
        if(!(cin>>supplied_labels[i][j])||supplied_labels[i][j]<2)throw invalid_argument("missing old fixture");
    }
    init_old(name,side);
    if(arm_prices||triangle_ends)assert(vertical&&cutoff>=7);
    if(second_lifts)assert(fold&&step_limit&&filled_edges>=3);
    if(fibre_rows)assert(fold>=1&&fold<=4&&lift_depth>=3&&trees&&family!='X');
    if(hidden_returns)assert(hidden_lengths&&return_caps>=4&&family!='X');
    if(hidden_lengths)assert(fold>=1&&fold<=4&&lift_depth>=3&&step_limit);
    if(return_caps)assert((n>=9||fold)&&height_per_mille==550);
    if(exit_ranges)assert(return_caps&&opposite_side>=3);
    if(small_faces){
        assert(fold>=1&&fold<=4&&n>=5&&n<=7&&family!='X');
        assert((fold==1&&(n==5||n==6))||(2<=fold&&fold+n==9));
        cout<<"FACE ALLOWANCE "<<attached_floor()<<" "<<ridge_floor()<<" /10000"<<endl;
    }
    if(vertical){
        assert(family=='E'&&n==7&&fold==7&&side==0&&height_per_mille==550);
        cout<<"VERTICAL UNITS H9 E7 "<<vertical<<endl;
    }
    if(near_diameter){
        assert(family!='X'&&!facet_floor&&(fold||n==9||n==10));
        assert(ambient()==9||ambient()==10);
    }
    if(fold){
        assert(n<=7&&!facet_floor&&!symmetry&&!half);
        initialize_lifts();
    }
    assert(energy_limit>0&&energy_limit<=10000);
    assert((!unfold_move&&!unfold_join&&!unfold_pack)||unfold_level);
    if(unfold_level)assert(((fold>=1&&fold<=4&&lift_depth>=1)||fold==7)&&n>=5&&n<=7);
    if(facet_floor){
        assert(marked>=0&&marked<n&&recorded_sample.empty());
        if(!requested_region.empty()){
            assert(n==9&&facet_power==2&&!facet_full&&!graph[marked]);
            read_region(requested_region);
            for(auto cut:region)assert(cut.i!=marked&&cut.tag!='T');
        }
        pure_side=0;use_cap=false;use_face=false;simple_faces=false;
        corners=radial=chord=boost=0;
        init_cosines();init_pair_prices();setup_prices();
        OnFacet(marked,facet_floor).run(argv[1]);
        return 0;
    }
    if(flag_tail){
        assert(positive_forest(graph));
        // No height, simple-pair, or lower-dimensional radius premise.
        pure_side=0;use_cap=false;use_face=false;simple_faces=false;
    }
    if(n<9){
        use_cap=false;use_face=false;simple_faces=false;
        if(n!=7||!side||energy_limit>7500||side>11||(side>1&&energy_limit>7100))pure_side=0;
        if(n==7&&side>1&&side<=11&&!product())assert(rank_main==5);
        if(n==7&&product())assert(energy_limit>7500);
        if(n==8&&product()&&rank_main>=6&&energy_limit<=7900&&low_rank_rows)pure_side=1;
        // Short-wall lemma. Only a single factor of rank one or two
        // besides the main component. The two-singleton case is separate.
        if(types.size()==2&&side<=2&&low_rank_rows&&
           ((n==7&&energy_limit<=8000)||(n==8&&energy_limit<=8500)))pure_side=1;
    }
    cout<<"dimension "<<n<<" energy < "<<energy_limit<<"/10000 pure side "<<pure_side<<" cap "<<use_cap<<" face "<<use_face<<" simple "<<simple_faces<<endl;
    if(marked_fork())cout<<"ORIGINAL H9 WALL HEIGHT 420/1000 ON D4 SECTION"<<endl;
    if(near_diameter)cout<<"NEAR DIAMETER "<<ambient()<<" energy > "<<ambient_floor()<<"/10000"<<endl;
    if(n<=8&&family!='X'){
        cout<<"incident";
        AXIS(i)for(int j=0;j<i;++j)if(old_labels[i][j])
            cout<<" "<<j+1<<"-"<<i+1<<"-"<<old_labels[i][j];
        cout<<endl;
    }
    if(!requested_region.empty()){read_region(requested_region);cout<<"geometric subdomain "<<selection<<endl;}
    if(family=='X'&&corners==2)corners=4;
    init_cosines();
    assert(prior>=0&&prior<energy_limit);
    if(prior){
        assert((fold&&n<=7)||((n==9||n==10)&&prior<=ambient_floor()));
        cout<<"INHERITED ENERGY "<<prior<<"/10000"<<endl;
    }
    init_pair_prices();
    setup_angles();
    if(floor5!=448)cout<<"TRIAL FIVE COST "<<floor5<<"/1000"<<endl;
    if(floor6>448||floor7>607||floor8>6975)cout<<"TRIAL FACE COSTS "<<floor6<<"/1000 "<<floor7<<"/1000 "<<floor8<<"/10000"<<endl;
    if(height_per_mille<550)cout<<"TRIAL HEIGHT ONLY "<<height_per_mille<<"/1000"<<endl;
    setup_prices();
    auto P=profiles();
    cout<<setprecision(8)<<argv[1]<<" side "<<side<<" axis profiles "<<P.size()<<" labels "<<cutoff<<"+ slices "<<slices<<endl;
    auto live=initial(P);
    if(name=="X8"){check_example(live);return 0;}
    tally(live,"individual");
    if(!recorded_sample.empty()){replay_open(P);return 0;}
    if(phase==4){
        assert(goal>=0&&goal<=all&&first_target>=0&&first_target<=n&&budget>0&&leaves>0);
        conditioned(live,goal);
        return 0;
    }
    if(phase){
        Supports supports(live);
        supports.filter();
        tally(supports.active.ids(),"coupled");
        if(goal>=0){
            assert(goal<=all&&first_target>=0&&first_target<=n&&budget>0&&leaves>0);
            Search search(supports,goal?goal:all);
            search.run();
            return 0;
        }
    }
    cout<<"DIAGNOSTIC"<<endl;
}
