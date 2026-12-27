#pragma once
// Work with a disjunction on each axis, conditional on already fixed walls.
using List=vector<Wall>;
#include "symmetry.hpp"
#include "arc.hpp"
#include "memorize.hpp"
#include "heights.hpp"
#include "mutual.hpp"
#include "edge_gaps.hpp"
#include "cross_sector.hpp"
#include "tilted.hpp"
#include "section_corner.hpp"
#include "face_frames.hpp"
inline int report=0, rounds=1,limit_axis=-1,probe=0,guard=0;
inline int64_t tested=0;
inline bool project_next_edges(Data&,const vector<Wall>&,int);
inline bool compare_returns(Data&,const vector<Wall>&);
inline bool corner_exits(Data&,const vector<Wall>&,bool);
inline bool pending_supports(Data&,const vector<Wall>&,vector<Wall>&,int,bool);
inline bool check_first_opposite(Data&,const Wall&,const List&,bool);
inline int look_early=0,polygon_early=0,ladder=0, high_first=0, tight=0, deep_filter=0, bands=0, early=0,cuts=0, strips=0, interim=0, grouping=0, strong=0;
inline long long axis_cuts=0, strips_total=0;
#include "fork_edge.hpp"
inline long long e8_singleton_narrowed=0,e8_singleton_empty=0,e8_second_end=0;
inline bool contract_e8_singleton(List& chosen,List& pool,int rem){
    if(!tubes||n!=9||family!='E'||rank_main!=8||side!=1||cutoff<8)return true;
    const List& first=(rem&bit(0))?pool:chosen;
    optional<Wall> first_wall;
    for(const auto& w:first)if(w.mask&bit(0)){
        if(w.p->dotted||w.p->contact!=bit(0)||w.p->m[0]!=8)return true;
        if(!first_wall)first_wall=w;
    }
    if(!first_wall)return true;
    I cost=4*square(cosines[8]),required=perpendicular_edge_parameter(cost,fracI(1,2));
    bool assigned=!(rem&bit(8)),survivor=false,all_high=true;
    List& candidates=assigned?chosen:pool;
    for(auto it=candidates.begin();it!=candidates.end();){
        if(!(it->mask&bit(8))){++it;continue;}
        if(it->p->dotted&&it->p->contact==bit(8)&&it->y.l>=15155*(unit/16384)){
            I band=it->y;
            if(!cross_interval(band,required)){
                ++e8_singleton_empty;
                if(assigned)return false;
                it=candidates.erase(it);continue;
            }
            if(band.l!=it->y.l||band.h!=it->y.h){
                *it=Wall(*it->p,band);
                ++e8_singleton_narrowed;
                if(!it->possible){
                    if(assigned)return false;
                    it=candidates.erase(it);continue;
                }
            }
        }else all_high=false;
        survivor=true;++it;
    }
    if(!survivor)return assigned;
    if(!all_high)return true;
    // A wall at the far end of E6 + {n1,W1} is disjoint from both
    // n2 and n9, so it cannot close any original edge through p.
    const int e6=(bit(8)-1)^3;
    auto second_end=[&](const Wall& w){
        if(w.p->contact&bit(0))return false;
        if(contact(*first_wall,w).h>=(first_wall->z*w.z/2).l)return false;
        I projection=dotI(w.beta,matvec(res[e6].C,w.beta,e6),e6);
        if(projection.h>=square(w.z).l)return false;
        ++e8_second_end;return true;
    };
    if(any_of(chosen.begin(),chosen.end(),second_end))return false;
    erase_if(pool,second_end);
    return true;
}
// Price the original E8 face as soon as the complementary wall is
// known, even when no search for further vertices has been requested.
inline void initial_e8_rows(Data& d,const List& ws){
    if(!tubes||n<8||n>9)return;
    static const int component=e8_component(G,C); // one original diagram per process
    if(!component)return;
    int rest=all^component;
    List selected;
    Vec lower{};
    if(rest){
        auto closing=find_if(ws.begin(),ws.end(),[&](const Wall& w){return w.mask==rest;});
        if(closing==ws.end())return;
        selected.push_back(*closing);
        int i=first(rest);
        if(closing->A[i].l>closing->s.h&&closing->s.l>0)
            lower[i]=(closing->s/closing->A[i]).lo();
    }
    Star star(selected);
    Index ids{};AXIS(i)ids[i]=i;
    Shift original(star,ids);
    if(original.valid&&original.e8_mask==component)tube_rows(original,d,lower,nullptr);
}
inline Data known(const List& ws){
    Data d=base;
    grid_rows(d,ws);
    if(d.impossible)return d;
    initial_e8_rows(d,ws);
    fork_edge_rows(d,ws);
    if(d.impossible)return d;
    Mat radii{};
    if(complements)collecting=&radii;
    for(size_t i=0;i<ws.size();++i){
        assigned_rows(d,ws[i]);
        for(size_t j=0;j<i;++j)assigned_pair(d,ws[i],ws[j]);
    }
    collecting=nullptr;
    if(complements&&!complement(d,radii)){d.impossible=true;return d;}
    if(rigid>=2)rigid_rows(d,ws);
    if(section_tests&&section_cuts_at(d,ws)){d.impossible=true;return d;}
    if(early&&int(ws.size())>=early){
        if(triple_rows(d,ws)){d.impossible=true;return d;}
        if(cones&&face_rows(d,ws)){d.impossible=true;return d;}
        if(point_stage&&int(ws.size())>=point_stage&&cone_points(d,ws))d.impossible=true;
        if(motion)move_rows(d,ws);
        if(around>=2&&arc_rows(d,ws))d.impossible=true;
    }
    return d;
}
inline bool envelope(Data& d,const List& pool,int mask){
    if(!mask)return true;
    array<array<i64,N>,N> lower{},ties{};
    array<i64,N> tmax{};
    EACH(i,mask){
        lower[i].fill(unit+1);
        AXIS(j)ties[i][j]=distinct_price[i][j].l;
    }
    int seen=0;
    for(const Wall& w:pool){
        seen|=w.mask;
        EACH(i,w.mask&mask){
            AXIS(j)lower[i][j]=min(lower[i][j],w.minJ[j].l);
            EACH(j,w.mask&mask)ties[i][j]=min(ties[i][j],w.minJ[i].l+w.minJ[j].l);
            tmax[i]=max(tmax[i],w.A[i].l>w.s.h?(w.s.hi()/w.A[i].lo()).h:unit);
        }
    }
    if(mask&~seen)return false;
    AXIS(j){
        i64 h=0;EACH(i,mask)h=max(h,lower[i][j]);
        d.add(U[j],I::exact(h));
    }
    EACH(i,mask){
        if(tmax[i]<unit)d.add(-U[i],-I::exact(tmax[i]));
        if(force_pair)EACH(j,mask)if(i<j&&ties[i][j]>0)
            d.add(U[i]+U[j],I::exact(ties[i][j]));
    }
    return true;
}
inline bool narrow(Wall& w,const List& ws){
    Range band(w.y.l,w.y.h);
    for(const Wall& a:ws){
        band.meet(allowed_y(w,a));
        if(band.empty())return false;
    }
    if(w.y.l!=band.lo||w.y.h!=band.hi)w=Wall(*w.p,band.iv());
    return w.possible;
}

// All alternatives on each unassigned direction refer to the same X.
// Thus the union of their enclosing boxes, followed by intersection
// over the directions, is necessary even before the next branch.
inline int hull=0,spend=0,focused=0,force_first=0,marks=0;
inline long long before_spacing=0;
inline array<long long,N+1> visits{},attempts{};
inline int priority_axes(const List& pool,int rem){
    if(!spend||countbits(rem)<=spend)return rem;
    array<int,N> sizes{};
    for(const auto& w:pool)EACH(i,w.mask&rem)++sizes[i];
    int mask=0;
    while(countbits(mask)<spend){
        int k=first(rem^mask);
        EACH(i,rem^mask)if(sizes[i]<sizes[k])k=i;
        mask|=bit(k);
    }
    return mask;
}
inline long long hull_rows=0;
struct CommonCaps{
    array<Vec,N> range{};
    int seen=0;
    void offer(int axes,const Vec& enclosure){
        EACH(i,axes){
            if(!(seen&bit(i)))range[i]=enclosure;
            else AXIS(j)range[i][j]=either(range[i][j],enclosure[j]);
        }
        seen|=axes;
    }
    bool apply(Vec& prev,Data& rows,int rem,bool normal=false)const{
        if(rem&~seen)return false;
        AXIS(j){
            I c=prev[j];
            EACH(i,rem){
                c.l=max(c.l,range[i][j].l);
                c.h=min(c.h,range[i][j].h);
            }
            if(c.l>c.h)return false;
            Vec y{};
            if(normal)y[j]=1;else y=U[j];
            if(c.l>prev[j].l){rows.add(y,c.lo());++hull_rows;normal_rows+=normal;}
            if(c.h<prev[j].h){rows.add(-y,-c.hi());++hull_rows;normal_rows+=normal;}
            prev[j]=c;
        }
        return true;
    }
};
// A hint can decline an optional price test. In this case the interval
// is retained without any new height restriction.
inline int warm=0;
inline long long skipped_prices=0;
inline const Vec* warm_hint=nullptr;
inline bool plausible(const Data& d){
    if(d.impossible||!warm_hint)return false;
    double estimate[N];
    AXIS(i)estimate[i]=(*warm_hint)[i].mid();
    for(int k=d.size();k-->0;){
        auto p=d.rows.data()+k*(n+1);
        double h=-double(p[n]);
        AXIS(i)h+=p[i]*estimate[i];
        if(h < -20000.)return false;
    }
    return true;
}
inline bool possible_with(const Data& d,const Wall& w,const List& ws,Vec* enclosure=nullptr,Vec* normal=nullptr,Plane* plane=nullptr){
    CostMeter clocked(CostMeter::marginal);
    ++tested;
    Data child;
    child.rows.reserve(d.rows.size()+(n+1)*(4*n+24*(1+ws.size())));
    child.append(d);
    if(deep_filter&&int(ws.size())>=deep_filter)w.add(child,2);
    else cached(child,w);
    for(auto& a:ws)cached(child,w,&a);
    if(ray_terms==4&&!check_first_opposite(child,w,ws,false))return false;
    if(warm&&plausible(child)){
        if(enclosure)enclosure->fill(I::raw(0,unit));
        if(normal)normal->fill(I::raw(0,unit));
        ++skipped_prices;
        return true;
    }
    return !child.exclude(nullptr,nullptr,enclosure,nullptr,normal,nullptr,plane);
}
inline void strip(const Data& d,Wall w,const List& ws,int depth,Range& keep,Vec* enclosure=nullptr,Vec* normal=nullptr,Plane* plane=nullptr){
    Plane temp;
    Vec heights{};
    if(vector_steps&&!plane&&w.p->dotted&&w.p->q.h){
        plane=&temp;if(!enclosure)enclosure=&heights;
    }
    if(!narrow(w,ws)||!possible_with(d,w,ws,enclosure,normal,plane))return;
    if(plane&&!spatial_bound(w,*plane))return;
    if(!w.p->dotted||depth<=0||w.y.h-w.y.l<unit/16384){
        keep.combine({w.y.l,w.y.h});return;
    }
    ++strips_total;
    i64 a=w.y.l,b=w.y.h,c=(a+b)/2;
    // Only extrema are needed. Split the lower and upper portions separately.
    auto edge=[&](auto&& self,I band,int k,bool lower,Range& out)->void{
        Wall u(*w.p,band);
        if(!u.possible||!narrow(u,ws)||!possible_with(d,u,ws))return;
        if(k<=0||u.y.h-u.y.l<unit/16384){
            out.combine({u.y.l,u.y.h});return;
        }
        i64 z=(u.y.l+u.y.h)/2;
        I x=I::raw(u.y.l,z),y=I::raw(z,u.y.h);
        if(!lower)swap(x,y);
        self(self,x,k-1,lower,out);
        if(out.empty())self(self,y,k-1,lower,out);
    };
    Range lo,hi;
    edge(edge,I::raw(a,c),depth-1,true,lo);
    if(lo.empty())edge(edge,I::raw(c,b),depth-1,true,lo);
    if(lo.empty())return;
    edge(edge,I::raw(c,b),depth-1,false,hi);
    if(hi.empty())edge(edge,I::raw(a,c),depth-1,false,hi);
    if(hi.empty())return;
    keep.combine(lo);keep.combine(hi);
}
inline bool separates(const Data& d,Wall w,const List& ws,int depth){
    if(!w.possible||!narrow(w,ws)||!possible_with(d,w,ws))return true;
    if(!w.p->dotted||depth<=0||w.y.h-w.y.l<unit/262144)return false;
    i64 a=w.y.l,b=w.y.h,c=(a+b)/2;
    return separates(d,Wall(*w.p,I::raw(c,b)),ws,depth-1)&&
           separates(d,Wall(*w.p,I::raw(a,c)),ws,depth-1);
}
inline bool axis_price(Data& d,const List& ws,const List& pool,int rem){
    Vec xi{};
    if(d.exclude(&xi))return false;
    Data shortbase=d.shortlist(xi);
    EACH(i,rem){
        I h=dotI(U[i],xi);
        if(h.l<0||h.l>=unit)continue;
        i64 lo=0;
        for(int k=0;k<=ladder;++k){
            i64 step=k==0?unit/500:unit/(125>>(min(k,6)-1));
            i64 trial=min(unit,h.l+step);
            Data capped=shortbase;
            capped.add(-U[i],-I::exact(trial));
            bool supported=false;
            for(auto& w:pool)if(w.mask&bit(i)){
                if(!separates(capped,w,ws,cuts)){supported=true;break;}
            }
            if(supported)break;
            lo=trial;if(lo==unit)break;
        }
        if(lo>0){
            d.add(U[i],I::exact(lo));++axis_cuts;
            if(d.exclude(&xi))return false;
            shortbase=d.shortlist(xi);
        }
    }
    return true;
}
inline bool trim_selected(const Data& d,List& ws,bool& changed){
    if(!tight||int(ws.size())<strong)return true;
    for(size_t j=0;j<ws.size();++j){
        Wall& w=ws[j];
        if(!w.p->dotted||w.y.h-w.y.l<unit/2048)continue;
        List other=ws;other.erase(other.begin()+j);
        Range r;
        strip(d,w,other,tight,r);
        if(r.empty())return false;
        if(r.lo!=w.y.l||r.hi!=w.y.h){
            w=Wall(*w.p,r.iv());if(!w.possible)return false;changed=true;
        }
    }
    return true;
}
inline void split_bands(const List& ws,const Wall& w,List& out){
    if(!bands||!w.p->dotted||w.y.h-w.y.l<unit/4096){out.push_back(w);return;}
    vector<Range> selected;
    i64 loss=0;
    for(auto& a:ws){
        vector<Range> parts;
        if(allowed_y(w,a,&parts).empty())return;
        if(parts.size()<=1)continue;
        i64 gap=w.y.h-w.y.l;
        for(auto x:parts)gap-=x.hi-x.lo;
        if(gap>loss){loss=gap;selected=std::move(parts);}
    }
    if(selected.empty()){out.push_back(w);return;}
    for(auto x:selected){
        Wall u(*w.p,x.iv());
        if(u.possible&&narrow(u,ws))out.push_back(u);
    }
}
inline int chart=0;
inline long long chart_trimmed=0,chart_rejected=0;
inline bool cut_chart(const Vec& X,Wall& w){
    if(!w.possible)return false;
    AXIS(j)if(w.minJ[j].l>X[j].h)return false;
    EACH(j,w.mask)if((X[j].lo()*w.A[j]).l>w.s.h)return false;
    if(!w.p->dotted)return true;
    const Profile& a=*w.p;
    int i=w.anchor;
    I h=square(X[i].hi());
    I factor=pos(1-a.q);
    if(factor.h<=0)return false;
    if(factor.h<unit/1000000)return true;
    i64 lower=max(w.y.l,(roots[i]*(1-h)/((1+h)*root(factor.hi()))).l);
    i64 upper=w.y.h;
    if(factor.l>0){
        I value=pos(1-square(X[i].lo()))*C[i][i];
        if(value.h<factor.l)upper=min(upper,root(value.hi()/factor.lo()).h);
    }
    if(chart>=3){
        // The residual is perpendicular to U_i. Write its height in
        // the unit dual coordinates and also bound it by Cauchy.
        I e=fracI(energy_limit,10000),root_i=roots[i];
        I g=0;
        EACH(j,a.contact&~bit(i))g+=a.b[j]*roots[j]*X[j];
        I axial=a.rho*root_i;
        I L=pos(g.lo()-axial.hi()*X[i].hi()).lo();
        if(L.l>0){
            I p=root_i*X[i].lo();
            upper=min(upper,positive_root(factor+square(L),p*L,C[i][i]-square(p),true));
        }
        I cap=root(pos(factor*e));
        if(unit_cap()){
            I top=root(a.q*pos(e-square(X[i].lo()))).hi();
            I sum=pos(g.hi()-axial.lo()*X[i].hi()).hi();
            top=I::exact(min(top.h,sum.h));
            cap=I::exact(min(cap.h,(top+fracI(height_per_mille,1000)).h));
        }
        int rest=a.contact&~bit(i);
        if(countbits(rest)==1){
            int label=a.m[first(rest)];
            if(label==3&&unit_simple())
                cap=I::exact(min(cap.h,root(factor*fracI(49,80)).h));
            if(label>=4&&unit_pair())
                cap=I::exact(min(cap.h,root(factor*projected_cost(n-2)).h));
        }
        I p=root_i*X[i].hi();
        lower=max(lower,positive_root(factor+square(cap),p*cap,C[i][i]-square(p),false));
    }
    if(lower>upper)return false;
    if(chart>=2)AXIS(j)if(j!=i){
        I x=X[j].hi();
        if(x.h>=unit)continue;
        I v=C[j][j]*square((2*x)/(1+square(x)));
        I u=a.residual[j],g=C[i][j];
        I R=v*C[i][i]-square(g);
        if(R.h<=0){
            if(R.h<0||u.l>0||v.l>0)return false;
            continue;
        }
        I A=v*factor+square(u);
        if(!A.h)continue;
        upper=min(upper,positive_root(A,g*u,R,true));
        if(lower>upper)return false;
    }
    if(lower!=w.y.l||upper!=w.y.h){
        w=Wall(a,I::raw(lower,upper));
        ++chart_trimmed;
    }
    return w.possible;
}
inline int polish=0;
inline long long polished=0;
inline void refine_heights(const Data& d,const Vec& hint,Vec& X,int mask,int steps){
    if(!steps||!mask)return;
    Data part=d.shortlist(hint);
    EACH(i,mask){
        I x=dotI(U[i],hint);
        if(x.h<X[i].l||x.l>X[i].h)continue;
        for(int dir=0;dir<2;++dir){
            i64 l=dir?x.h:X[i].l,h=dir?X[i].h:x.l;
            for(int k=0;k<steps&&h-l>unit/5000;++k){
                i64 z=(l+h)/2;
                auto count=part.rows.size();
                part.add(dir?U[i]:-U[i],I::exact(dir?z:-z));
                bool cut=part.exclude();
                part.rows.resize(count);part.impossible=false;
                if(cut){
                    ++polished;
                    if(dir)X[i].h=z;else X[i].l=z;
                }
                if(dir==cut)h=z;else l=z;
            }
        }
    }
}
#include "triangle_ends.hpp"
inline void triangular_norm(Data& d,const List& ws,const Vec& hint){
    if(triangle_ends)triangle_end_prices(d,ws,hint);
    if(vertical<3||ws.empty())return;
    Vec r=matvec(C,hint);
    I norm2=dotI(hint,r);
    if(norm2.h>2*unit||norm2.l<unit/10)return;
    I low=fracI(max(8000,prior),10000);
    I norm=I::exact(clamp(norm2.l,low.l,fracI(19,20).l));
    I scale=root((deleted_entry(0,0)/4)/(1-norm));
    Vec direction=scale*r;
    for(auto& w:ws)triangular_prices(d,w.s,w.v,w.z,low,&direction,square(scale)*norm2);
}
inline bool cap_pool(Data& d,List& ws,List& pool,Vec& prices){
    CostMeter clocked(CostMeter::chart);
    Vec X{},hint{},f{};
    Plane cap;
    bool both=secants>=3&&prior;
    if(d.exclude(polish||tilts||both?&hint:nullptr,nullptr,&X,nullptr,both?&f:nullptr,nullptr,vector_steps?&cap:nullptr))return false;
    triangular_norm(d,ws,hint);
    if(polish&&int(ws.size())>=strong)
        refine_heights(d,hint,X,all,polish);
    if(propagate){
        AXIS(i){
            X[i].l=max(X[i].l,prices[i].l);
            X[i].h=min(X[i].h,prices[i].h);
            if(X[i].l>X[i].h)return false;
        }
        if(!propagate_heights(d,X))return false;
        prices=X;impose_heights(d,X);
    }
    if(tilts&&int(ws.size())>=tilt_start){
        if(!tilted_prices(d,hint,X,both?&f:nullptr))return false;
        if(propagate&&!propagate_heights(d,X))return false;
        prices=X;impose_heights(d,X);
    }
    {
        DiameterScope near_price(ws);
        if(prior&&secants)at_origin(d,X,both?&f:nullptr,both?&hint:nullptr);
        if(both&&multiply)product_rows(d,X,f,hint,ws.size());
        for(auto& face:through)face.impose(d,X);
        if(both&&face_frames)face_supports(d,X,f,hint,ws.size());
    }
    if(ray_terms)ray_prices(d,ws,pool,hint,X);
    for(auto& w:ws)if(!cut_chart(X,w)||!spatial_bound(w,cap))return false;
    auto bad=[&](Wall& w){
        if(cut_chart(X,w)&&spatial_bound(w,cap))return false;
        ++chart_rejected;return true;
    };
    pool.erase(remove_if(pool.begin(),pool.end(),bad),pool.end());
    return !pool.empty();
}
inline bool condition(List& ws,List& pool,int rem,Data& d,const Data& inherited={}){
    if(!contract(ws)||!all_links(ws)||!lifted_assignment(ws)||cell_obstruction(ws))return false;
    List out;
    for(auto w:pool)if((w.mask&rem)&&narrow(w,ws))split_bands(ws,w,out);
    pool.swap(out);out.clear();
    Data add;
    Vec prices;prices.fill(I::raw(0,unit));
    Vec xi_box=prices;
    for(int it=0;it<=rounds;++it){
        d=known(ws);
        d.append(inherited);
        if(jump_steps>=2)EACH(i,rem){
            I t=0;
            for(auto& w:ws)if(w.s.h>0)t=I::exact(max(t.l,(w.A[i].lo()/w.s.hi()).l));
            for(int pass=0;pass<jump_steps;++pass){
                i64 before=t.l;
                for(auto& w:ws)t=length_jump(t,i,C,roots[i],w.v,w.s,w.z);
                if(before==t.l)break;
            }
            if(t.h<unit)d.add(U[i],j_lower(t));
        }
        if(!envelope(d,pool,rem)||!separate_budgets(d)||d.exclude())return false;
        d.append(add);
        if(it&&propagate)impose_heights(d,prices);
        if(polygon&&polygon_early&&int(ws.size())>=polygon_early&&polygon_rows(d,ws))return false;
        if(chart&&!cap_pool(d,ws,pool,prices))return false;
        if(!it&&earlier_turn(d,ws,-1))return false;
        if(!it&&ray_clip&&ray_terms&&!fold&&n>=9&&ws.size()>=2&&ws.size()<=5&&
           (ws.size()<=3||pool.size()>34||nodes%12==0)){
            auto before=d.rows.size();
            if(project_next_edges(d,ws,-1))return false;
            add.rows.insert(add.rows.end(),d.rows.begin()+before,d.rows.end());
        }
        if(!it&&ws.size()>=2){
            auto before=d.rows.size();
            if(!pending_supports(d,ws,pool,rem,false))return false;
            if(compare_crossings(d,ws,-1)||directed_support(d,ws,-1)||compare_returns(d,ws)||
               corner_exits(d,ws,false))return false;
            add.rows.insert(add.rows.end(),d.rows.begin()+before,d.rows.end());
        }
        if(!it&&unfold_level>=4&&ws.size()>=2&&unfolded(d,ws))return false;
        if(!it&&look&&look_early&&int(ws.size())>=look_early&&missing_wall(d,ws))return false;
        if(it>=rounds)return true;
        bool changed=false;
        if(!trim_selected(d,ws,changed))return false;
        int active=priority_axes(pool,rem);
        if(cuts&&int(ws.size())>=strong){
            size_t original=d.rows.size();
            if(!axis_price(d,ws,pool,focused?active:rem))return false;
            add.rows.insert(add.rows.end(),d.rows.begin()+original,d.rows.end());
            changed|=d.rows.size()!=original;
        }
        Vec hint{};
        if(thin&&d.exclude(&hint))return false;
        Data local=d.shortlist(hint);
        CommonCaps hulls,walls;
        bool price=hull>0&&int(ws.size())>=hull;
        Domains domain(pool,rem);
        vector<Plane> stamps;
        bool pairs=mutual&&price&&active==rem&&pool.size()<=320&&countbits(rem)>=2;
        vector<Vec> boxes;
        vector<Range> shared;
        if(pairs)stamps.reserve(pool.size());
        if(pairs&&share){
            boxes.reserve(pool.size());
            for(auto& w:ws)shared.push_back({w.y.l,w.y.h});
        }
        array<int,N> amounts{};
        if(strip_limit)for(auto& v:pool)EACH(i,v.mask&active)++amounts[i];
        if(warm&&thin)warm_hint=&hint;
        for(auto& w:pool){
            if(!(w.mask&active)){out.push_back(w);continue;}
            Range keep;
            Vec box{},normal{};
            Vec* ask=normal_caps&&price?&normal:nullptr;
            Plane stamp;Plane* plane=pairs?&stamp:nullptr;
            bool check=domain.rem&~w.mask;
            int depth=int(ws.size())>=strong?strips:0;
            if(strip_limit&&depth){
                bool few=false;
                EACH(i,w.mask&active)if(amounts[i]<=strip_limit)few=true;
                if(!few)depth=0;
            }
            if(check){
                Wall u=w;
                Data prior=local;
                Vec top{};
                if(!domain.restrict(u,prior,top))continue;
                strip(prior,u,ws,depth,keep,price?&box:nullptr,ask,plane);
                if(price&&!keep.empty())AXIS(j){
                    box[j].l=max(box[j].l,top[j].l);
                    box[j].h=min(box[j].h,top[j].h);
                    if(box[j].l>box[j].h){keep=Range{};break;}
                }
            }else strip(local,w,ws,depth,keep,price?&box:nullptr,ask,plane);
            if(keep.empty())continue;
            if(share&&price){
                bool ok=true;
                AXIS(j){
                    box[j].l=max({box[j].l,prices[j].l,w.minJ[j].l});
                    box[j].h=min(box[j].h,prices[j].h);
                }
                EACH(i,w.mask)if(w.s.h<w.A[i].l)
                    box[i].h=min(box[i].h,(w.s.hi()/w.A[i].lo()).h);
                AXIS(j)ok&=box[j].l<=box[j].h;
                if(!ok)continue;
                if(w.p->dotted){
                    Wall u=w;
                    if(!cut_chart(box,u))continue;
                    auto before=keep;
                    keep.meet({u.y.l,u.y.h});
                    if(keep.empty())continue;
                    shared_own+=keep.lo!=before.lo||keep.hi!=before.hi;
                }
            }
            if(price)hulls.offer(w.mask&rem,box);
            if(ask)walls.offer(w.mask&rem,normal);
            if(keep.lo!=w.y.l||keep.hi!=w.y.h){
                Wall sub(*w.p,keep.iv());
                changed=true;
                if(!sub.possible)continue;
                out.push_back(sub);
            }else out.push_back(w);
            if(pairs){
                stamps.push_back(stamp);
                if(share)boxes.push_back(box);
            }
        }
        warm_hint=nullptr;
        if(pairs){
            CostMeter clocked(CostMeter::arc);
            CommonSupport support(out,ws,stamps,rem,share?&boxes:nullptr);
            int size=add.size();
            if(!support.reduce(add,hint,changed,share>=2?&shared:nullptr,&local))return false;
            if(planes>=3&&add.size()>size)changed=true;
        }
        if(price){
            int old=add.size();
            if(!hulls.apply(prices,add,active))return false;
            if(normal_caps&&!walls.apply(xi_box,add,active,true))return false;
            changed|=old!=add.size();
        }
        changed|=out.size()!=pool.size();
        pool.swap(out);out.clear();
        // Every selected interval must be supported on every remaining axis.
        for(size_t i=0;i<ws.size();++i)if(ws[i].p->dotted){
            array<Range,N> support;
            for(auto& w:pool){
                Range r=allowed_y(ws[i],w);
                EACH(j,w.mask&rem)support[j].combine(r);
            }
            Range r(ws[i].y.l,ws[i].y.h);
            EACH(j,rem)r.meet(support[j]);
            if(!shared.empty())r.meet(shared[i]);
            if(r.empty())return false;
            if(r.lo!=ws[i].y.l||r.hi!=ws[i].y.h){
                ws[i]=Wall(*ws[i].p,r.iv());changed=true;
            }
        }
        if(!changed)return true;
        if(!contract(ws))return false;
        for(auto w:pool)if(narrow(w,ws))out.push_back(w);
        pool.swap(out);out.clear();
    }
    return true;
}
#include "consistency.hpp"
#include "further.hpp"
#include "refinement.hpp"
inline void show_state(const List& ws,const List& pool,int rem,const Data& d){
    Vec xi;
    double price=0;
    d.exclude(&xi,&price);
    cout<<"conditional "<<nodes;
    for(auto& w:ws)cout<<" "<<w.str();
    cout<<" rows "<<d.size()<<" price? "<<price<<" X "<<matvec(U,xi)<<endl;
    EACH(i,rem){
        int count=0,dot=0;
        for(auto& w:pool)if(w.mask&bit(i)){++count;dot+=w.p->dotted;}
        cout<<" axis "<<i+1<<" total "<<count<<" dotted "<<dot;
        int left=report;
        for(auto& w:pool)if(w.mask&bit(i)){
            if(--left<0)break;
            cout<<" "<<w.str();
        }
        cout<<endl;
    }
}
inline int select_axis(const List& pool,int rem){
    int a=-1;
    array<int,N> sizes{};
    for(auto& w:pool)EACH(i,w.mask&rem)++sizes[i];
    EACH(i,rem)if(a<0||sizes[i]<sizes[a])a=i;
    return a;
}
// Split a short edge with an unresolved finite contact before
// assigning the other arms. The time to cosine ratio varies much
// faster on the short edge than its reciprocal-length parameter.
// This affects ordering only. Both closed children are mandatory.
inline int short_pivots=0;
inline int short_edge_pivot(const List& ws,int rem){
    if(!ray_clip||!interim||ws.size()<2||ws.size()>5||countbits(rem)<2||n<9||n>10||fold)return -1;
    int choice=-1;
    double best=0;
    for(int j=0;j<int(ws.size());++j){
        const auto& w=ws[j];
        if(!w.p->dotted||w.y.l<unit/2||w.y.h-w.y.l<=unit/2048)continue;
        int tight=0;
        for(int a=0;a<int(ws.size());++a)if(j!=a&&ws[a].p->dotted){
            I contact_bound=contact(w,ws[a]);
            I z=w.z*ws[a].z;
            if(contact_bound.h<z.l)++tight;
        }
        if(!tight)continue;
        I span=w.s/roots[w.anchor];
        double target=(graph[w.anchor]?0.021:0.008);
        double score=tight*(span.h-span.l)/double(unit)/target;
        if(score>1.&&score>best){best=score;choice=j;}
    }
    return choice;
}
inline long long wide15_calls=0,wide15_passed=0;
inline bool full_turns(const Data& d,const List& ws,int rem){
    if(!ray_clip||!ray_terms||flag_tail||ws.size()<2||ws.size()>6||stop_now()||
       d.size()>19800||cutoff<7)return false;
    if(!marked_fork()&&(n!=9||fold||(family!='E'&&family!='D')||!unit_cap()))return false;
    int fixed=0;
    for(auto& w:ws)fixed+=w.z.l>unit/64&&w.z.h-w.z.l<=unit/8192;
    if(!marked_fork()){
        if(countbits(rem)<2)return false;
        if(ws.size()>=5&&fixed<2&&nodes>95&&nodes%14)return false;
        if(nodes>230&&(ws.size()>=5||fixed<2)&&nodes%11)return false;
        if(wide15_calls>=220&&nodes%17)return false;
    }else if(nodes>210&&nodes%9)return false;
    Vec point{};
    if(d.exclude(&point))return true;
    ++wide15_calls;
    if(!test_next_turn(d,ws,point,-1,(ws.size()<=4&&fixed>=2)?-2400:-650))return false;
    ++wide15_passed;return true;
}
void branch(List ws,List pool,int rem,const Data& inherited={}){
    if(stop_now())return;
    ++nodes;++visits[ws.size()];
    if(marks&&nodes%marks==0){
        cout<<"at node "<<nodes<<" seconds "<<elapsed()<<" remaining "<<rem;
        for(auto& w:ws)cout<<" "<<w.str();
        cout<<endl;
    }
    if(!canonical(ws))return;
    if(!contract_e8_singleton(ws,pool,rem))return;
    if(fork_gap(ws,pool,rem))return;
    if(!rem){++complete;refine(ws,0,0,inherited);return;}
    Data d,carry;
    if(!condition(ws,pool,rem,d,inherited))return;
    if(full_turns(d,ws,rem))return;
    if(ws.size()>=2&&ws.size()<=5){
        bool dense=ws.size()<=3&&pool.size()>=15;
        if((nodes<=45||dense||(ws.size()==4&&pool.size()>=24&&nodes%5==0))
            &&follow_forced(d,ws,4))return;
    }
    if(relay&&d.exclude(nullptr,nullptr,nullptr,&carry))return;
    if(early_vertices&&int(ws.size())>=early_vertices&&VertexOrder::retry(d,ws))return;
    if(cross_stage>1&&int(ws.size())>=cross_stage&&sector_cuts(d,ws))return;
    if(line_depth&&line_stage>1&&int(ws.size())>=line_stage&&edge_gaps(d,ws))return;
    if(hot_stage&&int(ws.size())>=hot_stage){
        if(missing_wall(d,ws,true)||retry_open_edge(d,ws))return;
    }
    ++attempts[ws.size()];
    if(marks&&nodes%marks==0)show_state(ws,pool,rem,d);
    if(report&&nodes<=20)show_state(ws,pool,rem,d);
    if(probe&&int(ws.size())>=probe){++countopen;return;}
    if(high_first){
        for(size_t k=0;k<ws.size();++k){
            Wall saved=ws[k];
            EACH(j,saved.p->contact){
                int lo=saved.p->m[j],hi=saved.p->last[j];
                if(lo<=cutoff||lo==hi||lo>=high_first)continue;
                int mid=hi?(lo+hi)/2:2*lo-1;
                for(int dir:{0,1}){
                    Profile p=*saved.p;
                    if(!p.band(j,dir==0?lo:mid+1,dir==0?mid:hi))continue;
                    if(saved.y.l>p.zmax.h)continue;
                    ws[k]=Wall(p,I::raw(saved.y.l,min(saved.y.h,p.zmax.h)));
                    if(ws[k].possible)branch(ws,pool,rem,carry);
                    if(stop_now())break;
                }
                return;
            }
        }
    }
    if(mixed_pivot(ws,[&](){branch(ws,pool,rem,carry);}))return;
    const int pivot=select_axis(pool,rem);
    int amount=0;
    if(force_first)for(auto& w:pool)amount+=bool(w.mask&bit(pivot));
    bool assign=force_first&&amount<=force_first;
    before_spacing+=assign;
    if(!assign&&contact_split&&split_contacts(ws,[&](){branch(ws,pool,rem,carry);}))return;
    if(!assign){
        int which=short_edge_pivot(ws,rem);
        if(which>=0){
            Wall w=ws[which];
            ++short_pivots;
            i64 mid=(w.y.l+w.y.h)/2;
            for(I h:{I::raw(mid,w.y.h),I::raw(w.y.l,mid)}){
                ws[which]=Wall(*w.p,h);
                if(ws[which].possible)branch(ws,pool,rem,carry);
                if(stop_now())break;
            }
            return;
        }
    }
    if(!assign&&interim>0){
        for(size_t k=0;k<ws.size();++k){
            Wall w=ws[k];
            if(!w.p->dotted||(w.y.h-w.y.l)*i128(interim)<=w.p->zmax.h)continue;
            i64 mid=(w.y.h+w.y.l)/2;
            for(I y:{I::raw(mid,w.y.h),I::raw(w.y.l,mid)}){
                ws[k]=Wall(*w.p,y);
                if(ws[k].possible)branch(ws,pool,rem,carry);
            }
            return;
        }
    }
    int i=pivot;
    assert(i>=0);
    for(auto& w:pool)if(w.mask&bit(i)){
        ws.push_back(w);
        branch(ws,pool,rem&~w.mask,carry);
        ws.pop_back();
        if(stop_now())return;
    }
}
void conditioned(const vector<int>& live,int goal){
    int scope=goal?goal:all;
    if(symmetry){
        assert(!choose_anchor&&scope==all);
        orient();
    }
    List pool;
    for(int id:live)pool.push_back(cells[id].w);
    int i=first_target?first_target-1:select_axis(pool,scope);
    assert(i>=0&&i<n&&(scope&bit(i)));
    int at=0,used=0;
    for(auto& w:pool)if(w.mask&bit(i)){
        ++at;
        if(choose_anchor&&at!=choose_anchor)continue;
        ++used;
        uint64_t prev=countopen;
        branch({w},pool,scope&~w.mask);
        cout<<"root "<<at<<" "<<w.str()<<" nodes "<<nodes<<" boxes "<<boxes<<" unresolved "<<countopen-prev<<" seconds "<<elapsed()<<endl;
        if(stop_now())break;
    }
    if(choose_anchor&&!used)throw invalid_argument("missing anchor");
    if(look_trace>1){
        cout<<"continuations";
        AXIS(i)AXIS(j)if(winners[i][j])cout<<" "<<i+1<<"/"<<j+1<<"="<<winners[i][j];
        cout<<endl;
    }
    if(cs8_start||cs8_marginal)cout<<"Shared crossings "<<cs8_hit<<"/"<<cs8_pass<<"/"<<cs8_focus<<"/"<<cs8_start
        <<" frames "<<cs8_visits<<" axes "<<cs8_axis<<" rejected "<<cs8_cut<<"/"<<cs8_excluded
        <<" marginal "<<cs8_drop<<"/"<<cs8_marginal<<endl;
    if(fg12_checked||fg12_pairs)cout<<"Strict contacts "<<fg12_dropped<<"/"<<fg12_checked
        <<" pairs "<<fg12_pairs<<" early "<<fg12_saved<<endl;
    if(fo11_test)cout<<"Folded returns "<<fo11_block<<"/"<<fo11_test<<" pairs "<<fo11_pair
        <<" rows "<<fo11_rows<<" direct "<<fo11_direct<<endl;
    if(pd10_trials)cout<<"Pending steps "<<pd10_trials<<" corners "<<pd10_wall
        <<" alternatives "<<pd10_rows<<" rows "<<pd10_drops<<" rejected "<<pd10_priced<<" cuts"<<endl;
    if(tc10_tests)cout<<"Directed supports "<<tc10_priced<<"/"<<tc10_complete
        <<" live "<<tc10_viable<<" skipped "<<tc10_fail<<" removed "<<tc10_retired
        <<" axes "<<tc10_asked<<"/"<<tc10_tests<<" rows "<<tc10_raised
        <<" mixed "<<tc10_cuts<<" singles "<<tc10_sharp<<" direct "<<tc10_quick<<"/"<<tc10_try<<endl;
    if(cr13_trials||cr13_samples)cout<<"Corner exits "<<cr13_hits<<"/"<<cr13_complete<<"/"<<cr13_trials
        <<" fixed "<<cr13_groups<<" added "<<cr13_rows<<" samples "<<cr13_passed<<"/"<<cr13_samples<<endl;
    if(ce15_asked)cout<<"Simultaneous turns "<<ce15_done<<"/"<<ce15_asked<<endl;
    if(ax12_calls){
        cout<<"Additional exits "<<ax12_price<<"/"<<ax12_full<<"/"<<ax12_trials<<"/"<<ax12_calls
            <<" continued "<<ax12_missing<<"/"<<ax12_exact;
        AXIS(i)AXIS(j)if(ax12_hits[i][j])cout<<" "<<i+1<<"/"<<j+1<<"="<<ax12_hits[i][j];
        cout<<endl;
    }
    if(jr11_trials){
        cout<<"Joint returns "<<jr11_drop<<"/"<<jr11_count<<" tried "<<jr11_trials
            <<" corners "<<jr11_finite<<" ruled out "<<jr11_cap<<" next "<<jr11_solved<<"/"<<jr11_test
            <<" saved "<<jr11_saved;
        AXIS(i)AXIS(j)if(jr11_axes[i][j])cout<<" "<<i+1<<"/"<<j+1<<"="<<jr11_axes[i][j];
        cout<<endl;
    }
    if(af15_tested||af15_prices)cout<<"Exit contacts "<<af15_removed<<"/"<<af15_tested
        <<" lifts "<<af15_prices<<" prices "<<af15_disjoint<<" gaps"<<endl;
    if(wide15_calls)cout<<"Broad turns "<<wide15_passed<<"/"<<wide15_calls<<endl;
    if(ve14_tried){
        cout<<"Earlier turns "<<ve14_whole<<" partial "<<ve14_refine<<" final "<<ve14_clips<<"/"<<ve14_parts<<" splits "<<ve14_tried<<" LP families";
        AXIS(a)AXIS(i)if(ve14_used[a][i])cout<<" "<<a+1<<"/"<<i+1<<"="<<ve14_halt[a][i]<<"/"<<ve14_used[a][i];
        cout<<endl;
    }
    if(short_pivots)cout<<"Short pivots "<<short_pivots<<endl;
    if(gp_calls)cout<<"Gale directions "<<gp_calls<<" prices "<<gp_prices
        <<" pivots "<<gp_pivots<<" splits "<<gp_splits<<" gains "<<gp_gains
        <<" faces "<<gp_faces<<" branches "<<gp_stars<<endl;
    if(gp_project)cout<<"Retained projection "<<gp_project<<" gaps "<<gp_threshold<<endl;
    if(rc9_uses)cout<<"Reverse contacts "<<rc9_changes<<"/"<<rc9_uses<<" narrowed "
        <<rc9_empty<<" lost "<<rc9_rows<<" rows"<<endl;
    if(ct_tried||ct_chords){
        cout<<"Turn core "<<ct_added<<" active "<<ct_parents<<" parents "<<ct_chords
            <<" chords "<<ct_recent<<"/"<<ct_prior<<" repeats";
        AXIS(i)AXIS(j)if(ct_win[i][j])cout<<" "<<i+1<<"/"<<j+1<<"="<<ct_win[i][j];
        cout<<endl;
    }
    if(ct_tried)cout<<"Turn axes "<<ct_tried<<" nodes "<<ct_nodes
        <<" LPs "<<ct_programs<<" hits "<<ct_hits<<" closed "<<ct_closed
        <<" rows "<<ct_rows<<" onward "<<ct_rejected<<"/"<<ct_visits<<endl;
    if(look_trace>1&&countopen)for(const auto& s:ct_trials)cout<<s<<endl;
    if(rp14_pairs)cout<<"Unscaled contacts "<<rp14_pairs<<" multiple "<<rp14_main
        <<" isolated "<<rp14_axis<<" tails "<<rp14_tail<<endl;
    if(mp_splits||ct_forests)cout<<"Finite turns "<<ct_forests<<" removed "<<ct_lost<<" split "<<mp_splits<<endl;
    if(dmt_calls)cout<<"Diameter prices "<<dmt_calls<<" raised "<<dmt_raised<<" local "<<dmt_local<<" peak "<<dmt_peak<<" angular "<<gp_heights<<endl;
    if(frontier_calls)cout<<"Corner fronts "<<frontier_calls<<" vertices "<<fs_vertices<<" boundary "
        <<fs_boundary<<" locked "<<fs_saturated<<" lost "<<fs_lost<<" contacts "
        <<fs_specs<<" added "<<fs_new<<" priced "<<fs_priced<<" closed "<<fs_closed
        <<" single "<<fs_single<<" many "<<fs_many<<endl;
    if(te_queries)cout<<"Turn hull "<<te_queries<<" complete "<<te_unions<<" LPs "<<te_lp
        <<" rows "<<te_saved<<" single "<<te_direct<<" joined "<<te_joined
        <<" ruled "<<te_infeasible<<" blocks "<<te_blocks<<" budget "<<te_budget<<endl;
    if(fork_gap_nodes)cout<<"D8 finite opening gap "<<fork_gap_nodes<<" nodes"<<endl;
    if(e8_singleton_narrowed||e8_singleton_empty||e8_second_end)
        cout<<"E8 singleton parameter "<<e8_singleton_narrowed<<" narrowed "<<e8_singleton_empty
            <<" empty "<<e8_second_end<<" second ends"<<endl;
    CostMeter::show();
    cout<<"visited";
    for(int k=1;k<=n;++k)cout<<" "<<attempts[k]<<"/"<<visits[k];
    cout<<" before spacing "<<before_spacing<<endl;
    cout<<"conditional scope "<<scope<<" axis "<<i+1<<" restriction "<<choose_anchor<<" roots "<<used<<" nodes "<<nodes
        <<" complete "<<complete<<" boxes "<<boxes<<" open "<<countopen<<" checks "<<checks
        <<" exact "<<accepted<<" fan "<<fan_drops<<"/"<<fan_groups<<"/"<<fan_cuts<<"/"<<fan_tests<<" vectors "<<vector_drops<<"/"<<vector_cuts<<"/"<<vector_tests<<" ranges "<<range_hits<<"/"<<range_queries<<" simultaneous "<<simultaneous_failed<<"/"<<simultaneous_drops<<"/"<<simultaneous_prices<<"/"<<simultaneous_checks<<"/"<<simultaneous_calls<<" mutual "<<mutual_axes<<"/"<<mutual_pairs<<"/"<<mutual_cuts<<"/"<<mutual_bands<<"/"<<mutual_checks<<"/"<<mutual_rows<<" extensions "<<lifted_walls<<"/"<<lifted_pairs<<"/"<<lift_rejected<<"/"<<lift_sets<<"/"<<lifted_rows<<" common_prices "<<mixed_box_rows<<"/"<<adaptive_rows<<" supports "<<reach_fails<<"/"<<reach_tests<<"/"<<reach_bounds<<" assigned "<<full_hits<<"/"<<full_requests<<" memo "<<hits<<"/"<<requests<<" radial "<<radial_rows<<" energy caps "<<ellipsoid_rows<<" labeled "<<labeled<<" affine "<<excluded_labels<<"/"<<tested_diagrams<<" links "<<bad_links<<"/"<<checked_links<<" released "<<complementary_rows<<" quantized "<<discrete_close<<"/"<<discrete_link<<"/"<<discrete_force<<"/"<<discrete_fail<<"/"<<discrete_tests<<" farther "<<further_drops<<"/"<<further_calls<<"/"<<further_trials<<"/"<<further_nodes<<" combined "<<double_caps<<" turned "<<turned_one<<"/"<<turned_two<<"/"<<turned_pairs<<"/"<<turned_group<<" sections "<<section_closed<<"/"<<section_next<<"/"<<section_cuts<<"/"<<section_vertices<<"/"<<section_calls<<" tubes "<<tube_one<<"/"<<tube_two<<"/"<<tube_steps<<"/"<<tube_selected<<"/"<<tube_directions<<"/"<<double_sets<<"/"<<double_points<<"/"<<double_price<<" direct "<<quick_edge<<"/"<<quick_edge_uses<<" recent "<<recent_saves<<"/"<<recent_calls<<" return_side "<<side_extent<<"/"<<side_gains<<"/"<<side_spectrum<<"/"<<side_lifts<<" return_price "<<return_pure<<"/"<<return_gain<<"/"<<return_rows<<" stairs "<<stair_raised<<"/"<<stair_used<<"/"<<stair_axes<<"/"<<stair_hits<<"/"<<stair_builds<<"/"<<stair_tried<<"/"<<stair_dotted<<"/"<<stair_gaps<<" jumps "<<jump_cuts<<"/"<<jump_windows<<"/"<<jump_gains<<" simply "<<many_cuts<<"/"<<many_calls<<"/"<<many_blocks<<"/"<<max_open<<" cliques "<<rejected_links<<"/"<<complete_links<<" hidden_returns "<<hr_calls<<"/"<<hr_known<<"/"<<hr_finite<<"/"<<hr_open<<"/"<<hr_used<<" ratios "<<nv_boxes<<"/"<<nv_edges<<"/"<<nv_lower<<"/"<<nv_upper<<"/"<<nv_intercepts<<" scales "<<sr_limited<<"/"<<sr_cached<<"/"<<sr_exact<<"/"<<sr_joined<<" energy_at "<<me_seen<<"/"<<me_heights<<"/"<<me_adjusted<<"/"<<me_normalized<<"/"<<me_tangent<<" projection_steps "<<ps_walls<<"/"<<ps_axes<<"/"<<ps_lower<<"/"<<ps_fixed<<"/"<<ps_caps<<"/"<<ps_charge<<" new_slots "<<ca_tests<<"/"<<ca_slots<<"/"<<ca_valid<<" fibre "<<fs_calls<<"/"<<fs_seen<<"/"<<fs_retained<<"/"<<fs_mixed<<"/"<<fs_height<<"/"<<fs_paid<<" ray_clip "<<ry_credits<<"/"<<ry_lower<<"/"<<ry_cones<<" ray_rows "<<ry_keep<<"/"<<ry_terms<<"/"<<ry_checked<<"/"<<ry_offers<<"/"<<ry_next<<"/"<<ry_orig<<" face_frames "<<ff_products<<"/"<<ff_chords<<"/"<<ff_orders<<"/"<<ff_terms<<"/"<<ff_blocks<<" triangle_bases "<<tri_sides<<"/"<<tri_feet<<" joint_triangle "<<tp_joint<<"/"<<tp_wall<<"/"<<tp_gains<<"/"<<tp_tested<<" moving_faces "<<mf_rows<<"/"<<mf_copied<<"/"<<mf_extra<<"/"<<mf_tests<<"/"<<mf_calls<<" polygon_moves "<<st_issued<<"/"<<st_passes<<"/"<<st_fixed<<"/"<<st_candidates<<" strip_rows "<<strip_rows<<"/"<<strip_six<<"/"<<strip_oriented<<" triangle_strip "<<te_turn_rows<<"/"<<te_turns<<"/"<<te_present<<"/"<<te_same<<" triangle_ends "<<te_raised<<"/"<<te_prices<<"/"<<te_contacts<<"/"<<te_tried<<"/"<<te_axes<<"/"<<te_levels<<"/"<<te_builds<<" hidden_pair "<<arm_used<<"/"<<arm_caps<<"/"<<arm_hits<<"/"<<arm_rejected<<"/"<<arm_trials<<" cells "<<cell_proved<<"/"<<cell_cut<<"/"<<cell_price<<"/"<<cell_known<<" finite_levels "<<forbidden_openings<<"/"<<checked_openings<<" reverse "<<reverse_angles<<"/"<<reverse_labels<<" occupied "<<occupied_q<<"/"<<occupied_old<<"/"<<occupied_recip<<"/"<<occupied_test<<" small_face "<<sf_walls<<"/"<<sf_pairs<<"/"<<sf_supports<<" exit_ranges "<<ee_tighter<<"/"<<ee_direct<<"/"<<ee_spans<<"/"<<ee_lowers<<"/"<<ee_tests<<" exit_caps "<<rc_rows<<"/"<<rc_gains<<"/"<<rc_gaps<<"/"<<rc_levels<<"/"<<rc_lifts<<"/"<<rc_trials<<" tied_axes "<<ue_group<<"/"<<ue_shared<<"/"<<ue_distinct<<"/"<<ue_known<<"/"<<ue_levels<<"/"<<ue_vertices<<" forks "<<d4_alone<<"/"<<d4_inside<<"/"<<d4_whole<<"/"<<d4_release<<" original_steps "<<hs_raised<<"/"<<hs_split<<"/"<<hs_skipped<<"/"<<hs_dotted<<"/"<<hs_tested<<"/"<<hs_calls<<"/"<<hs_cache<<" second_lifts "<<sl_trims<<"/"<<sl_triangle<<"/"<<sl_blocked<<"/"<<sl_choices<<"/"<<sl_tail<<"/"<<sl_cases<<" products "<<mul_paid<<"/"<<mul_calls<<"/"<<mul_pivots<<"/"<<mul_terms<<"/"<<mul_psd<<"/"<<mul_seen<<" frames "<<frame_count<<"/"<<frame_tighter<<" bundles "<<bundle_rows<<"/"<<bundle_radiating<<"/"<<bundle_valid<<"/"<<bundle_attempts<<" triple "<<triple_cuts<<"/"<<triple_tested<<" cone cuts "<<face_cuts<<"/"<<face_count<<" visible "<<visible_cuts<<"/"<<visible_tests<<" angle "<<corner_rows<<"/"<<mixed_rows<<" hull "<<hull_rows<<" pair cuts "<<axial_rows<<"/"<<six_angles<<" chart "<<chart_trimmed<<"/"<<chart_rejected<<" next "<<look_closed<<"/"<<looking<<"/"<<look_tests<<"/"<<look_attempts<<" propagated "<<propagated<<"/"<<interval_empty<<" polished "<<polished<<" retuned "<<retuned<<" repeated "<<repeated_drops<<"/"<<repeated_checks<<" urgent "<<urgent_tests<<"/"<<skipped_thresholds<<" window "<<window_cuts<<"/"<<window_tests<<"/"<<window_cases<<"/"<<window_trims<<" promoted "<<recalled_drops<<"/"<<recalled_vertices<<"/"<<recalled_tests<<" points "<<point_kills<<"/"<<point_exact<<"/"<<point_offers<<"/"<<point_visits<<"/"<<point_remembered<<" induced "<<all_saved<<"/"<<all_prunes<<"/"<<all_calls<<"/"<<all_found<<"/"<<all_searched<<"/"<<all_tests<<"/"<<all_hits<<"/"<<all_joined<<" extra "<<continued_drops<<"/"<<continued_sets<<"/"<<continued_nodes<<"/"<<continued_edges<<"/"<<continued_removals<<"/"<<continued_prices<<" exterior "<<external_cuts<<"/"<<external_checks<<" continued "<<external_saved<<"/"<<external_shifts<<" rotation "<<rotated<<"/"<<rotation_cells<<"/"<<rotation_rows<<" edge_sum "<<bend_psd<<"/"<<bend_rows<<" distances "<<lower_distances<<"/"<<upper_distances<<" block_join "<<joined_steps<<"/"<<joined_lists<<"/"<<joined_ranges<<"/"<<joined_closed<<" pair_return "<<shifted_full_shadows<<" block_moves "<<unfold_vertices<<"/"<<unfold_moved_rows<<"/"<<unfold_secondary<<"/"<<unfold_moved_cuts<<"/"<<unfold_projected_cuts<<"/"<<unfold_shadow_pairs<<" ambient_lp "<<unf_calls<<"/"<<unf_direct<<"/"<<unf_skips<<"/"<<unf_forced<<"/"<<unf_sites<<"/"<<unf_ranges<<"/"<<unf_choices<<"/"<<unf_cuts<<"/"<<unf_dual<<"/"<<unf_contacts<<"/"<<unf_contact_drops<<" window_lift "<<ambient_windows<<"/"<<ambient_axial<<"/"<<ambient_empty<<"/"<<ambient_pairs<<" recovered_pairs "<<ambient_pair_cells<<"/"<<ambient_pair_rows<<" restored "<<restored_frames<<"/"<<restored_edges<<"/"<<restored_rows<<" hidden_axis "<<regained_shadows<<"/"<<regained_pairs<<"/"<<regained_cuts<<" grid_prices "<<grid_pairs<<"/"<<grid_stars<<" path_grid "<<grid_calls<<"/"<<grid_drops<<"/"<<grid_changes<<"/"<<grid_trims<<" common_table "<<common_tables<<"/"<<table_reuse<<"/"<<table_cuts<<"/"<<table_tests<<"/"<<table_giveup<<" lifted_again "<<other_incompatible<<" transverse_step "<<transverse_moves<<"/"<<transverse_caps<<"/"<<seven_rejected<<"/"<<seven_kept<<" openings "<<foot_prices<<"/"<<foot_improved<<" exchange "<<exchange_rows<<" shared "<<shared_seen<<"/"<<shared_reverse<<"/"<<shared_misses<<"/"<<shared_caps<<"/"<<shared_own<<" secants "<<secant_original<<"/"<<secant_mixed<<"/"<<secant_other<<" borrowed "<<borrowed<<"/"<<borrow_attempts<<" reuse "<<reused_prices<<" skipped "<<skipped_prices<<" normal "<<normal_rows<<" parent "<<relay_rows<<" closed by shifts "<<move_saves<<" rescued "<<rescued<<"/"<<challenged<<" pieces "<<block_oracle<<"/"<<block_faces<<"/"<<block_lifts<<"/"<<block_proposals<<" triangular "<<triangular_individual<<"/"<<triangular_supports<<" curves "<<curve_lo<<"/"<<curve_hi<<"/"<<curve_short<<"/"<<curve_mix<<" endpoint_dual "<<ep_tables<<"/"<<ep_pivots<<"/"<<ep_cuts<<"/"<<ep_success<<"/"<<ep_added<<"/"<<ep_contacts<<"/"<<ep_recovered<<" paths "<<local_programs<<"/"<<local_rules<<"/"<<local_bounds<<"/"<<local_prices<<" angles "<<arcs_priced<<"/"<<arcs_tested<<" chords "<<chord_rows<<" thresholds "<<shifted_contacts<<" displaced "<<boosted<<" tree rows "<<tree_rows<<" orientations "<<permutations.size()+1<<" mirrored "<<mirrored<<" recovered "<<recovered<<" tested "<<tested<<" partial "<<missing_link<<"/"<<cone_pairs<<" feet "<<feet_tested<<"/"<<forced_gaps<<" arm_delta "<<arm_extra<<"/"<<arm_diffs<<"/"<<arm_returns<<" common_delta "<<tie_height_rows<<"/"<<tie_reverse<<"/"<<tie_height_gains<<" return_delta "<<delta_rows<<"/"<<delta_prices<<"/"<<delta_trials<<" foot_direction "<<pc_tries<<"/"<<pc_adds<<"/"<<pc_strict<<" gap_comparison "<<hg_planes<<"/"<<hg_calls<<"/"<<hg_reject<<"/"<<hg_bridges<<"/"<<hg_strong<<"/"<<hg_giveup<<" cross_strip "<<cs_added<<"/"<<cs_bridge<<"/"<<cs_less<<"/"<<cs_skipped<<"/"<<cs_checks<<" bridges "<<polygons<<"/"<<middle_tested<<"/"<<middle_live<<"/"<<long_steps<<" fixed "<<rigid_count<<"/"<<rigid_tests<<" link "<<foot_proposals<<"/"<<foot_viable<<" shared_edge "<<forced_pairs<<"/"<<count_incidence<<"/"<<link_lengths<<"/"<<link_rows<<"/"<<link_candidates<<" gaps "<<cross_saves<<"/"<<cross_seen<<"/"<<cross_full<<"/"<<cross_pivots<<"/"<<cross_gaps<<"/"<<cross_dirs<<"/"<<cross_narrow<<"/"<<cross_cones<<" cluster "<<skip_groups<<"/"<<known_groups<<"/"<<cap_groups<<"/"<<early_groups<<"/"<<pivots_seen<<" tilted "<<tilt_direct<<"/"<<tilt_cross<<"/"<<tilt_totals<<"/"<<tilt_tries<<" quiet "<<bypassed<<"/"<<compared<<" matched "<<matched_support<<"/"<<compressed_rows<<"/"<<compressed_calls<<" outside "<<opposite_cuts<<"/"<<opposite_trim<<"/"<<opposite_pivots<<"/"<<opposite_tries<<" endpoints "<<line_cuts<<"/"<<line_joins<<"/"<<line_candidates<<"/"<<line_gaps<<"/"<<line_tests<<"/"<<line_calls<<" axis cuts "<<axis_cuts<<" strips "<<strips_total<<" seconds "<<elapsed()<<endl;
    cout<<(stop_now()?"STOPPED":countopen?"INCOMPLETE":choose_anchor?"ANCHOR_COVERED":!selection.empty()?"REGION_COVERED":"COVERED")<<endl;
}
