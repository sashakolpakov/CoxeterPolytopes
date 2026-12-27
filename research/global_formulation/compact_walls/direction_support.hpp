#pragma once
#include "joint_returns.hpp"
// Project one complete family in the current star. A band retains
// all lengths surviving the disjunction for its own spherical contacts.
// Take the union, including all bands whose price test was inconclusive.
inline long long tc10_tests=0,tc10_complete=0,tc10_viable=0,tc10_fail=0;
inline long long tc10_priced=0,tc10_raised=0,tc10_retired=0,tc10_quick=0,tc10_try=0;
inline long long tc10_cuts=0,tc10_sharp=0,tc10_asked=0;
struct ReturnSupport{
    Vec X{},f{};
    vector<Plane> caps;
    int live=0;
    // Take lower and upper support over the union of the surviving
    // spherical caps, never the intersection of different proposals.
    void record(const Vec& dual,const Vec& normal,const Plane& c){
        AXIS(j){
            X[j]=live?either(X[j],dual[j]):dual[j];
            f[j]=live?either(f[j],normal[j]):normal[j];
        }
        caps.push_back(c);++live;
    }
    // v.xi on a unit ball intersected with a cap of axis a, height h.
    // Its lower bound is h v.G.a minus the largest transverse term,
    // provided the axial term is nonnegative.
    I support(const Vec& v)const{
        I s=pos(dotI(v,matvec(G,v)));
        i64 worst=root(s).h;
        for(const auto& c:caps){
            if(!c.set())return 0;
            I w=dotI(v,c.image);
            if(w.l<=0)return 0;
            I bound=w*c.h-root(pos(s-square(w)))*c.gap;
            worst=min(worst,bound.l);
        }
        return I::exact(max<i64>(worst,0));
    }
    bool price(Data& d,const Vec& trial,const Vec& x0,const Vec& f0)const{
        if(!live){d.impossible=true;return true;}
        int before=d.size();
        AXIS(j){
            Vec e{};e[j]=1;
            if(X[j].l>x0[j].l)d.add(U[j],X[j].lo());
            if(X[j].h<x0[j].h)d.add(-U[j],-X[j].hi());
            if(f[j].l>f0[j].l)d.add(e,f[j].lo());
            if(f[j].h<f0[j].h)d.add(-e,-f[j].hi());
        }
        Vec v{};
        for(const auto& c:caps)if(c.set()){
            I t=support(c.a);
            if(t.l>0&&t.l>dotI(c.a,trial).l){d.add(c.a,t);++tc10_cuts;}
            v=v+c.a;
        }
        if(caps.size()>1&&caps.size()<=12){
            I u=support(v);
            if(u.l>0&&u.l>dotI(v,trial).l){d.add(v,u);++tc10_cuts;}
        }
        tc10_raised+=d.size()-before;
        return d.impossible||d.size()>before;
    }
    bool project(Data& d,const Vec& hint,const Vec& priorX,const Vec& priorF,
                 const TurnEnvelope& family,bool audit=false){
        assert(family.complete&&live==0);
        Data one;
        for(auto& band:family.bands){
            if(d.size()+band.rows.size()>46500)return false;
            Data test=d;test.append(band.rows);
            Vec dual{},normal{};
            Plane cap;
            if(test.exclude(nullptr,nullptr,&dual,nullptr,&normal,nullptr,&cap)){
                ++tc10_retired;continue;
            }
            if(!live)one=band.rows;
            record(dual,normal,cap);
        }
        tc10_viable+=live;
        if(live==1){d.append(one);++tc10_sharp;}
        bool changed=price(d,hint,priorX,priorF);
        if(!audit&&(changed||live==1)&&d.exclude()){++tc10_priced;return true;}
        return d.impossible;
    }
};
// Scores select one comparison to try on a partial state. All its
// contacts are reconstructed from that state. No edge or contact in a
// different state is presumed to exist. One-based indices in the logs.
inline pair<int,int> selected_edge(const vector<Wall>& ws){
    if(marked_fork()&&ray_clip&&ray_terms&&ws.size()>=2&&ws.size()<=N){
        int axes=0;
        bool tie=false;
        for(const auto& w:ws){axes|=w.mask;if((w.mask&3)==3)tie=true;}
        if(family=='B'){
            if((axes&bit(4))&&(axes&bit(3))&&(axes&1))return {4,3};
            if(tie)return {1,3};
            if(axes&bit(2))return {2,0};
        }else if(family=='F'){
            if((axes&2)&&!tie)return {1,2};
            if(tie)return {0,3};
            if(axes&1)return {0,1};
        }
        return {-1,-1};
    }
    if(n!=9||fold||!ray_clip||!ray_terms||flag_tail||!unit_cap()||cutoff<7||
       ws.size()<2||ws.size()>N)return {-1,-1};
    int axes=0,large=0;
    const Wall* first_wall=nullptr;
    const Wall* third=nullptr;
    for(const auto& w:ws){
        axes|=w.mask;
        if(w.mask&1)first_wall=&w;
        if(w.mask&bit(2))third=&w;
        if(!w.p->dotted)EACH(j,w.p->contact)large+=w.p->m[j]>=6;
    }
    if(!first_wall||!third||large>=2)return {-1,-1};
    if(family=='D'&&!side){
        if(large==1&&((first_wall->mask&2)||first_wall->p->dotted))return {1,3};
        if(!large&&first_wall->p->dotted){
            if(!third->p->dotted&&(third->mask&bit(1))&&(axes&bit(7))&&(axes&bit(8)))
                return {7,8};
            if((axes&bit(6))&&(axes&bit(7)))return {6,7};
            if(axes&bit(8))return {8,7};
        }
    }else if(family=='E'&&side==1){
        if(!first_wall->p->dotted){
            if(first_wall->p->m[0]>=9&&(axes&bit(6)))return {0,6};
            if(first_wall->p->m[0]==8&&(first_wall->mask&2))return {1,3};
            if(first_wall->p->m[0]==8&&(axes&2))return {1,2};
            if(first_wall->p->m[0]==5&&(axes&bit(8)))return {0,8};
        }
        if((axes&bit(4))&&(axes&bit(5)))return {4,5};
        if(axes&bit(3))return {3,4};
        if(first_wall->mask&2)return {1,3};
    }
    return {-1,-1};
}
inline bool directed_support(Data& d,const vector<Wall>& ws,int depth){
    if(d.size()>18000||stop_now())return false;
    auto [a,i]=selected_edge(ws);
    if(a<0)return false;
    if(depth<0){
        if(ws.size()>7||(!side&&a==6&&nodes>80&&nodes%7))return false;
        if(ws.size()>4&&nodes>90&&i!=3&&nodes%5)return false;
    }else{
        if(depth!=0&&depth!=7&&depth!=14)return false;
        if(depth==0&&ws.size()>6&&complete>60&&complete%11)return false;
        if(depth>0&&i!=3&&boxes%3)return false;
    }
    ++tc10_tests;
    int item=-1;
    for(int k=0;k<int(ws.size());++k)if(ws[k].mask&bit(a)){item=k;break;}
    if(item<0)return false;
    Star star(ws);
    Index ids{};AXIS(j)ids[j]=j;
    ids[a]=n+item;
    Shift q(star,ids);
    if(!q.valid)return false;
    for(auto& w:q.ext)if((w.v[i]/q.length[i]).h>=w.s.l||w.s.l<=0)return false;
    Vec hint{},X{},f{};
    if(d.exclude(&hint,nullptr,&X,nullptr,&f))return true;
    if(q.released>=0&&chord)q.edge=EndChord(q.rho,q.tangent,X[q.released]);
    TurnPrice step(q,i);
    ++tc10_asked;
    if(depth>=0){
        ++tc10_try;
        bool next=marked_fork()&&(depth==0||depth==7||depth==14);
        ct_stop=ct_nodes+(next?940:i==3?96:75);
        if(step.blocks(d,hint,next?1:0)){
            remember_turn(a,i);++tc10_quick;return true;
        }
        return false;
    }
    Data add;
    TurnEnvelope family(step);
    bool keep=family.apply(add,d,hint,unit_cap(),ws.size()<=3?5:3,ws.size()<=3?560:190);
    if(!family.complete){++tc10_fail;return false;}
    ++tc10_complete;
    if(keep){
        d.append(add);
        if(d.exclude(&hint)){++tc10_priced;return true;}
    }
    if(n==9&&!fold&&
       (ws.size()<=5||nodes<70||nodes%3==0)){
        JointReturns check(step);
        if(check.prune(family,d,hint,ws.size()<=5?6:3,ws.size()<=5?9:0))return true;
    }
    ReturnSupport projected;
    if(projected.project(d,hint,X,f,family))return true;
    if(tc10_complete<=6||tc10_complete==25||tc10_complete==120){
        cout<<"Directed test "<<a+1<<"/"<<i+1<<" active "<<ws.size()
            <<" live "<<projected.live<<" of "<<family.bands.size();
        for(auto& band:family.bands){
            cout<<" ["<<band.z;
            AXIS(j)if(band.beta[j].h)cout<<","<<j+1<<"="<<band.beta[j];
            cout<<"]";
        }
        cout<<endl;
    }
    return false;
}
