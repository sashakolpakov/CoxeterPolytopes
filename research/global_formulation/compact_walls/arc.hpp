#pragma once
// While testing w keep the whole domain of every other unassigned axis.
// A path through that axis needs at least one compatible wall. Take
// interval hulls and lower envelopes before adding linear comparisons.
inline int reach=0;
inline long long reach_tests=0,reach_fails=0,reach_bounds=0;
struct Domains{
    int rem=0;
    array<vector<const Wall*>,N> close;
    explicit Domains(const List& pool,int mask){
        if(!reach)return;
        for(auto& w:pool)EACH(j,mask&w.mask)close[j].push_back(&w);
        EACH(j,mask)if(int(close[j].size())<=reach)rem|=bit(j);
    }
    bool restrict(Wall& w,Data& d,Vec& bounds)const{
        CostMeter clocked(CostMeter::arc);
        if(!(rem&~w.mask))return true;
        Range valid(w.y.l,w.y.h);
        int k=w.anchor;
        AXIS(i)bounds[i]=I::raw(0,unit);
        EACH(i,rem&~w.mask){
            Vec lo;lo.fill(I(1));
            i64 upper=0,sum=2*unit;
            Range paths;
            for(const Wall* v:close[i]){
                ++reach_tests;
                if(v->mask&w.mask)continue;
                Range r;
                if(w.p->dotted)r=allowed_y(w,*v);
                else if(pair_allowed(w,*v))r=valid;
                r.meet(valid);
                if(r.empty())continue;
                paths.combine(r);
                AXIS(j)lo[j].l=min(lo[j].l,v->minJ[j].l);
                upper=max(upper,v->A[i].l>v->s.h?(v->s.hi()/v->A[i].lo()).h:unit);
                i64 lower=distinct_price[k][i].l;
                // In the released polygon the axes have distinct closing
                // walls. If these two projected walls are disjoint, there
                // are at least five corners.
                if(corners){
                    int S=all^bit(k)^bit(i);
                    auto [u,t]=w.project(S);
                    auto [y,q]=v->project(S);
                    I h=pos(contact(w,*v)+dotI(w.beta,v->v-y,w.p->contact&S));
                    if(t.l>0&&q.l>0&&square(h).l>(t*q).h){
                        I K=pos(U[k][i]/roots[i]);
                        lower=max(lower,((1+K.lo())*at_five[i][k]).l);
                    }
                }
                sum=min(sum,max(lower,w.minJ[k].l+v->minJ[i].l));
            }
            valid.meet(paths);
            if(valid.empty()){++reach_fails;return false;}
            AXIS(j)bounds[j].l=max(bounds[j].l,lo[j].l);
            bounds[i].h=min(bounds[i].h,upper);
            if(sum>distinct_price[k][i].l){d.add(U[k]+U[i],I::exact(sum));++reach_bounds;}
        }
        if(valid.lo>w.y.l||valid.hi<w.y.h){
            w=Wall(*w.p,valid.iv());if(!w.possible)return false;
        }
        AXIS(j){
            auto x=bounds[j];
            if(x.l>x.h||w.minJ[j].l>x.h)return false;
            if(x.l>w.minJ[j].l){d.add(U[j],x.lo());++reach_bounds;}
            if(x.h<unit){d.add(-U[j],-x.hi());++reach_bounds;}
        }
        return true;
    }
};
