#pragma once
// Necessary bounds for y=1/(mu+rho), in the original chart (before
// power-of-two normalization). Use only for a dotted axial coordinate.
struct Range {
    i64 lo=1,hi=0;
    Range()=default;
    Range(i64 a,i64 b):lo(a),hi(b){}
    bool empty()const{return lo>hi;}
    void combine(Range x){
        if(x.empty())return;
        if(empty()){*this=x;return;}
        lo=min(lo,x.lo); hi=max(hi,x.hi);
    }
    void meet(Range x){lo=max(lo,x.lo);hi=min(hi,x.hi);}
    I iv()const{return I::raw(lo,hi);}
};
inline i64 positive_root(I a,I b,I c,bool upper){
    // Positive root of a y^2 + 2 b y = c. Only roots <=1 matter.
    if(c.h<=0)return 0;
    if(upper){a=a.lo();b=b.lo();c=c.hi();}
    else{a=a.hi();b=b.hi();c=c.lo();}
    if(c.l<=0)return 0;
    if(a.h+2*b.h<=c.l)return unit;
    I den=root(square(b)+a*c)+b;
    if(upper)return den.l>0?i64(min<i128>(unit,cdiv(i128(c.h)*unit,den.l))):unit;
    return den.h>0?i64(min<i128>(unit,fdiv(i128(c.l)*unit,den.h))):0;
}
inline Range uncached_range(const Wall& a,const Wall& b,vector<Range>* pieces) {
    CostMeter clocked(CostMeter::contract);
    if(!a.possible||!b.possible||(a.mask&b.mask))return {};
    I delta=contact(a,b),product=a.z*b.z;
    if(delta.h<(cosines[3]*product).l&&separate_support(a,b))return {};
    if(!spectrum(delta,product))return {};
    if(!a.p->dotted)return {a.y.l,a.y.h};
    int i=a.anchor;
    I P=b.v[i],R=C[i][i]*b.s2-square(P);
    if(R.h<=0)return {};
    I L=dotI(a.p->residual,b.beta,b.p->contact);
    I H=b.s2*pos(1-a.p->q);
    Range out;
    int start=separate_support(a,b)?3:2;
    int allow=permitted_links(a,b);
    for(int m=cutoff+1;m>=start;--m){
        if(!within(a.anchor,b.anchor,m))continue;
        if(m==2&&!(allow&1))continue;
        if(m==3&&!(allow&2))continue;
        if(m>=4&&m<=6&&!(allow&bit(m-2)))continue;
        if(flag_tail&&m>3&&m<=cutoff)continue;
        I g=flag_tail&&m>cutoff?I(1):cosines[m],goal=g*product;
        if(goal.l>delta.h)continue;
        if(m<=cutoff&&goal.h<delta.l)break;
        I W=L+g*b.z;
        I A=H+square(W),B=P*W;
        i64 h=min(a.y.h,positive_root(A,B,R,true));
        if(h<a.y.l)continue;
        i64 l=m==cutoff+1?a.y.l:max(a.y.l,positive_root(A,B,R,false));
        if(h<l)continue;
        Range k(l,h);out.combine(k);
        if(pieces){
            if(!pieces->empty()&&pieces->back().hi>=l)pieces->back().combine(k);
            else pieces->push_back(k);
        }
    }
    // The same time equation on the lifted contact spectrum. Use
    // a single hull here so an existing piece list stays ordered.
    if(!out.empty()&&fold&&fold!=7&&lift_depth>=3&&(a.kinds!=1||b.kinds!=1)){
        Range common;
        EACH(r,a.kinds)EACH(t,b.kinds){
            for(int m=2;m<=cutoff+1;++m){
                I g=(cos_label(m)+correction[r][t])/norm_factor[r][t];
                if((g*product).l>delta.h)break;
                if(m<=cutoff&&(g*product).h<delta.l)continue;
                I V=L+g*b.z;
                I A=H+square(V),B=P*V;
                i64 high=min(out.hi,positive_root(A,B,R,true));
                if(high<out.lo)continue;
                i64 low=m>cutoff?out.lo:max(out.lo,positive_root(A,B,R,false));
                common.combine({low,high});
            }
        }
        if(common.empty()||common.lo>out.lo||common.hi<out.hi){
            ++ambient_pairs;out.meet(common);
            if(pieces){
                Range selected;
                for(auto& r:*pieces){r.meet(out);selected.combine(r);}
                erase_if(*pieces,[](const Range& r){return r.empty();});
                out=selected;
            }
        }
    }
    return out;
}
// Cache only complete one-interval queries on two fixed profiles.
inline long long range_queries=0,range_hits=0;
inline Range allowed_y(const Wall& a,const Wall& b,vector<Range>* pieces=nullptr){
    if(memo<4||pieces||!a.possible||!b.possible||restricted(a.anchor,b.anchor))
        return uncached_range(a,b,pieces);
    struct StoredRange{
        WallKey left,right;
        Range value;
    };
    constexpr int length=65536;
    static vector<StoredRange> table(length);
    WallKey x(a),y(b);
    StoredRange& e=table[(x.mix()+31*y.mix())&(length-1)];
    ++range_queries;
    if(e.left==x&&e.right==y){++range_hits;return e.value;}
    e.left=x;e.right=y;
    return e.value=uncached_range(a,b,nullptr);
}
#include "fan.hpp"
inline int contraction_rounds=4;
inline bool contract(vector<Wall>& ws){
    if(!fan_contract(ws))return false;
    for(int it=0;it<contraction_rounds;++it){
        bool change=false;
        for(size_t i=0;i<ws.size();++i){
            Wall& a=ws[i];
            if(!a.possible)return false;
            if(!a.p->dotted)continue;
            Range r(a.y.l,a.y.h);
            for(size_t j=0;j<ws.size();++j)if(i!=j){
                r.meet(allowed_y(a,ws[j]));
                if(r.empty())return false;
            }
            if(a.y.l!=r.lo||a.y.h!=r.hi){
                a=Wall(*a.p,r.iv());if(!a.possible)return false;
                change=true;
            }
        }
        if(!change)break;
    }
    for(size_t i=0;i<ws.size();++i)for(size_t j=0;j<i;++j)
        if(!pair_allowed(ws[i],ws[j]))return false;
    return true;
}
