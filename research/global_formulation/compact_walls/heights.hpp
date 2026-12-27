#pragma once
// Bound propagation in X. The original rows are not replaced.
// The change xi=G diag(sqrt(Cii)) X is made with upward coefficients
// because every X is nonnegative. An inference need not be repeated.
inline int propagate=0;
inline long long propagated=0,interval_empty=0;
struct HeightRow{
    array<i64,N> c{};
    i64 rhs=0;
    bool price(Vec& X,bool& changed)const{
        i128 slack=-i128(rhs)*unit;
        AXIS(j)slack+=i128(c[j])*(c[j]>0?X[j].h:X[j].l);
        if(slack<0)return false;
        AXIS(j){
            i64 m=abs(c[j]),span=X[j].h-X[j].l;
            if(!m||i128(m)*span<=slack)continue;
            i64 width=i64(slack/m);
            if(c[j]>0)X[j].l=X[j].h-width;
            else X[j].h=X[j].l+width;
            changed=true;++propagated;
        }
        return true;
    }
};
inline bool propagate_heights(const Data& d,Vec& X){
    if(!propagate)return true;
    vector<HeightRow> rows;
    rows.reserve(d.size());
    for(int i=0;i<d.size();++i){
        const i64* a=d.rows.data()+i*(n+1);
        HeightRow r;
        r.rhs=a[n];
        bool safe=true;
        AXIS(j){
            i128 t=i128(a[j])*unit;
            EACH(k,graph[j])t+=i128(a[k])*(a[k]>0?G[j][k].h:G[j][k].l);
            t=cdiv(t,unit);
            t=cdiv(t*(t>=0?roots[j].h:roots[j].l),unit);
            if(t<=-i128(1LL<<62)||t>=i128(1LL<<62)){safe=false;break;}
            r.c[j]=i64(t);
        }
        if(safe)rows.push_back(r);
    }
    for(int t=0;t<propagate;++t){
        bool changed=false;
        for(const auto& r:rows)if(!r.price(X,changed)){
            ++interval_empty;return false;
        }
        if(!changed)break;
    }
    return true;
}
inline void impose_heights(Data& d,const Vec& X){
    AXIS(i){
        if(X[i].l>0)d.add(U[i],X[i].lo());
        if(X[i].h<unit)d.add(-U[i],-X[i].hi());
    }
}
