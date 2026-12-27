#pragma once
// Only integer combinations of the original endpoint rules are used.
// Pivoting chooses which multipliers to try at the current heights.
inline long long ep_recovered=0,ep_contacts=0,ep_tables=0,ep_pivots=0,ep_cuts=0,ep_success=0,ep_added=0;
template<class Rule> inline bool endpoint_price(const vector<Rule>& rules,int used,
                                               const Vec& at,Data& out){
    constexpr int cols=3*N+2;
    constexpr i64 maximum=1LL<<44;
    using Row=array<double,cols>;
    int count=int(rules.size());
    if(!used||!count||count>6000)return false;
    int m=0;
    array<int,cols> position{},column{};
    position.fill(-1);
    EACH(i,used)for(int k=3*i;k<3*i+3;++k)position[k]=m++;
    int height=count+m,constant=m+1;
    assert(constant<cols);
    static vector<Row> table;
    static vector<int> basis;
    static vector<double> scale;
    table.resize(height);
    scale.resize(count);basis.resize(height);
    ++ep_tables;
    for(int j=0;j<=m;++j)column[j]=-1-j;
    for(int i=0;i<height;++i){
        Row& a=table[i];a.fill(0.);basis[i]=i;
        if(i>=count){a[i-count]=1;a[constant]=1;continue;}
        const auto& r=rules[i];
        double b=r.rhs.h.mid(),weight=1;
        AXIS(k){
            b-=r.rhs.v[k].mid()*at[k].mid();
            weight=max(weight,abs(r.rhs.v[k].mid()));
        }
        for(int k=0;k<r.arity;++k){
            int j=position[r.v[k].j];
            if(j<0)return false;
            a[j]+=r.v[k].a.mid();weight=max(weight,abs(a[j]));
        }
        scale[i]=1/weight;
        for(int j=0;j<m;++j)a[j]*=scale[i];
        a[m]=-1;a[constant]=b*scale[i];
    }
    // The last variable is a common nonnegative slack. The initial
    // objective is minus that slack. A numerical exit has no meaning.
    Row cost{};cost[m]=1;
    for(int step=0;step<6*constant+16;++step){
        int p=-1;
        double worst=-1.e-10;
        for(int i=0;i<height;++i)if(table[i][constant]<worst){
            p=i;worst=table[i][constant];
        }
        if(p<0)break;
        Row& r=table[p];
        int q=-1;double lead=1.e100;
        for(int j=0;j<=m;++j)if(r[j]<-1.e-9){
            double ratio=max(0.,cost[j])/(-r[j]);
            if(ratio<lead-1.e-12||
               (ratio<=lead+1.e-12&&(q<0||r[j]<r[q]))){lead=ratio;q=j;}
        }
        if(q<0)break;
        ++ep_pivots;
        double v=1/r[q];r[q]=1;
        for(int j=0;j<=constant;++j)r[j]*=v;
        auto sub=[&](Row& a){
            double k=a[q];
            if(k==0)return;
            a[q]=0;
            for(int j=0;j<=constant;++j)a[j]-=k*r[j];
        };
        for(int i=0;i<height;++i)if(i!=p)sub(table[i]);
        sub(cost);swap(basis[p],column[q]);
    }
    double top=0;
    for(int j=0;j<=m;++j){
        int i=column[j];
        if(i<0||i>=count)continue;
        cost[j]*=scale[i];
        if(isfinite(cost[j]))top=max(top,cost[j]);
    }
    if(!(top>0))return false;
    // For b.y <= h-v.x and 0<=y<=1 the best lower bound needed
    // after summation is sum_j min(0,b_j). This absorbs every
    // uncancelled coefficient, including all rounding errors.
    array<i128,cols> b{};
    array<i128,N> v{};
    i128 h=0;
    for(int j=0;j<=m;++j){
        int i=column[j];
        if(i<0||i>=count||!isfinite(cost[j])||!(cost[j]>0))continue;
        i64 w=llround(maximum*(cost[j]/top));
        if(w<0||w>maximum)return false;
        const auto& row=rules[i];
        h-=i128(w)*row.rhs.h.h;
        AXIS(k)v[k]-=i128(w)*row.rhs.v[k].l;
        for(int k=0;k<row.arity;++k)b[row.v[k].j]+=i128(w)*row.v[k].a.l;
    }
    for(i128 t:b)if(t<0)h+=t;
    i128 bound=max(h,-h);
    AXIS(i)bound=max({bound,v[i],-v[i]});
    if(!bound)return false;
    i128 scale2=1;
    while(bound>=i128(unit)*1024){bound>>=1;scale2*=2;}
    Vec a{};
    AXIS(i)a[i]=I::exact(i64(cdiv(v[i],scale2)));
    I rhs=I::exact(i64(fdiv(h,scale2)));
    // This last comparison is just a choice to keep the row.
    double gap=rhs.mid();
    AXIS(i)gap-=a[i].mid()*at[i].mid();
    if(!(gap>1.e-11))return false;
    out.add(a,rhs);++ep_cuts;
    return true;
}
