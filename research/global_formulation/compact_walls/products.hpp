#pragma once
// Separate the lower energy inequality by nonnegative products of
// proven linear slacks. A square of any affine functional is also
// allowed. No lifted variable or floating status survives in the row.
inline int multiply=0,multiply_stage=4,multiply_period=1;
inline long long mul_calls=0,mul_pivots=0,mul_paid=0,mul_terms=0,mul_psd=0,mul_seen=0;
struct ProductUpper{
    static constexpr int D=N*(N+1)/2;
    using Row=array<double,D>;
    using V=array<double,N>;
    static int idx(int i,int j){return i*(i+1)/2+j;}
    struct Rule{
        Vec a{};
        I b;
        V v{};
        double cost;
    };
    struct Pair{int i,j;};
    const Mat& metric;
    const Vec& at;
    const Vec& f;
    int d=n*(n+1)/2;
    V x{};
    vector<Rule> lines;
    int count=0;
    // In the numerical proposal a column is -a_i a_j as a quadratic form.
    // Every weight is checked afresh against the stored linear rules.
    array<Row,D> inverse;
    array<Pair,D> basis;
    Row weight{};
    explicit ProductUpper(const Vec& at,const Vec& f,const Mat& M=C):metric(M),at(at),f(f){
        AXIS(i)x[i]=at[i].mid();
        lines.reserve(8*n);
    }
    void insert(Vec a,I b,bool is_square=false){
        Rule r;
        i64 scale=absI(b).h;
        AXIS(i)scale=max(scale,absI(a[i]).h);
        int k=1;
        while(scale>i128(k)*unit&&k<(1<<23))k*=2;
        if(scale>i128(k)*unit)throw overflow_error("slack range");
        r.b=(b/k).lo();
        double h=-r.b.mid();
        AXIS(i){
            r.a[i]=(a[i]/k).hi();
            r.v[i]=r.a[i].mid();
            h+=r.v[i]*x[i];
        }
        r.cost=is_square?0:max(0.,h);
        lines.push_back(r);
    }
    void prepare(const Data& rows,const Vec& X){
        AXIS(i){
            Vec a{};a[i]=1;
            insert(a,f[i].lo());insert(-a,-f[i].hi());
        }
        AXIS(i){
            insert(U[i],X[i].lo());insert(-U[i],-X[i].hi());
        }
        Data sub=rows.shortlist(at);
        for(int j=0;j<sub.size()&&int(lines.size())<6*n+6;++j){
            auto p=sub.rows.data()+j*(n+1);
            Vec a{};
            AXIS(i)a[i]=I::exact(p[i]);
            insert(a,I::exact(p[n]));
        }
        count=lines.size();
        AXIS(i)for(int j=0;j<=i;++j){
            int r=idx(i,j);
            fill_n(inverse[r].begin(),d,0.);
            inverse[r][r]=1;
            weight[r]=max(0.,metric[i][j].mid())*(i==j?1:2);
            Pair p{2*i,2*j+1},q{2*i+1,2*j};
            basis[r]=price(p)<price(q)?p:q;
        }
    }
    double price(Pair k)const{return lines[k.i].cost*lines[k.j].cost;}
    // Test the square of a direction chosen from a tentative covariance.
    // The trial vector only specifies coefficients of an algebraic square.
    bool negative(const array<V,N>& A,V& y)const{
        double high=0,best=1.e-12;
        int anchor=-1;
        AXIS(i){
            double s=0;
            AXIS(j)s+=abs(A[i][j]);
            high=max(s,high);
            if(s-A[i][i]>best){anchor=i;best=s-A[i][i];}
        }
        if(anchor<0||!isfinite(high)||high>1.e8)return false;
        AXIS(i)y[i]=(i==anchor?1.:0.);
        for(int k=0;k<9;++k){
            V z{};double size=0;
            AXIS(i){
                z[i]=high*y[i];
                AXIS(j)z[i]-=A[i][j]*y[j];
                size=max(size,abs(z[i]));
            }
            if(!(size>1.e-13&&isfinite(size)))return false;
            AXIS(i)y[i]=z[i]/size;
        }
        double h=0;
        AXIS(i)AXIS(j)h+=A[i][j]*y[i]*y[j];
        return h<-1.e-9;
    }
    double bound()const{
        double v=0;
        for(int k=0;k<d;++k)v+=weight[k]*price(basis[k]);
        return v;
    }
    void fit(double stop){
        ++mul_calls;
        for(int rep=0;rep<d*multiply+8;++rep){
            Row dual{};
            for(int i=0;i<d;++i){
                double c=price(basis[i]);
                for(int j=0;j<d;++j)dual[j]+=c*inverse[i][j];
            }
            array<V,N> A{};
            AXIS(i)for(int j=0;j<=i;++j)A[i][j]=A[j][i]=dual[idx(i,j)];
            Pair offer{-1,-1};double gain=-1.e-9;
            for(int i=0;i<count;++i){
                V w{};
                AXIS(j)AXIS(k)w[j]+=A[j][k]*lines[i].v[k];
                for(int k=0;k<=i;++k){
                    double s=price({i,k});
                    AXIS(j)s+=w[j]*lines[k].v[j];
                    if(s<gain){gain=s;offer={i,k};}
                }
            }
            if(multiply>=2&&(offer.i<0||rep%7==3)){
                V a{};
                if(negative(A,a)){
                    Vec v{};
                    AXIS(i)v[i]=I::exact(llround(clamp(a[i],-1.,1.)*unit));
                    int k=lines.size();
                    insert(v,dotI(v,at),true);
                    offer={k,k};++mul_psd;
                }
            }
            if(offer.i<0)break;
            const V& u=lines[offer.i].v;
            const V& v=lines[offer.j].v;
            Row column{},step{};
            AXIS(i)for(int j=0;j<=i;++j)
                column[idx(i,j)]=-u[i]*v[j]-(j<i?u[j]*v[i]:0.);
            double value=1.e12;int p=-1;
            for(int i=0;i<d;++i){
                for(int j=0;j<d;++j)step[i]+=inverse[i][j]*column[j];
                if(step[i]>1.e-9&&weight[i]<value*step[i]){
                    value=max(0.,weight[i])/step[i];p=i;
                }
            }
            if(p<0||!isfinite(value))break;
            ++mul_pivots;
            double inv=1/step[p];
            for(int j=0;j<d;++j)inverse[p][j]*=inv;
            basis[p]=offer;weight[p]=value;
            for(int i=0;i<d;++i)if(i!=p&&step[i]!=0.){
                weight[i]=max(0.,weight[i]-step[i]*value);
                for(int j=0;j<d;++j)inverse[i][j]-=step[i]*inverse[p][j];
            }
            if(rep>2&&stop>0&&bound()<stop)break;
        }
    }
    bool impose(Data& rows,I floor,bool force=false)const{
        // No test of a numerical residual. Enclose all of the remaining
        // quadratic coefficients with the original coordinate bounds.
        Vec L{};
        I cost=0;
        Mat R{};
        AXIS(i)for(int j=0;j<=i;++j)R[i][j]=(i==j?1:2)*metric[i][j];
        for(int k=0;k<d;++k){
            if(!isfinite(weight[k])||!(weight[k]>0))continue;
            I w=I::exact(llround(min(512.,weight[k])*unit));
            if(!w.l)continue;
            const auto& a=lines[basis[k].i];
            const auto& b=lines[basis[k].j];
            cost+=w*a.b*b.b;
            AXIS(i){
                L[i]-=w*(a.b*b.a[i]+b.b*a.a[i]);
                R[i][i]+=w*a.a[i]*b.a[i];
                for(int j=0;j<i;++j)R[i][j]+=w*(a.a[i]*b.a[j]+a.a[j]*b.a[i]);
            }
            ++mul_terms;
        }
        AXIS(i)for(int j=0;j<=i;++j){
            // f_i f_j is nonnegative. For positive coefficients take
            // either upper secant and for negative ones either lower.
            I w=R[i][j].hi();
            if(w.zero())continue;
            I a=f[i].lo(),b=f[j].hi();
            I g=f[i].hi(),h=f[j].lo();
            if(w.l<0)swap(b,h);
            double y=a.mid()*x[j]+b.mid()*(x[i]-a.mid());
            double z=g.mid()*x[j]+h.mid()*(x[i]-g.mid());
            if(w.mid()*(y-z)>0){a=g;b=h;}
            L[i]+=w*b;L[j]+=w*a;cost-=w*a*b;
        }
        if(!force&&(cost+dotI(L,at)).l>=floor.h)return false;
        rows.add(L,floor-cost);++mul_paid;
        return true;
    }
};
inline void product_rows(Data& d,const Vec& X,const Vec& f,const Vec& at,int size){
    if(!multiply||!prior||d.impossible||size<multiply_stage||++mul_seen%multiply_period)return;
    AXIS(i)if(f[i].l<0||f[i].h>unit||X[i].l<0||X[i].h>unit||
               at[i].l<0||at[i].h>unit||C[i][i].h>300*unit)return;
    I b=fracI(prior,10000),q=dotI(at,matvec(C,at));
    if(q.l>=b.h||q.h<b.l-unit/4)return;
    ProductUpper cut(at,f);
    cut.prepare(d,X);cut.fit(.94*(b-q).mid());
    if(cut.bound()<(b-q).mid()+1.e-7||multiply>=3)cut.impose(d,b);
}
