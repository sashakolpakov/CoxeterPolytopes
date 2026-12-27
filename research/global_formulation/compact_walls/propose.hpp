#pragma once
// The same proposal algorithm as compact_active_set.c, specializing the
// dimension and the matrix-vector product for spherical forests. No
// approximate quantities or exit codes here are used in verification.
inline int fast=0;
template<int D> int propose(const i64* rows,int m,int steps,
                            i64* weights,double limit,const i64* metric=nullptr){
    constexpr int n=D;
    constexpr double S=double(unit);
    static vector<double> storage;
    storage.resize(size_t(m)*(2*n+3));
    double* v=storage.data(),*a=v+m*n,*rhs=a+m*n,*d=rhs+m,*present=d+m;
    fill(present,present+m,0.);
    auto product=[](const double* x,const double* y,int){
        double z=0;
        for(int j=0;j<D;++j)z+=x[j]*y[j];
        return z;
    };
    struct Bond{int l,r;double val;};
    Bond edges[D*D];int count=0;
    double diag[D]{};
    if(metric){
        for(int j=0;j<D;++j){
            diag[j]=metric[D*j+j]/S;
            for(int k=0;k<j;++k)if(metric[j*D+k])
                edges[count++]={j,k,metric[D*j+k]/S};
        }
    }else for(int j=0;j<D;++j)EACH(k,graph[j]&(bit(j)-1))
        edges[count++]={j,k,G[j][k].mid()};
    for(int i=0;i<m;++i){
        const i64* row=rows+(n+1)*i;
        double *u=v+i*n,*w=a+i*n;
        for(int j=0;j<n;++j)w[j]=u[j]=row[j]/S;
        if(metric)for(int j=0;j<n;++j)w[j]*=diag[j];
        for(int k=0;k<count;++k){
            auto b=edges[k];
            w[b.l]+=b.val*u[b.r];
            w[b.r]+=b.val*u[b.l];
        }
        double ss=product(u,w,D);
        if(ss<=0){
            if(row[n]>0){weights[i]=1;return 1;}
            d[i]=0;
        }else d[i]=1/sqrt(ss);
        rhs[i]=d[i]*(row[n]/S);
        for(int j=0;j<n;++j){u[j]*=d[i];w[j]*=d[i];}
    }
    int idx[18],p=0;
    double x[18]={0},out[18],G[18][18],y[D]={0};
    int inside=0,stable=0;
    double forward[18];
    for(int it=0;it<steps+4;it++){
        if(!inside){
            int pick=-1;
            double best=1.e-13;
            for(int i=0;i<m;i++){
                if(present[i])continue;
                double h=rhs[i]-product(v+i*n,y,n);
                if(h>best){best=h;pick=i;}
            }
            if(pick<0 || p==18)break;
            idx[p]=pick;
            x[p++]=0;
            present[pick]=1;
        }
        /* Tiny diagonal shift affects only the proposal. */
        // Columns before a changed support do not need to be
        // refactored. These are still only suggestions for verify().
        for(int j=stable;j<p;j++){
            int b=idx[j];
            double t=rhs[b];
            for(int k=0;k<=j;k++){
                double z=(j==k ? 1+1.e-12 : product(a+b*n,v+idx[k]*n,n));
                for(int h=0;h<k;h++)z-=G[j][h]*G[k][h];
                if(k==j){
                    if(!(z>0))goto finish;
                    G[j][k]=sqrt(z);
                }else{
                    G[j][k]=z/G[k][k];
                    t-=G[j][k]*forward[k];
                }
            }
            forward[j]=t/G[j][j];
        }
        int leave=-1;
        double alpha=1;
        for(int j=p-1;j>=0;j--){
            out[j]=forward[j];
            for(int k=j+1;k<p;k++)out[j]-=G[k][j]*out[k];
            out[j]/=G[j][j];
            if(out[j]<0){
                double frac=x[j]/(x[j]-out[j]);
                if(frac<=alpha){alpha=frac;leave=j;}
            }
        }
        stable=fast<4?0:leave>=0?leave:p;
        if(leave>=0){
            for(int j=0;j<p;j++)x[j]=fmax(0,x[j]+alpha*(out[j]-x[j]));
            present[idx[leave]]=0;
            --p;
            idx[leave]=idx[p];
            x[leave]=x[p];
            inside=1;
        }else{
            double score=0;
            for(int k=0;k<n;k++)y[k]=0;
            for(int j=0;j<p;j++){
                x[j]=out[j];
                int i=idx[j];
                score+=x[j]*rhs[i];
                for(int k=0;k<n;k++)y[k]+=x[j]*a[i*n+k];
            }
            if(score>limit+1.e-9)break;
            inside=0;
        }
    }
finish:
    if(p){
        double top=0;
        for(int j=0;j<p;j++)top=fmax(top,x[j]*d[idx[j]]);
        if(top>0)for(int j=0;j<p;j++){
            double u=x[j]*d[idx[j]]/top;
            if(isfinite(u)&&u>0&&u<=1)weights[idx[j]]=(int64_t)(1.e14*u+.5);
        }
    }
    return 0;
}

inline void propose_prices(const i64* rows,int m,i64* weights,double limit){
    if(fast){
        switch(n){
        case 5:propose<5>(rows,m,85,weights,limit);return;
        case 6:propose<6>(rows,m,85,weights,limit);return;
        case 7:propose<7>(rows,m,85,weights,limit);return;
        case 8:propose<8>(rows,m,85,weights,limit);return;
        case 9:propose<9>(rows,m,85,weights,limit);return;
        case 10:propose<10>(rows,m,85,weights,limit);return;
        case 11:propose<11>(rows,m,85,weights,limit);return;
        case 12:propose<12>(rows,m,85,weights,limit);return;
        }
    }
    active_set(linearG.data(),rows,n,m,85,weights,limit,unit);
}
