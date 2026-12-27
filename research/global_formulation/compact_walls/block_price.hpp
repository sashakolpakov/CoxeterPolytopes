#pragma once
// Exact support of two orthogonal blocks. T and S are upper
// bounds on the squared norms of the two parts of a price, both
// multiplied by unit. The total and visible bounds use 1/10000.
inline int pieces=0;
inline long long block_oracle=0,block_faces=0,block_lifts=0,block_proposals=0;
inline i128 ceil_sqrt_cost(i128 a){
    assert(a>=0&&a<(i128(1)<<122));
    i128 y=i128(sqrt(double(a)));
    while(y*y<a)++y;
    while(y&&(y-1)*(y-1)>=a)--y;
    return y;
}
inline bool split_support(i128 t,i128 s,i128 rhs,int total,int lo,int hi){
    if(rhs<=0||t<0||s<0||lo<0||lo>hi||hi>total||total>10000||!total)return false;
    if(t+s>=(i128(1)<<108)||rhs>(i128(1)<<32))return false;
    ++block_oracle;
    // Bound sqrt(T*x)+sqrt(S*(total-x)) for x in [lo,hi].
    // Require a strict violation even if a limit is attainable.
    int k;
    if(t*total<lo*(t+s))k=lo;
    else if(t*total>hi*(t+s))k=hi;
    else return (t+s)*total<rhs*rhs*unit*10000;
    static_assert(shift_bits==36);
    return ceil_sqrt_cost(t*k)+ceil_sqrt_cost(s*(total-k))<rhs*100*(i128(1)<<18);
}
struct BlockPrice{
    int cap;
    struct Entry{int i,j;I a,b;};
    vector<Entry> terms;
    explicit BlockPrice(const Mat& removed,I limit){
        cap=int(cdiv(i128(limit.h)*10000,unit));
        AXIS(i)for(int j=0;j<=i;++j){
            I u=removed[i][j],v=G[i][j]-u;
            if(!u.zero()||!v.zero())terms.push_back({i,j,v,u});
        }
    }
    bool reject(const array<i128,N+1>& a,int total)const{
        if(cap<0||cap>=total)return false;
        i128 t=0,s=0;
        for(auto& w:terms){
            // Actual entries of each orthogonal block are at most
            // one in absolute value. Skip a very wide interval.
            if(w.a.l< -2*unit||w.a.h>2*unit||w.b.l< -2*unit||w.b.h>2*unit)return false;
            i128 b=a[w.i]*a[w.j]*(w.i==w.j?1:2);
            t+=b*(b<0?w.a.l:w.a.h);
            s+=b*(b<0?w.b.l:w.b.h);
        }
        return split_support(t,s,a[n],total,total-cap,total);
    }
};
inline vector<BlockPrice> extra_prices;
inline bool check_blocks(array<i128,N+1> a,int total){
    i128 top=a[n];
    for(int i=0;i<n;++i)top=max({top,a[i],-a[i]});
    int bits=0;
    while(top>=(i128(1)<<32)){top>>=1;++bits;}
    for(int i=0;i<n;++i)a[i]=-((-a[i])>>bits);
    a[n]>>=bits;
    if(a[n]<=0)return false;
    for(auto& block:extra_prices)
        if(block.reject(a,total)){++block_faces;return true;}
    return false;
}
