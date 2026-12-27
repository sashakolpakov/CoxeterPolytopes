#pragma once
// Displacement in the orthogonal complement of a supported negative
// subspace. All exterior tests use actual wall products, including the
// gap below the first strictly positive contact.
inline int cross_depth=0,cross_stage=0,cross_limit=128,cross_price=0,cross_seen=0;
inline long long cross_full=0,cross_pivots=0,cross_gaps=0,cross_dirs=0,cross_narrow=0,cross_cones=0,cross_saves=0;
struct CrossSector{
    const ConePoints& c;
    Data& d;
    const Vec& hint;
    int graph[XN]{},end,available;
    int visits=0,tries=0;
    CrossSector(const ConePoints& c,Data& d,const Vec& hint):
       c(c),d(d),hint(hint),end(c.end),available(c.active&~bit(end)){
        EACH(i,available)EACH(j,available^bit(i)){
            if(c.entries[i][j].l>0)graph[i]|=bit(j);
        }
    }
    // If the unknown transverse link spans its space then its negative
    // dual cone has nonnegative pairwise products.
    struct Vector{
        int pos;
        Vec rhs,result,other,rest;
        I product;
    };
    void compare(int L,int j){
        if(d.size()>39000)return;
        int size=0;
        Index ids{};
        Mat inv{};
        Vec beta{};
        EACH(i,L^bit(j)){
            int prev=bit(size)-1;
            Vec v{};
            for(int k=0;k<size;++k)v[k]=c.entries[ids[k]][i];
            Vec t=matvec(inv,v,prev);
            I pivot=1-dotI(t,v,prev);
            if(pivot.l<unit/500)return;
            t[size]=1;
            for(int k=0;k<=size;++k)for(int l=0;l<=k;++l){
                I b=inv[k][l]+t[k]*t[l]/pivot;
                if(b.h>100*unit)return;
                inv[k][l]=inv[l][k]=b;
            }
            beta[size]=c.entries[j][i];
            if(beta[size].h>20*unit)return;
            ids[size++]=i;
        }
        int mask=bit(size)-1;
        Vec y=matvec(inv,beta,mask);
        I D=dotI(y,beta,mask)-1;
        if(D.l<unit/3000||D.h>1600*unit)return;
        Form Y=c.f[j];
        I a=1;
        EACH(i,mask){
            if(y[i].l<unit/1000||y[i].h>250*unit)return;
            a=I::exact(min(a.l,y[i].l));
            Y=Y+y[i]*c.f[ids[i]];
        }
        ++cross_pivots;
        I h=a/2,m=root(D+square(h)),r=D/m,t=h/m;
        I b=root(D);
        if(tries++>=cross_limit)return;
        I value=Y.eval(hint);
        if(cross_price&&((1+t)*value).h+unit/50<r.l)return;
        ++cross_full;
        Y.at_most(d,b);
        if(cross_price>=2||!cross_price)
            comparison(ids,mask,inv,Y,b,t,r);
        int zeros=all&available&~L;
        EACH(i,zeros)EACH(k,L)if(c.entries[i][k].h)zeros&=~bit(i);
        Vector P[XN]{};
        int count=0;
        EACH(w,c.active&~L){
            Vector& v=P[count];
            v.pos=w;
            EACH(i,mask)v.rhs[i]=c.entries[ids[i]][w];
            v.product=c.entries[j][w]+dotI(v.rhs,y,mask);
            if(v.product.l<=0||v.product.h>60*unit)continue;
            v.result=matvec(inv,v.rhs,mask);
            EACH(i,zeros)v.other[i]=c.entries[i][w];
            bool large=false;
            EACH(i,mask)large|=v.rhs[i].h>16*unit;
            EACH(i,zeros)large|=v.other[i].h>16*unit;
            if(large)continue;
            v.rest=matvec(res[zeros].C,v.other,zeros);
            I term=dotI(v.other,v.rest,zeros);
            I R0=c.entries[w][w]-dotI(v.rhs,v.result,mask)+square(v.product)/D;
            if(R0.h<unit/4&&R0.l>0&&w!=end){
                Y.at_most(d,r);++cross_narrow;return;
            }
            for(int k=0;k<count;++k){
                auto& u=P[k];
                I cost=c.entries[u.pos][w]+dotI(v.rhs,u.result,mask)+dotI(v.other,u.rest,zeros);
                if(i128(v.product.h)*u.product.h<i128(D.l)*cost.l){
                    Y.at_most(d,r);++cross_gaps;return;
                }
            }
            ++count;
            I sq=R0-term;
            if(sq.l<unit/10000)continue;
            Form f=c.f[w];
            EACH(i,mask)f=f+v.result[i]*c.f[ids[i]];
            EACH(i,zeros)f=f+v.rest[i]*c.f[i];
            // Dividing by D in a very broad box can hide the sign.
            // Omit this direction instead of making a large substitution.
            if(v.product.h>i128(D.l)*1000)continue;
            I k=t*b/root(sq);
            if(k.h>40*unit)continue;
            Form row=(1-k*v.product/D)*Y+k*f;
            if(!cross_price||row.eval(hint).h+unit/50>=r.l){
                row.at_most(d,r);++cross_dirs;
            }
        }
    }
    // A supporting inequality for the component of F orthogonal to L.
    void comparison(const Index& ids,int mask,const Mat& inv,const Form& Y,I b,I t,I r){
        double H=Y.eval(hint).mid()/b.mid();
        if(!(H>0.05&&H<2))return;
        I basis=root(fracI(10000-energy_limit,10000)).lo();
        Vec x{};
        EACH(i,mask)x[i]=c.f[ids[i]].eval(hint);
        Vec a=matvec(inv,x,mask);
        double norm=square(basis).mid();
        EACH(i,mask)norm+=a[i].mid()*x[i].mid();
        if(!(norm>1.e-7))return;
        double scale=min(1./H,.999/sqrt(norm));
        I tilt=I::exact(i64(unit*scale*basis.mid()));
        Vec v{};
        I cost=square(tilt);
        Form lower{tilt*basis,{}};
        EACH(i,mask){
            double u=scale*a[i].mid();
            if(!isfinite(u)||abs(u)>50)return;
            v[i]=I::exact(i64(unit*u));
            cost+=square(v[i]);
            EACH(k,mask&(bit(i)-1))cost-=2*v[k]*v[i]*c.entries[ids[i]][ids[k]];
            lower=lower+v[i]*c.f[ids[i]];
        }
        if(cost.h>=unit-unit/100000)return;
        I w=t/root(1-cost);
        Form row=(1-w)*Y+(b*w)*lower;
        if(!cross_price||row.eval(hint).h+unit/50>=r.l){
            row.at_most(d,r);++cross_cones;
        }
    }
    void walk(int L,int next,int free){
        if(tries>=cross_limit||++visits>5000||d.size()>39000)return;
        if(countbits(L)>=3&&(L&~all)){
            EACH(j,L)compare(L,j);
        }
        if(countbits(L)>=min(n,cross_depth))return;
        while(next){
            int pos=first(next);
            next^=bit(pos);free&=~bit(pos);
            walk(L|bit(pos),next|(graph[pos]&free),free);
            if(tries>=cross_limit||visits>5000)return;
        }
    }
    void impose(){
        EACH(i,available){
            int free=available&-bit(i+1);
            walk(bit(i),graph[i]&free,free);
            if(tries>=cross_limit||visits>5000)return;
        }
    }
};
inline bool sector_cuts(Data& d,const vector<Wall>& ws){
    if(cross_depth<3||d.size()>39000)return false;
    Vec hint{};
    if(d.exclude(&hint))return true;
    Star r(ws);ConePoints c(r,hint);
    int before=d.size();
    ++cross_seen;
    CrossSector(c,d,hint).impose();
    if(!d.impossible&&(before==d.size()||!d.exclude()))return false;
    ++cross_saves;return true;
}
