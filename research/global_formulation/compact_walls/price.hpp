#pragma once
#include "metric.hpp"
#include "meter.hpp"
extern "C" int active_set(const int64_t*,const int64_t*,int,int,int,int64_t*,double,int64_t);
inline array<i64,N*N> linearG{};
#include "propose.hpp"
#include "block_price.hpp"
inline int relay=0,normal_caps=0;
inline long long bypassed=0,compared=0;
inline long long matched_support=0,compressed_rows=0,compressed_calls=0;
inline long long reused_prices=0,borrowed=0,borrow_attempts=0;
inline long long normal_rows=0;
inline long long relay_rows=0;
inline int thin=0,cap_rounds=3;
inline int height_per_mille=550,energy_limit=10000;
inline uint64_t checks=0, accepted=0, recovered=0;
inline void setup_prices(){
    AXIS(i)AXIS(j)linearG[i*n+j]=(G[i][j].l+G[i][j].h)/2;
}
// A single interval-certified supporting plane valid on one alternative.
// The normal and its Gram product are normalized in the old basis.
struct Plane{
    Vec a{},image{};
    I h,gap;
    bool set()const{return h.l>0;}
    bool disjoint(const Plane& b)const{
        if(!set()||!b.set())return false;
        // Embed every x in the sphere of squared radius e by an extra
        // coordinate. Compare the two angular radii on that sphere.
        I e=fracI(energy_limit,10000);
        return (e*dotI(a,b.image)).h<(h*b.h-gap*b.gap).l;
    }
};
struct Data{
    vector<i64> rows;
    bool impossible=false;
    // A.xi>=b in old normal coordinates. Each xi is strictly positive.
    void add(const Vec& A,I b){
        bool any=false;
        AXIS(i)any|=A[i].h>0;
        if(!any && b.l>0){impossible=true;return;}
        if(b.l<=0){
            bool neg=false;AXIS(i)neg|=A[i].h<0;
            if(!neg)return;
        }
        AXIS(i)rows.push_back(A[i].h);
        rows.push_back(b.l);
    }
    void basics(bool cap){
        AXIS(i){
            Vec e{};e[i]=1;
            AXIS(j)rows.push_back(e[j].h);
            rows.push_back(0);
            if(cap)add(-e,-fracI(height_per_mille,1000));
        }
    }
    void append(const Data& b){
        rows.insert(rows.end(),b.rows.begin(),b.rows.end());
        impossible|=b.impossible;
    }
    int size()const{return int(rows.size()/(n+1));}
    // Temporary subset for pricing individual alternatives. The hint
    // selects rows only. No exclusion uses a modified inequality.
    Data shortlist(const Vec& hint)const{
        CostMeter clocked(CostMeter::pack);
        if(!thin||size()<=thin||impossible)return *this;
        vector<pair<double,int>> costs;
        int stride=n+1;
        for(int i=0;i<size();++i){
            const i64* a=rows.data()+i*stride;
            double slack=-a[n],sq=0;
            AXIS(j){
                slack+=a[j]*hint[j].mid();
                sq+=double(a[j])*a[j];
                EACH(k,graph[j]&(bit(j)-1))sq+=2.*a[j]*a[k]*G[j][k].mid();
            }
            costs.emplace_back(slack/sqrt(max(sq,1.)),i);
        }
        if(fast>=2&&costs.size()>size_t(3*thin)){
            auto end=costs.begin()+3*thin;
            nth_element(costs.begin(),end,costs.end());
            costs.resize(3*thin);
        }
        sort(costs.begin(),costs.end());
        Data out;
        out.rows.reserve(thin*stride);
        for(auto [_,i]:costs){
            auto p=rows.begin()+i*stride;
            bool copy=false;
            for(int j=0;j<out.size();++j)
                if(equal(p,p+stride,out.rows.begin()+j*stride)){copy=true;break;}
            if(copy)continue;
            out.rows.insert(out.rows.end(),p,p+stride);
            if(out.size()>=thin)break;
        }
        return out;
    }
    bool verify(const vector<i64>& wt)const{
        // Signed sums have absolute value <= 50000*10^14*2^62 < 2^125.
        array<i128,N+1> a{};
        for(int i=0;i<size();++i)if(wt[i]){
            assert(wt[i]>0&&wt[i]<=100000000000000LL);
            for(int j=0;j<=n;++j)a[j]+=i128(wt[i])*rows[i*(n+1)+j];
        }
        if(a[n]<=0)return false;
        i128 top=0;
        for(int i=0;i<=n;++i)top=max({top,a[i],-a[i]});
        int bits=0;
        while(top>=(i128(1)<<40)){top>>=1;++bits;}
        AXIS(i)a[i]=-((-a[i])>>bits);
        a[n]>>=bits;
        if(a[n]<=0)return false;
        i128 v=0;
        AXIS(i){
            v+=a[i]*a[i]*unit;
            EACH(j,graph[i]&(bit(i)-1)){
                i128 t=2*a[i]*a[j];
                v+=t*(t<0?G[i][j].l:G[i][j].h);
            }
        }
        i128 bound=a[n]*a[n]*unit;
        if(energy_limit!=10000)
            bound=(bound/energy_limit)*10000+(bound%energy_limit)*10000/energy_limit;
        if(v<=bound)return true;
        if(!extra_prices.empty()&&check_blocks(a,energy_limit))return true;
        // Increasing an old coefficient is allowed. Cancel any negative
        // coordinate with a nonnegative amount of the corresponding old row.
        for(int sweep=0;sweep<5;++sweep){
            bool moved=false;
            AXIS(i){
                i128 h=a[i]*unit;
                EACH(j,graph[i])h+=a[j]*(a[j]<0?G[i][j].l:G[i][j].h);
                if(h>=0)continue;
                i128 extra=-h/unit;
                if(extra<=0||extra>(i128(1)<<42))continue;
                if(a[i]+extra>(i128(1)<<42))continue;
                v+=extra*(2*h+extra*unit);
                if(v<=bound)return true;
                a[i]+=extra;moved=true;
            }
            if(!moved)break;
        }
        return false;
    }
    // Coordinate ascent fallback when the small active set stalls.
    bool improve(vector<i64>& wt)const{
        int m=size();
        array<double,N> v{},y{};
        double rhs=0;
        for(int i=0;i<m;++i)if(wt[i]){
            const i64* a=rows.data()+i*(n+1);
            AXIS(j)v[j]+=wt[i]*(double(a[j])/unit);
            rhs+=wt[i]*(double(a[n])/unit);
        }
        double q=0;
        AXIS(i)AXIS(j)y[i]+=v[j]*G[i][j].mid();
        AXIS(i)q+=v[i]*y[i];
        if(!(q>0&&rhs>0))return false;
        double scale=rhs/q;
        AXIS(i)y[i]*=scale;
        auto bad=[&](int i){
            const i64* a=rows.data()+i*(n+1);
            double d=a[n];AXIS(j)d-=a[j]*y[j];
            return d/unit;
        };
        double maxerr=0;
        for(int i=0;i<m;++i)maxerr=max(maxerr,bad(i));
        if(maxerr<1.e-8)return false;
        vector<double> mult(m),inv(m);
        for(int i=0;i<m;++i){
            const i64* a=rows.data()+i*(n+1);
            mult[i]=wt[i]*scale;
            double length=0;
            AXIS(j)AXIS(k)length+=double(a[j])*a[k]*G[j][k].mid();
            if(length>0)inv[i]=double(unit)*unit/length;
        }
        for(int sweep=0;sweep<50;++sweep){
            double best=1.e-16,coef=0;
            int row=-1;
            for(int i=0;i<m;++i)if(inv[i]>0){
                double cost=bad(i),inc=max(-mult[i],cost*inv[i]);
                double gain=inc*(2*cost-inc/inv[i]);
                if(gain>best){best=gain;coef=inc;row=i;}
            }
            if(row<0)break;
            mult[row]+=coef;
            const i64* a=rows.data()+row*(n+1);
            AXIS(j)AXIS(k)y[j]+=(coef/unit)*a[k]*G[j][k].mid();
        }
        double largest=*max_element(mult.begin(),mult.end());
        if(!isfinite(largest)||!(largest>0))return false;
        for(int i=0;i<m;++i){
            double w=mult[i]/largest;
            wt[i]=(w>0&&w<=1)?i64(w*1.e14+.5):0;
        }
        return verify(wt);
    }
    // Any nonzero nonnegative combination gives a spherical cap.
    // Convert it into intervals for all X_i simultaneously. No hint
    // coordinate is used directly in a bound.
    void cap(const vector<i64>& weights,Vec& out,Vec* normals=nullptr,Plane* plane=nullptr)const{
        out.fill(I::raw(0,unit));
        array<i128,N+1> total{};
        for(int i=0;i<size();++i)if(weights[i]){
            assert(weights[i]>0&&weights[i]<=100000000000000LL);
            for(int j=0;j<=n;++j)total[j]+=i128(weights[i])*rows[i*(n+1)+j];
        }
        if(total[n]<=0)return;
        i128 top=0;
        for(int j=0;j<=n;++j)top=max({top,total[j],-total[j]});
        int bits=0;
        while(top>=(i128(1)<<40)){top>>=1;++bits;}
        Vec a{};
        AXIS(i)a[i]=I::exact(small(-((-total[i])>>bits)));
        I h=I::exact(small(total[n]>>bits));
        Vec image=matvec(G,a);
        I q=dotI(a,image);
        if(h.l<=0||q.l<unit/1000000||square(h).l>q.h)return;
        I e=fracI(energy_limit,10000);
        I r=root(q),b=(h/r).lo();
        if(b.l>unit)return;
        I cut=(b/root(e)).lo(),slack=pos(e-square(b));
        if(plane&&b.l>0&&square(b).h<=e.l){
            plane->h=b;plane->gap=root(slack).hi();
            I t=I(1)/r;
            plane->a=t*a;plane->image=t*image;
        }
        AXIS(i){
            if(normals){
                I t=image[i]/r;
                if(t.h>=-unit&&t.l<=unit){
                    t=I::raw(max(t.l,-unit),min(t.h,unit));
                    I err=root(pos(1-square(t))*slack);
                    I& w=(*normals)[i];
                    if(t.l>0)w.l=min(unit,max<i64>(0,(t*b-err).l));
                    if(t.h<=cut.l)w.h=max<i64>(w.l,min(unit,(t*b+err).h));
                }
            }
            I k=a[i]/(roots[i]*r);
            if(k.l>unit||k.h<0)continue;
            I err=root(pos(1-square(k))*slack);
            if(k.l>0)out[i].l=min(unit,max<i64>(0,(k*b-err).l));
            if(k.h<=cut.l)out[i].h=max<i64>(out[i].l,min(unit,(k*b+err).h));
        }
    }
    // Each saved row is copied verbatim and is used only for descendants.
    // The multiplier selects a row but never changes its coefficients.
    void save_support(const vector<i64>& weights,Data& out)const{
        for(int i=0;i<size();++i)if(weights[i]){
            auto it=rows.begin()+i*(n+1);
            out.rows.insert(out.rows.end(),it,it+n+1);++relay_rows;
        }
    }
    // Keep a previous successful minimization proposal (no exclusion).
    // Only its nonnegative weights are reused. No geometric decision is
    // copied. The floating test just saves an unnecessary minimization.
    bool try_active(const vector<i64>& prev,const vector<i64>& wt,vector<i64>& out)const{
        if(prev.empty()||wt.size()*size_t(n+1)!=prev.size())return false;
        int m=size();
        array<double,N+1> a{};
        int limit=min(m,int(wt.size()));
        for(int j=0;j<int(wt.size());++j)if(wt[j]){
            if(j>=limit)return false;
            const i64* row=rows.data()+j*(n+1);
            if(!equal(row,row+n+1,prev.data()+j*(n+1)))return false;
            for(int h=0;h<=n;++h)a[h]+=wt[j]*double(row[h])/unit;
        }
        array<double,N> g{};
        double norm=0;
        AXIS(i){
            AXIS(j)g[i]+=G[i][j].mid()*a[j];
            norm+=a[i]*g[i];
        }
        if(!(a[n]>0&&norm>0))return false;
        AXIS(i)g[i]*=a[n]/norm;
        for(int j=m;j-->0;){
            const i64* row=rows.data()+j*(n+1);
            double slack=-double(row[n]);
            AXIS(i)slack+=row[i]*g[i];
            if(slack<-5000.)return false;
        }
        copy_n(wt.begin(),limit,out.begin());
        ++matched_support;
        return true;
    }
    bool packed_proposal(vector<i64>& wt)const{
        int m=size();
        if(m<196||fast<8)return false;
        constexpr int slots=2048;
        array<int,slots> last{};
        vector<int> kept;
        kept.reserve(m);
        for(int i=0;i<m;++i){
            const i64* r=rows.data()+i*(n+1);
            uint64_t h=0;
            AXIS(j)h=uint64_t(r[j])+h*107u;
            h*=0x9e3779b97f4a7c15ull;
            int& pos=last[h>>(64-11)];
            if(pos){
                auto& k=kept[pos-1];
                const i64* a=rows.data()+k*(n+1);
                if(equal(r,r+n,a)){
                    if(a[n]<r[n])k=i;
                    continue;
                }
            }
            kept.push_back(i);
            pos=int(kept.size());
        }
        int count=int(kept.size());
        if(count*10>m*9)return false;
        ++compressed_calls;compressed_rows+=m-count;
        vector<i64> reduced;
        reduced.reserve(size_t(count)*(n+1));
        for(int k:kept){
            auto a=rows.data()+k*(n+1);
            reduced.insert(reduced.end(),a,a+n+1);
        }
        vector<i64> proposed(count);
        propose_prices(reduced.data(),count,proposed.data(),energy_limit/10000.);
        for(int i=0;i<count;++i)wt[kept[i]]=proposed[i];
        return true;
    }
    bool exclude(Vec* hint=nullptr,double* score=nullptr,Vec* enclosure=nullptr,Data* support=nullptr,Vec* normals=nullptr,vector<i64>* proof=nullptr,Plane* plane=nullptr)const{
        CostMeter clocked(CostMeter::price);
        if(normals)normals->fill(I::raw(0,unit));
        if(enclosure)enclosure->fill(I::raw(0,unit));
        if(impossible)return true;
        int m=size();
        if(m>50000)throw length_error("too many rows");
        if(!m)return false;
        // A nearly feasible point can suppress a price proposal. A
        // skipped proposal retains every point of the current domain.
        static array<double,N> sample{};
        static bool have_sample=false;
        bool quick=fast>=10&&m>36&&!hint&&!score&&!enclosure&&!support&&!proof;
        if(quick&&have_sample){
            ++compared;
            bool quiet=true;
            for(int j=m;j-->0;){
                auto a=rows.data()+j*(n+1);
                double slack=-double(a[n]);
                AXIS(i)slack+=a[i]*sample[i];
                if(slack<-256.){quiet=false;break;}
            }
            if(quiet){++bypassed;return false;}
        }
        vector<i64> weights(m,0);
        ++checks;
        // Floating point only proposes integer multipliers. No return status
        // or search path, including premature termination, certifies a bound.
        static vector<i64> preceding,suggestion;
        bool reuse=fast>=2&&m>50;
        // Only propose the last weights for this row count. Even an
        // exact cache-key match is never used as a proof.
        static array<vector<i64>,1536> guess;
        bool try_prior=fast>=4&&m>35&&m<int(guess.size())&&!proof;
        if(try_prior&&!guess[m].empty()){
            ++borrow_attempts;
            if(verify(guess[m])){++accepted;++borrowed;return true;}
        }
        if(reuse&&preceding==rows){
            // A previous failure to find a price cannot itself exclude
            // anything. A cap still recomputes the whole integer sum.
            weights=suggestion;
            ++reused_prices;
        }else if(fast>=6&&m>=120&&try_active(preceding,suggestion,weights)){
            // There is no exclusion. Any subsequent cap uses the current rows.
        }else{
            if(!packed_proposal(weights))propose_prices(rows.data(),m,weights.data(),energy_limit/10000.);
            if(verify(weights)){++accepted;if(try_prior)guess[m]=weights;if(proof)*proof=weights;return true;}
            if((fast<3||fast==5||fast==7||fast==9||fast==11)&&improve(weights)){++accepted;++recovered;if(proof)*proof=weights;return true;}
            if(reuse){preceding=rows;suggestion=weights;}
        }
        if(enclosure)cap(weights,*enclosure,normals,plane);
        if(support)save_support(weights,*support);
        if(hint||score||quick){
            array<double,N+1> a{};double q=0;
            for(int i=0;i<m;++i)if(weights[i])for(int j=0;j<=n;++j)
                a[j]+=double(weights[i])*rows[i*(n+1)+j]/unit;
            AXIS(i)AXIS(j)q+=a[i]*G[i][j].mid()*a[j];
            if(score)*score=q>0?a[n]*a[n]/q:0;
            if(hint||quick){
                have_sample=q>0&&a[n]>0&&a[n]*a[n]/q<energy_limit/10000.;
                AXIS(i){
                    double val=0;
                    AXIS(j)val+=G[i][j].mid()*a[j];
                    double u=q>0?val*a[n]/q:0;
                    sample[i]=u;
                    if(hint)(*hint)[i]=I::exact(i64(unit*clamp(u,-5.,5.)));
                }
            }
        }
        return false;
    }
};
inline int floor5=448,floor6=448,floor7=607,floor8=6975;
inline I radius_floor(int d){
    if(d>=9)return fracI(85,100);
    if(d==8)return fracI(floor8,10000);
    if(d==7)return fracI(floor7,1000);
    if(d==6)return fracI(floor6,1000);
    if(d>=5)return fracI(floor5,1000);
    return 0;
}
