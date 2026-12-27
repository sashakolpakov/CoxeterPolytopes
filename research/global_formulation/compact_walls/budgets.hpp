#pragma once
// Additional bounds (N^{-1} x)^T M (N^{-1} x) <= e' with N the
// matrix of old normal columns. The hint only proposes test vectors.
inline int half=0;
inline long long ellipsoid_rows=0;
struct Budget{
    Mat M{};
    I bound;
    bool price(Data& d,const Vec& a,const Vec* xi=nullptr)const{
        Vec w=matvec(M,a);
        I q=pos(dotI(w,a));
        if(!q.h)return false;
        I cost=root(pos(q*bound));
        Vec test=matvec(C,w);
        if(xi&&dotI(*xi,test).h<cost.l)return false;
        d.add(-test,-cost);++ellipsoid_rows;
        return true;
    }
};
inline vector<Budget> regions;
inline void split_budget(Data& d,int k,int tenk,bool lower){
    // Project onto the first k duals, perpendicular to old normals
    // k+1,...,n. Or use the complementary projection.
    assert(k>0&&k<=n&&tenk>0&&tenk<energy_limit);
    int tail=all^(bit(k)-1);
    Budget b;
    b.bound=fracI(lower?tenk:energy_limit-tenk,10000);
    AXIS(i){
        Vec y=matvec(res[tail].C,G[i],tail);
        AXIS(j){
            I q=dotI(y,G[j],tail);
            b.M[i][j]=lower?G[i][j]-q:q;
        }
    }
    if(lower)for(int i=0;i<k;++i)d.add(-U[i],-root(b.bound));
    else EACH(j,tail){
        Vec e{};e[j]=1;
        d.add(-e,-root(b.bound));
    }
    regions.push_back(b);
}
inline int component_caps=0;
inline void charge_block(Data& d,int S,I b){
    if(!b.l)return;
    int other=all^S;
    Vec price{};
    EACH(i,S)price[i]=roots[i];
    d.add(price,root(b));
    I bound=fracI(energy_limit,10000)-b;
    if(bound.h<=0){d.impossible=true;return;}
    if(!other)return;
    EACH(i,other)d.add(-U[i],-root(pos(bound)));
    if(countbits(other)>1){
        Budget cap;cap.bound=pos(bound);
        EACH(i,other)EACH(j,other)cap.M[i][j]=G[i][j];
        regions.push_back(cap);
    }
}
inline void charge_components(Data& d){
    if(!component_caps||!side)return;
    if((n==9||n==10)&&pure_side){
        charge_block(d,native,fracI(side==1?7730:7321,10000));
        if(side!=1)charge_block(d,all^native,fracI(90,1000));
        return;
    }
    if(!product()||!((n==7&&energy_limit>7500)||(n==8&&energy_limit>7900)))return;
    auto& blocks=res[all].parts;
    constexpr int cost[8]={0,0,90,298,309,448,560,700};
    for(size_t i=0;i<blocks.size();++i){
        int a=blocks[i],r=countbits(a);
        int floor=cost[r];
        if(pure_side&&a==native){
            if(r==5)floor=560;
            if(r==6)floor=610;
        }
        charge_block(d,a,fracI(floor,1000));
        for(size_t j=0;j<i;++j){
            int b=blocks[j],s=countbits(b);
            int v=(r==1&&s==1)?267:317;
            if(r==2&&s==2)v=357;
            if(n==7&&((r==1&&s==3)||(r==3&&s==1)))v=440;
            if(n==7&&((r==2&&s==3)||(r==3&&s==2)||
               (((r==1&&s==4)||(r==4&&s==1))&&blocks.size()<=3)))v=448;
            v=max(v,cost[r]+cost[s]);
            charge_block(d,a|b,fracI(v,1000));
        }
    }
}
// A Coxeter face cut out by D4 or Bj contains the same maximum.
// The already proved lower bound depends on the *projected* incident
// type. This is distinct from a universal bound on a whole dimension.
inline int local_floor[8]{};
struct ThroughFace{
    int active; // indices released on the face
    Mat proj{}; // columns of the projected normals, in old coordinates
    I floor;
    explicit ThroughFace(int S,int b):active(all^S),floor(fracI(b,10000)){
        EACH(i,active){
            proj[i][i]=1;
            EACH(j,S)proj[i][j]=-dotI(res[S].C[j],G[i],S);
        }
    }
    // The inverse expansion on the projected face has the original
    // duals. Every projected old height is strictly positive.
    void impose(Data& d,const Vec& X)const{
        Vec row{};
        EACH(j,active)row=row+(roots[j]*X[j].hi())*proj[j];
        d.add(row,floor);
    }
};
inline vector<ThroughFace> through;
// Two projections of one ambient displacement. For a chain of nested
// faces the removed part is bounded by the difference of their costs.
// For E7+I7 the two removed spans are perpendicular in the original
// chamber, so keep the ambient upper bound on this removed part.
inline int companion[7]{};
inline void coordinate_budget(Data& d,int S,int floor,int upper){
    assert(0<S&&S<all&&floor>0&&upper>0&&upper<10000);
    Budget budget;
    budget.bound=fracI(upper,10000);
    AXIS(i){
        Vec y=matvec(res[S].C,G[i],S);
        AXIS(j)budget.M[i][j]=dotI(y,G[j],S);
    }
    EACH(i,S){
        Vec e{};e[i]=1;
        d.add(-e,-root(budget.bound/res[S].C[i][i]));
    }
    regions.push_back(budget);
    if(pieces)extra_prices.emplace_back(budget.M,budget.bound);
    auto& f=through.emplace_back(S,floor);
    Vec X{};X.fill(I(1));f.impose(d,X);
}
inline void companion_budgets(Data& d){
    for(int k=5;k<=6;++k)if(companion[k]){
        int b=companion[k],S=0,lower=0,upper=0;
        if(fold==7){
            assert(family=='E'&&rank_main==7&&n==7&&side==0&&k==5);
            S=bit(2)|bit(3)|bit(4)|bit(6);
            lower=b-2000;
            upper=10000-b;
        }else{
            assert(2<=fold&&fold<=3&&n+fold==9&&family=='B'&&side<=1);
            assert(k<n&&n==rank_main+side);
            S=native^(bit(k-side)-1);
            lower=b;upper=energy_limit-b;
        }
        assert(lower>0&&upper>0&&b>=4480&&b<10000);
        cout<<"COMPANION FACE "<<k<<" mask "<<S<<" cost "<<b
            <<" floor "<<lower<<" cap "<<upper<<"/10000"<<endl;
        coordinate_budget(d,S,lower,upper);
    }
}
inline void start_face_budgets(Data& d){
    companion_budgets(d);
    for(int k=5;k<=7;++k)if(local_floor[k]){
        int r=rank_main,l=n-k,S=0;
        if(n==9&&family=='B'&&side<=1&&r>l){
            S=native^(bit(r-l)-1);
        }else if(l==4&&family=='D'&&side<=1&&(n==9||n==10)){
            S=native^(bit(r-l)-1);
        }else if(l==4&&family=='E'&&n==9&&
                ((r==8&&side==1)||(r==7&&(side==3||side==7)))){
            S=bit(r-5)|bit(r-4)|bit(r-3)|bit(r-1);
        }else throw invalid_argument("projected incident type not implemented");
        assert(countbits(S)==l&&local_floor[k]>0&&local_floor[k]<energy_limit);
        cout<<"INCIDENT FACE "<<k<<" mask "<<S<<" floor "<<local_floor[k]<<"/10000"<<endl;
        coordinate_budget(d,S,local_floor[k],energy_limit-local_floor[k]);
    }
}
inline void start_budgets(Data& d){
    charge_components(d);
    start_face_budgets(d);
    if(half&&family=='A'){
        int size=rank_main+1,m=size/2;
        auto w=[&](int j)->I{
            if(j<m)return 1;
            if(j==m&&(size&1))return fracI(1,2);
            return 0;
        };
        Budget b;b.bound=fracI(energy_limit,20000);
        AXIS(i)AXIS(j){
            if(i>=rank_main||j>=rank_main)b.M[i][j]=G[i][j]/2;
            else if(i==j)b.M[i][j]=(w(i)+w(i+1))/2;
            else if(abs(i-j)==1)b.M[i][j]=-w(max(i,j))/2;
        }
        for(int i=0;i<m;++i){
            d.add(-U[i],-root(b.bound*fracI(size,size-i-1)));
        }
        regions.push_back(b);
    }
    for(auto& cut:region)if(cut.tag=='T')split_budget(d,cut.i+1,cut.value,cut.side);
    for(auto& b:regions)AXIS(i){
        b.price(d,U[i]);
        Vec e{};e[i]=1;
        b.price(d,e);
        b.price(d,-e);
    }
}
inline bool separate_budgets(Data& d){
    CostMeter clocked(CostMeter::parts);
    if(regions.empty())return true;
    for(int i=0;i<cap_rounds;++i){
        Vec xi;
        if(d.exclude(&xi))return false;
        Vec a=matvec(C,xi);
        bool changed=false;
        for(auto& b:regions)changed|=b.price(d,a,&xi);
        if(!changed)break;
    }
    return true;
}
