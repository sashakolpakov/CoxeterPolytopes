#pragma once
#include "gale_price.hpp"
// Any ray in the cone of the old unit duals. Only selected closing
// walls need their own rows. Every other wall satisfies the same
// coordinatewise upper bounds by acuteness at the far endpoints.
inline int ray_terms=0,ray_shift=0,ray_period=1;
inline long long ry_orig=0,ry_next=0,ry_terms=0,ry_keep=0,ry_checked=0,ry_offers=0;
inline int ray_clip=0;
inline long long ry_credits=0,ry_lower=0,ry_cones=0;
struct RayPrice{
    static constexpr int M=4;
    struct Choice{
        int m=0,id[M]{};
        double weight[M]{},gain=-1.e90;
    };
    int mask=0,bad=0,unfixed=0;
    Mat b{},apart{},metric{};
    Vec ceiling{};
    double B[N+1][N]{},G0[N][N]{},Y[N]{},height=1;
    array<Choice,N> top{};
    bool span_prices=false;
    array<Choice,N> extra{};
    bool complete_chart=false;
    int retained_mark=-1;
    const Vec* height_box=nullptr;
    vector<Choice> later;
    static void upper(I& a,I c){if(c.h>a.h)a=c.hi();}
    // An assigned wall can occur for more than one axis. If the
    // axis is undecided use a bound over the complete surviving pool.
    void witness(int axes,I s,const Vec& A){
        mask|=axes;
        if(s.l<unit/1024||s.h>64*unit){bad|=axes;return;}
        EACH(i,axes){
            if(A[i].l<=0||A[i].h>64*unit){bad|=bit(i);continue;}
            upper(ceiling[i],s.hi()/A[i].lo());
            AXIS(j){
                if(A[j].h>64*unit){bad|=bit(i);continue;}
                upper(axes&bit(j)?b[i][j]:apart[i][j],pos(A[j].hi())/s.lo());
            }
        }
    }
    // Separate the last row using acuteness of the first wall
    // with an already assigned opposite. Only exact lower slopes
    // enter the certificate.
    struct Assigned {int axes;I s;Vec A;I z;};
    vector<Assigned> assigned;
    struct Discount{
        int i,j;
        I x,y;
    };
    vector<Discount> cuts;
    void remember(int axes,I s,const Vec& A,I z=0){
        if(ray_clip&&axes)assigned.push_back({axes,s,A,z});
    }
    void discount(){
        for(auto& w:assigned)EACH(i,mask&w.axes)EACH(j,mask^bit(i)){
            I k=metric[i][j],z=w.s*pos(1-square(k));
            if(z.l<=unit/512)continue;
            I x=pos((w.A[i]-k*w.A[j]).lo()/z.hi()).lo();
            I y=pos((w.A[j]-k*w.A[i]).lo()/z.hi()).lo();
            if(min(x.l,y.l)<=unit/8192)continue;
            I gain=(ceiling[i]*x+ceiling[j]*y-1).lo();
            if(gain.l<=0)continue;
            I u=(gain/x).lo(),v=(gain/y).lo();
            // Use the endpoint prices only up to their original
            // ceiling, even if a larger reduction were available.
            u=I::exact(min(u.l,ceiling[i].l));
            v=I::exact(min(v.l,ceiling[j].l));
            if(min(u.l,v.l)<=0)continue;
            cuts.push_back({i,j,u,v});
            ++ry_credits;
        }
    }
    I unseen(const Vec& v,int on)const{
        I upper=dotI(v,ceiling,on).hi();
        if(cuts.empty())return upper;
        i64 best=0;
        for(auto& p:cuts)if(on&bit(p.i))if(on&bit(p.j)){
            i64 delta=min((p.x*v[p.i]).l,(p.y*v[p.j]).l);
            if(delta>best)best=delta;
        }
        if(best>0)++ry_lower;
        return I::exact(max<i64>(0,upper.h-best));
    }
    // Repeat just the pairs, once for each of the two new
    // coefficients, always scoring with the actual discount.
    void improve(bool audit){
        for(auto& p:cuts){
            int i=p.i,j=p.j;
            int id[M]={i,j};
            double x=B[n][i],y=B[n][j],u=p.x.mid(),v=p.y.mid();
            B[n][i]=x-u;choose(2,id,audit);B[n][i]=x;
            B[n][j]=y-v;choose(2,id,audit);B[n][j]=y;
            ++ry_cones;
        }
    }
    void init(const Vec* X=nullptr){
        mask&=~bad;
        EACH(i,mask){
            if(!(unfixed&bit(i))&&ceiling[i].h>unit)ceiling[i]=1;
            if(X&&(*X)[i].h>=0&&(*X)[i].h<unit){
                I x=(*X)[i].hi();
                I v=(2*x/(1+square(x))).hi();
                if(v.h<ceiling[i].h)ceiling[i]=v;
            }
        }
        EACH(i,mask){
            B[n][i]=ceiling[i].mid();
            EACH(j,mask){
                upper(b[i][j],I::exact(min(apart[i][j].h,ceiling[j].h)));
                B[i][j]=b[i][j].mid();G0[i][j]=metric[i][j].mid();
            }
        }
    }
    // Fix the active coordinates. At a trial vertex of the bounded
    // polytope of coefficients, m of its m+1 rows are tight. Their
    // differences only suggest the proportions to be tested.
    void choose(int m,int* id,bool audit){
        double A[M+1][M]{};
        for(int l=0;l<m;++l){
            int i=id[l];
            for(int j=0;j<m;++j)A[l][j]=B[i][id[j]];
            A[m][l]=B[n][i];
        }
        auto wedge=[](const double* u,const double* v,int i,int j){return u[i]*v[j]-u[j]*v[i];};
        auto det=[&](const double* u,const double* v,const double* w,int i,int j,int k){
            return u[i]*wedge(v,w,j,k)-u[j]*wedge(v,w,i,k)+u[k]*wedge(v,w,i,j);
        };
        for(int omit=0;omit<=m;++omit){
            int src=(omit==m?m-1:m),r=0;
            double D[M-1][M]{},z[M]{};
            for(int l=0;l<=m;++l)if(l!=src&&l!=omit){
                for(int j=0;j<m;++j)D[r][j]=A[l][j]-A[src][j];
                ++r;
            }
            if(m==2){
                z[0]=D[0][1];z[1]=-D[0][0];
            }else if(m==3){
                for(int l=0;l<3;++l)z[l]=wedge(D[0],D[1],(l+1)%3,(l+2)%3);
            }else{
                for(int l=0;l<4;++l)
                    z[l]=(l%2?-1:1)*det(D[0],D[1],D[2],(l+1)%4,(l+2)%4,(l+3)%4);
            }
            double total=0;
            for(int j=0;j<m;++j)total+=z[j];
            if(!isfinite(total)||abs(total)<1.e-10)continue;
            bool valid=true;double y=0,area=0,lift=0;
            for(int j=0;j<m;++j){
                double v=z[j]/total;
                if(!(v>.00005&&v<1.)){valid=false;break;}
                z[j]=v;y+=Y[id[j]]*v;
            }
            if(!valid)continue;
            for(int j=0;j<m;++j){
                double s=0;
                for(int k=0;k<m;++k){
                    area+=G0[id[j]][id[k]]*z[j]*z[k];s+=A[j][k]*z[k];
                }
                lift=max(lift,s);
            }
            double other=0;
            if(!cuts.empty()){
                double discount=0,x[N]{};
                for(int j=0;j<m;++j){
                    other+=ceiling[id[j]].mid()*z[j];
                    x[id[j]]=z[j];
                }
                for(auto& p:cuts)discount=max(discount,min(p.x.mid()*x[p.i],p.y.mid()*x[p.j]));
                other-=discount;
            }else for(int j=0;j<m;++j)other+=A[m][j]*z[j];
            if(span_prices&&other>lift+.0001&&isfinite(area)&&area>0){
                // Suggest a direction if an improved bound for the one
                // remaining slope could change the comparison.
                double trial=max(lift,sqrt(area));
                double possible=height*trial-y-sqrt(max(0.,trial*trial-area));
                Choice& c=extra[id[0]];
                if(isfinite(possible)&&possible>-.018&&possible>c.gain){
                    c.gain=possible;c.m=m;
                    for(int k=0;k<m;++k){c.id[k]=id[k];c.weight[k]=z[k];}
                }
                if(complete_chart&&isfinite(possible)&&possible>-.004){
                    Choice more;more.m=m;more.gain=possible;
                    for(int k=0;k<m;++k){more.id[k]=id[k];more.weight[k]=z[k];}
                    later.push_back(more);
                }
            }
            lift=max(lift,other);
            double gain=height*lift-y-sqrt(max(0.,lift*lift-area));
            if(!isfinite(gain)||(!audit&&gain<-.018))continue;
            ++ry_offers;
            Choice& c=top[id[0]];
            if(gain>c.gain){
                c.gain=gain;c.m=m;
                for(int k=0;k<m;++k){c.id[k]=id[k];c.weight[k]=z[k];}
            }
        }
    }
    void propose(int max_terms,bool audit){
        if(countbits(mask)<2)return;
        if(ray_clip){discount();improve(audit);}
        EACH(i,mask)EACH(j,mask&(bit(i)-1)){
            int id[M]={i,j};
            choose(2,id,audit);
            if(max_terms<3)continue;
            EACH(k,mask&(bit(j)-1)){
                id[2]=k;choose(3,id,audit);
                if(max_terms>=4)EACH(l,mask&(bit(k)-1)){
                    id[3]=l;choose(4,id,audit);
                }
            }
        }
    }
    // A nonnegative direction is all that survives from the proposal.
    // Recompute every bound with outward rounding, including the row
    // covering all walls that close none of the selected axes.
    template<class Add> void certify(Data& d,const Mat& frame,Add add){
        auto check=[&](const Choice& c){
            if(!c.m||d.impossible)return;
            ++ry_checked;Vec v{},y{};
            int on=0;
            for(int k=0;k<c.m;++k){
                int i=c.id[k];
                v[i]=I::exact(i64(clamp(c.weight[k],0.,1.)*unit));
                on|=bit(i);
                y=y+v[i]*frame[i];
            }
            I L=unseen(v,on);
            EACH(i,on)upper(L,dotI(b[i],v,on));
            if(L.h<=0||L.h>8*unit)return;
            I cost=dotI(v,matvec(metric,v,on),on);
            if(span_prices&&!unfixed&&
               (mask==all||(retained_mark>=0&&mask==(all^bit(retained_mark))))){
                GalePrice price;
                L=price.strengthen(metric,roots,ceiling,v,b,assigned,cost,L,complete_chart?4:2,&G,
                                   height_box,1,fracI(height_per_mille,1000));
            }
            I slack=square(L)-cost;
            if(slack.h<=0){d.impossible=true;return;}
            add(L,y,root(pos(slack)).hi());
            ++ry_keep;ry_terms+=c.m;
        };
        for(const auto& c:top)check(c);
        if(span_prices)for(const auto& c:extra)check(c);
        for(const auto& c:later)check(c);
    }
};
inline void ray_prices(Data& d,const vector<Wall>& ws,const vector<Wall>& pool,
                       const Vec& at,const Vec& X,bool audit=false,bool terminal=false){
    if(!audit&&(!ray_terms||d.impossible||(!terminal&&++ry_orig%ray_period)))return;
    RayPrice a;
    for(auto& w:ws){a.witness(w.mask,w.s,w.A);a.remember(w.mask,w.s,w.A,w.z);}
    for(auto& w:pool)a.witness(w.mask,w.s,w.A);
    AXIS(i){
        a.Y[i]=dotI(U[i],at).mid();
        AXIS(j)a.metric[i][j]=i==j?I(1):pos(U[i][j]/roots[j]);
    }
    a.init(&X);
    a.span_prices=ray_clip&&a.mask==all&&!fold&&(audit||n==9||n==10);
    a.complete_chart=a.span_prices&&(audit||terminal);
    if(!audit&&a.span_prices&&unit_cap())a.height_box=&X;
    a.propose(audit?4:ray_terms,audit);
    a.certify(d,U,[&](I L,const Vec& y,I r){d.add(y,L-r);});
}
