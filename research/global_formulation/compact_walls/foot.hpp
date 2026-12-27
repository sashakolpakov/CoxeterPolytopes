#pragma once
#include "shift.hpp"
// F-forms are h - v.xi. The two feet of a perpendicular have a common
// positive definite normal link in the complement of the two walls.
inline int feet=0,foot_details=0;
inline int64_t feet_tested=0,forced_gaps=0,foot_proposals=0,foot_viable=0;
struct Foot{
    const Star& r;
    int a,b,S;
    I h,D,ma,mb,T,t,radius;
    Form x,y,B,fx,fy;
    I xa,xb,ya,yb,ba,bb,ct;
    array<I,XN> g{};
    bool valid=false;
    Foot(const Star& R,int i,int j):r(R),a(i),b(j){
        I z=r.z[i],w=r.z[j],p=z*w;
        h=r.angles[i][j];
        if(z.l<unit/1024||w.l<unit/1024||h.l<=p.h||h.l>4*p.h)return;
        S=0;
        AXIS(k)if(k!=a&&k!=b&&r.angles[a][k].zero()&&r.angles[b][k].zero())S|=bit(k);
        if(countbits(S)!=n-2)return;
        D=square(h)-square(p);
        if(D.l<unit/500000)return;
        I A=square(w)*r.s[a]+h*r.s[b],C=square(z)*r.s[b]+h*r.s[a];
        if(max(A.h,C.h)>i128(D.l)*5000)return;
        ma=A/D;mb=C/D;
        I t2=ma*r.s[a]+mb*r.s[b]-1;
        if(t2.l<unit/10000||t2.h>40000LL*unit)return;
        T=root(t2);
        I delta=root(D);
        Form fa{r.s[a],r.v[a]},fb{r.s[b],r.v[b]};
        fx=fa;fy=fb;
        xa=h/(z*delta);xb=z/delta;ya=w/delta;yb=h/(w*delta);
        ba=ma/T;bb=mb/T;ct=I(1)/T;
        x=xa.lo()*fa+xb.lo()*fb;
        y=ya.lo()*fa+yb.lo()*fb;
        B=ba*fa+bb*fb-Form{ct,{}};
        for(int k=0;k<r.total;++k)if(k!=a&&k!=b&&!(S&bit(k))){
            I u=r.angles[a][k],v=r.angles[b][k];
            g[k]=(ma*u+mb*v-r.s[k])/T;
            if(k<n){
                I den=1-dotI(G[k],matvec(res[S].C,G[k],S),S);
                I magnitude=root(pos(den+(square(w*u)+2*h*u*v+square(z*v))/D));
                g[k]=both(g[k],magnitude);
            }
        }
        t=(p/root(4*D+square(p))).lo();
        radius=root(pos(1-square(t))).hi();
        valid=true;
    }
    bool possible(const Data& known,const Vec& beta,int touched,I cost)const{
        ++foot_proposals;
        Vec coeff=matvec(res[S].C,beta,touched);
        I H=root(pos(1-cost));
        for(int k=0;k<r.total;++k){
            if(k==a||k==b||(S&bit(k)))continue;
            // A known wall perpendicular to both might be the extra wall.
            if(r.angles[a][k].l<=0&&r.angles[b][k].l<=0)continue;
            I correction=0;
            EACH(j,S)correction+=coeff[j]*r.angles[k][j];
            I u=H*g[k]-correction;
            // The finite tail has positive projected norm, even if zero
            // belongs to the enclosing interval.
            if(correction.zero()&&g[k].l>0&&u.h<(fracI(1,2)*r.z[k]).l)return false;
            if(!spectrum(u,r.z[k]))return false;
        }
        Data d=known;
        Form f=H*B+Form{0,coeff};
        (H.hi()*(ba.hi()*fx+bb.hi()*fy-Form{ct.lo(),{}})+Form{0,coeff}).at_least(d,0);
        if(unit_cap())(H.lo()*(ba.lo()*fx+bb.lo()*fy-Form{ct.hi(),{}})+Form{0,coeff}).at_most(d,fracI(height_per_mille,1000));
        auto perpendicular=[&](Form Y){
            (x-t*Y).at_most(d,radius);
            (y-t*Y).at_most(d,radius);
        };
        perpendicular(B);
        EACH(j,S){
            // Dual direction to old normal j in the completed common link.
            I length=root(res[S].C[j][j]);
            I norm=root(square(H)*res[S].C[j][j]+square(coeff[j]));
            Form A{0,-res[S].C[j]};
            if(coeff[j].zero())perpendicular((I(1)/length)*A);
            else if(norm.l>0){
                I m=(coeff[j].hi()/root(square(H.lo())*res[S].C[j][j]+square(coeff[j].hi()))).hi();
                perpendicular((H/norm)*A+m*B);
            }
        }
        ++foot_viable;
        Vec xi{};
        bool result=!d.exclude(foot_details>1?&xi:nullptr);
        if(result&&feet>=2&&move_level>0&&T.h<100*unit){
            // If the extra wall exists, both feet are actual vertices with
            // exactly the same transverse incidence. Impose the moved rows
            // at both, keeping the original centre.
            Star link=r;
            int id=link.total++;
            link.z[id]=1;link.s[id]=H*T;link.v[id]=f.v;
            for(int k=0;k<id;++k)if(k!=a&&k!=b){
                I u=0;
                if(S&bit(k))u=beta[k];
                else if(r.angles[a][k].l<=0&&r.angles[b][k].l<=0){
                    link.omit[k]=true;continue;
                }else{
                    u=H*g[k];
                    EACH(j,S)u-=coeff[j]*r.angles[k][j];
                    u=pos(u);
                }
                link.angles[k][id]=link.angles[id][k]=u;
            }
            Index active{};
            AXIS(j)active[j]=j;
            int u=first(all^S),v=first(all^S^bit(u));
            active[u]=id;
            for(int k:{a,b}){
                active[v]=k;
                Shift corner(link,active);
                corner.rows(d);
            }
            result=!d.exclude(foot_details>1?&xi:nullptr);
        }
        if(foot_details>1&&result&&T.h-T.l<unit/50){
            cout<<" support "<<a+1<<" "<<b+1<<" beta "<<beta<<" h "<<H<<" F "<<f.eval(xi)
                <<" X "<<x.eval(xi)<<" Y "<<y.eval(xi)<<" G";
            EACH(j,all^S)cout<<" "<<g[j];
            cout<<endl;
        }
        return result;
    }
    bool complete(const Data& d)const{
        Vec beta{};
        const auto& parts=res[S].parts;
        auto visit=[&](auto&& self,size_t k,int touched,I cost)->bool{
            if(cost.l>=unit)return false;
            if(k==parts.size())return possible(d,beta,touched,cost);
            if(self(self,k+1,touched,cost))return true;
            EACH(j,parts[k]){
                for(int m=3;m<=cutoff+1;++m){
                    I u=m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
                    I q=cost+res[S].C[j][j]*square(u);
                    if(q.l>=unit)break;
                    beta[j]=u;
                    if(self(self,k+1,touched|bit(j),q))return true;
                }
                beta[j]=0;
            }
            return false;
        };
        return visit(visit,0,0,0);
    }
    bool test(Data& d,const Vec* xi=nullptr)const{
        if(!valid)return false;
        ++feet_tested;
        I slack=xi?(t*absI(B.eval(*xi))).hi():I(0);
        if(xi&&(x.eval(*xi)+slack).h<=radius.h&&(y.eval(*xi)+slack).h<=radius.h)return false;
        bool full=complete(d);
        if(foot_details&&xi)cout<<" feet "<<a+1<<" "<<b+1<<" heights "<<x.eval(*xi)
            <<" "<<y.eval(*xi)<<" radius "<<radius<<" projected "<<B.eval(*xi)
            <<" full? "<<full<<endl;
        if(full)return false;
        ++forced_gaps;
        for(I e:{t,-t}){
            ((xa+e*ba).lo()*fx+(xb+e*bb).lo()*fy).at_most(d,radius+e*ct);
            ((ya+e*ba).lo()*fx+(yb+e*bb).lo()*fy).at_most(d,radius+e*ct);
        }
        x.at_most(d,radius);y.at_most(d,radius);
        return true;
    }
};
inline bool foot_rows(Data& d,const vector<Wall>& ws){
    CostMeter clocked(CostMeter::foot);
    Star star(ws);
    Vec xi;
    if(d.exclude(&xi))return true;
    for(int a=n;a<star.total;++a)for(int b=feet>=2?0:n;b<a;++b){
        Foot F(star,a,b);
        if(F.test(d,feet<3?&xi:nullptr)&&d.exclude(&xi))return true;
    }
    return false;
}
