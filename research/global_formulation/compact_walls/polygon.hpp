#pragma once
// On releasing two axes take their entire polygon. Its projected sides
// need not have Coxeter angles. All spectrum tests refer to actual walls.
inline int polygon=0, polygon_trace=0, polygon_limit=4000;
inline long long polygons=0, middle_tested=0, middle_live=0, long_steps=0;
inline int cross_strip=0;
inline long long cs_checks=0,cs_skipped=0,cs_added=0,cs_bridge=0,cs_less=0;
// Minimum of the functional on the common perpendicular of two
// disjoint lines. Return linear lower coefficients on their unit
// normals, valid over the enclosed ratio of the two heights.
inline pair<I,I> crossing_chord(I g,I a,I b){
    I x=0,y=1;
    if(a.l>0&&b.h>=0)x=(a.lo()/(a.lo()+b.hi())).lo();
    if(b.l>0&&a.h>=0)y=(a.hi()/(a.hi()+b.lo())).hi();
    if(x.l>y.h||x.l<0||y.h>unit){x=0;y=1;}
    I e=2*pos(g.lo()-1);
    I X=root(1+e*x*(1-x)),Y=root(1+e*y*(1-y));
    I slope=e*(1-x-y)/(X+Y);
    return {I::exact(max(unit,(X+(1-x)*slope).l)),
            I::exact(max(unit,(X-x*slope).l))};
}
// Return to the actual edge endpoint after the step from the
// perpendicular foot. One half-price comparison has a single
// curved coefficient, bounded on the whole interval by a chord.
inline long long pc_tries=0,pc_adds=0,pc_strict=0;
struct AdvanceChord{
    I c,d;
    bool ok=false;
    static I lower(I l,I r,I m,I x){
        // Minimum of (1+m X-a(m+X))/sqrt(1-a^2), l <= a <= r.
        I h=1+m*x,f=m+x;
        auto end=[&](I a){
            return ((h-a*f)/root(1-square(a))).lo();
        };
        if(f.h<=(h*l).l&&l.h<unit)return end(l);
        if(f.l>=(h*r).h&&r.h<unit)return end(r);
        return root(pos(1-square(x))*pos(1-square(m))).lo();
    }
    AdvanceChord(I a,I m,I X){
        if(a.l<=0||a.l>=unit||m.l<0||m.h>unit)return;
        I l=a.lo(),r=I::exact(min(unit,a.h));
        I x=I::exact(max(j_lower(l).l,X.l)),y=I::exact(min(X.h,r.h));
        if(x.l>y.h)return;
        I u=lower(l,r,m,x),v=lower(l,r,m,y);
        if(y.h-x.l<=unit/8192){c=I::exact(min(u.l,v.l));d=0;}
        else{d=(u-v)/(y-x);c=u+d*x;}
        ok=true;
    }
};
inline void corner_projection(Data& e,const Wall& A,const Wall& B,
                              int i,int j,I z,I extra,I X){
    ++pc_tries;
    if(z.l<unit/512||A.A[i].l<=unit/128||B.A[j].l<=unit/128)return;
    I a=pos(A.s)/A.A[i];
    if(a.l<=unit/128||a.l>=unit)return;
    a.h=min(unit,a.h);
    I k=pos(U[i][j]/roots[j]),s=root(pos(1-square(k)));
    if(s.l<=unit/128)return;
    I rho2=pos(1-square(a)),rho=root(rho2);
    I u=pos(A.A[j]-k*A.A[i])/s;
    I v=pos(B.A[j]-k*B.A[i])/s;
    I den=z*(B.s-a*B.A[i]);
    if(den.h<=unit/8192)return;
    I numerator=rho2*A.A[i]*v+u*pos(a*B.s-B.A[i]);
    I f=pos(numerator.lo()/den.hi()).lo();
    if(f.l>=unit||extra.l<0||extra.h>=unit)return;
    I t=((f+extra.lo())/(1+f*extra.lo())).lo();
    if(t.l<=unit/256||t.l>=unit)return;
    I m=I::exact(min(t.l,(t*u/z).h)),b=I::exact(min(t.l,(t*rho*A.A[i]/z).h));
    AdvanceChord line(a,m,X);
    if(!line.ok)return;
    I ratio=b/s;
    e.add((line.d-ratio*k)*U[i]+ratio*U[j],line.c-root(pos(1-square(t))));
    ++pc_adds;
    if(t.l>max(f.l,extra.l)+unit/100)++pc_strict;
}
struct Polygon{
    const Star& r;
    int a,b,i,j,S;
    Vec va{},vb{};
    I z,w,h,D,L,xa,xb,ya,yb,ma,mb,T,t;
    Form c,d;
    array<I,XN> ga{},gb{},gr{};
    bool valid=false;
    Polygon(const Star& data,int A,int B,int I0,int J0):
      r(data),a(A),b(B),i(I0),j(J0),S(all^bit(i)^bit(j)){
        const Mat& C=res[S].C;
        auto source=[&](int id){Vec u{};EACH(k,S)u[k]=r.angles[id][k];return u;};
        Vec u=source(a),v=source(b);
        va=matvec(C,u,S);vb=matvec(C,v,S);
        I z2=square(r.z[a])-dotI(va,u,S),w2=square(r.z[b])-dotI(vb,v,S);
        if(min(z2.l,w2.l)<unit/10000)return;
        z=root(z2);w=root(w2);
        h=r.angles[a][b]+dotI(va,v,S);
        if(h.l<=(z*w).h||h.l>8*i128((z*w).h))return;
        D=square(h)-z2*w2;
        if(D.l<unit/500000)return;
        L=root(D);
        I A1=w2*r.s[a]+h*r.s[b],B1=z2*r.s[b]+h*r.s[a];
        if(max(A1.h,B1.h)>2500*i128(D.l))return;
        ma=A1/D;mb=B1/D;
        I T2=ma*r.s[a]+mb*r.s[b]-1;
        if(T2.l<unit/2000||T2.h>100000*unit)return;
        T=root(T2);
        t=(z*w/h).lo();
        if(t.l<=0||t.h>=unit)return;
        xa=h/(z*L);xb=z/L;ya=w/L;yb=h/(w*L);
        c={r.s[a],r.v[a]-va};d={r.s[b],r.v[b]-vb};
        for(int k=0;k<r.total;++k)if(!(S&bit(k))&&k!=a&&k!=b){
            Vec p=source(k);
            ga[k]=r.angles[a][k]+dotI(va,p,S);
            gb[k]=r.angles[b][k]+dotI(vb,p,S);
            gr[k]=(ma*ga[k]+mb*gb[k]-r.s[k])/T;
            if(k<n){
                // The sign follows from p.n_k=0 and the nonnegative
                // projected contacts with the two sides.
                I x=ga[k],y=gb[k],l=1-dotI(p,matvec(C,p,S),S);
                I mag=root(pos(l+(w2*square(x)+2*h*x*y+z2*square(y))/D));
                if(gr[k].h<mag.l||mag.h<gr[k].l)return;
                gr[k]=both(gr[k],mag);
            }
        }
        valid=true;
    }
    Form point(I X,I Y,I amount)const{
        I k=amount/T;
        return (X+k*ma).lo()*c+(Y+k*mb).lo()*d-Form{k.hi(),{}};
    }
    void step(Data& e,I left,I right)const{
        point(xa,xb,left).at_most(e,root(pos(1-square(left))));
        point(ya,yb,right).at_most(e,root(pos(1-square(right))));
    }
    // The perpendicular runs from the foot on a to that on b.
    // The outward unit normal is (ma c + mb d - p)/T.
    pair<I,I> crossing()const{
        I u=0,v=0;
        if(r.ranged){
            I A=r.z[a]*r.band[a],B=r.z[b]*r.band[b];
            EACH(k,S){A+=va[k]*r.band[k];B+=vb[k]*r.band[k];}
            u=pos(A/z);v=pos(B/w);
        }
        auto [l,m]=crossing_chord(h/(z*w),u,v);
        return {(l*w/L).lo(),(m*z/L).lo()};
    }
    I turn_height()const{return root((1+t)/2).lo();}
    bool test_turn(const Vec& xi)const{
        auto [l,m]=crossing();
        I u=turn_height();
        return point(l,m,u).eval(xi).h+unit/35>=root(pos(1-square(u))).l;
    }
    void turn(Data& e,I s)const{
        if(!cross_strip||s.l<=0)return;
        auto [l,m]=crossing();
        point(l,m,s).at_most(e,root(pos(1-square(s))));
        ++cs_added;
    }
    bool needed(const Vec& xi)const{
        if(cross_strip){
            ++cs_checks;
            if(cross_strip==2||cross_strip==4||test_turn(xi))return true;
            ++cs_skipped;
            return false;
        }
        if(polygon>=3)return true;
        if(corners>=2){
            I v=dotI(U[i]+U[j],xi);
            if(v.l<((1+U[i][j]/roots[j])*at_six[i][j]).h)return true;
        }
        I bound=root(pos(1-square(t)));
        return point(xa,xb,t).eval(xi).h>bound.l||point(ya,yb,t).eval(xi).h>bound.l;
    }
    void impose(Data& e)const{
        ++polygons;
        I left=t,right=t;
        I cross=cross_strip?turn_height():I(0);
        int work=0;
        // If no single extra side joins the two, the steps t are forced.
        // Otherwise a joining wall has finite contacts to both and to S.
        bool abandon=false,joined=false;
        auto possible=[&](const Vec& coeff,I sigma,I x,I y){
            ++middle_tested;
            I A=(square(w)*x+h*y)/D,B=(h*x+square(z)*y)/D;
            I le2=sigma+A*x+B*y;
            if(le2.h<=0)return;
            I le=root(pos(le2));
            I r1=(xa*x+xb*y).lo(),r2=(ya*x+yb*y).lo();
            if(r1.l>le.h||r2.l>le.h)return;
            I l=(r1/le.hi()).lo(),m=(r2/le.hi()).lo();
            if(!cross_strip&&strip_price<2&&corners<2&&l.l>=left.l&&m.l>=right.l)return;
            for(int k=0;k<r.total;++k){
                if(k==a||k==b||(S&bit(k)))continue;
                I cost=0;EACH(u,S)cost+=coeff[u]*r.angles[k][u];
                I g=A*ga[k]+B*gb[k]+le*gr[k]-cost;
                // An additional known wall can itself be the bridge.
                if(k>=n&&g.l<=-r.z[k].l&&g.h>=-r.z[k].h)continue;
                if(k<n&&cost.zero()&&gr[k].l>0&&g.h<cosines[3].l)return;
                if(!spectrum(g,r.z[k]))return;
            }
            if(polygon>=2){
                // F(e) = A F(c') + B F(d') + le F(R) - coeff.xi .
                I u=le/T;
                Form low=(A+u*ma).lo()*c+(B+u*mb).lo()*d-Form{u.hi(),-coeff};
                Form high=(A+u*ma).hi()*c+(B+u*mb).hi()*d-Form{u.lo(),-coeff};
                Data f=e;
                high.at_least(f,0);
                if(unit_cap())low.at_most(f,fracI(height_per_mille,1000));
                step(f,l,m);
                if(f.exclude())return;
            }
            joined=true;++middle_live;
            if(cross_strip&&max(l.l,m.l)<cross.l){
                cross=I::exact(max(l.l,m.l));
                ++cs_less;
            }
            if(l.l<left.l)left=l;
            if(m.l<right.l)right=m;
            if(left.zero()&&right.zero()&&cross.zero())abandon=true;
        };
        auto weight=[&](int label){
            return label<=cutoff?cosines[label]:I::raw(cosines[label].l,unit);
        };
        const auto& parts=res[S].parts;
        Vec beta{};
        auto go=[&](auto&& self,size_t k,int touched,I cost)->void{
            if(abandon||cost.l>=unit)return;
            if(++work>polygon_limit){abandon=true;return;}
            if(k==parts.size()){
                Vec coeff=matvec(res[S].C,beta,touched);
                I sigma=pos(1-cost),scale=root(sigma);
                I gx=dotI(va,beta,touched),gy=dotI(vb,beta,touched);
                if(gx.l>=(z*scale).h||gy.l>=(w*scale).h)return;
                for(int m=2;m<=cutoff+1&&!abandon;++m){
                    I x=gx+r.z[a]*weight(m);
                    if(x.l>=(z*scale).h)break;
                    for(int l=2;l<=cutoff+1&&!abandon;++l){
                        I y=gy+r.z[b]*weight(l);
                        if(y.l>=(w*scale).h)break;
                        if(++work>polygon_limit){abandon=true;return;}
                        possible(coeff,sigma,x,y);
                    }
                }
                return;
            }
            self(self,k+1,touched,cost);
            EACH(j,parts[k]){
                if(abandon)return;
                for(int m=3;m<=cutoff+1;++m){
                    I t=weight(m);
                    I q=cost+res[S].C[j][j]*square(t);
                    if(q.l>=unit)break;
                    beta[j]=t;
                    self(self,k+1,touched|bit(j),q);
                }
                beta[j]=0;
            }
        };
        go(go,0,0,0);
        if(!abandon){
            ++long_steps;
            if(polygon_trace)cout<<" polygon "<<i+1<<" "<<j+1<<" target "<<t
                 <<" steps "<<left<<" "<<right<<" tests "<<work<<endl;
            step(e,left,right);
            if(cross_strip&&joined)++cs_bridge;
            turn(e,cross);
            if(cross_strip>=3&&r.source[a]&&r.source[b]){
                corner_projection(e,*r.source[a],*r.source[b],i,j,z,left,r.axial_band[i]);
                corner_projection(e,*r.source[b],*r.source[a],j,i,w,right,r.axial_band[j]);
            }
            if(strip_price>=2&&!joined&&r.source[a]&&r.source[b])
                strip_pair(e,*r.source[a],*r.source[b],i,j,square(z),square(w),true);
            if(corners>=2&&!joined){
                Vec cap{};
                if(e.exclude(nullptr,nullptr,&cap)){e.impossible=true;return;}
                ++six_angles;
                angle_rows(e,i,j,at_six[i][j],cap[i],cap[j]);
            }
        }
    }
};
inline bool polygon_rows(Data& e,const vector<Wall>& ws){
    CostMeter clocked(CostMeter::polygon);
    Star r(ws);Vec xi;
    if(cross_strip){
        Vec f{},X{};Plane cap;
        if(e.exclude(&xi,nullptr,&X,nullptr,&f,nullptr,&cap))return true;
        r.ranges(f,X,cap);
    }else if(e.exclude(&xi))return true;
    for(int a=0;a<int(ws.size());++a)for(int b=0;b<a;++b){
        if(r.angles[a+n][b+n].h<=0&&!side)continue;
        EACH(i,ws[a].mask)EACH(j,ws[b].mask){
            Polygon p(r,n+a,n+b,i,j);
            if(!p.valid||!p.needed(xi))continue;
            size_t prev=e.rows.size();
            p.impose(e);
            if((e.impossible||prev!=e.rows.size())&&e.exclude(&xi))return true;
        }
    }
    return false;
}
