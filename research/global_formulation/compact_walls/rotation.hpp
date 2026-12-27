#pragma once
inline i64 positive_root(I,I,I,bool);
// When the two closing normals have no transverse part, the two
// reciprocal edge coshes are sines. All prices below are lower
// bounds on positive combinations of the two forward coordinates.
inline int rotation=0;
inline long long rotated=0,rotation_cells=0,rotation_rows=0;
struct SinePair{
    int i,j;
    I u,v,K,cap;
    array<i64,5> cost{};
    static constexpr int a[]={2,1,3,2,  4};
    static constexpr int b[]={2,2,2,3,  2};
    int count;
    bool live=false;
    explicit SinePair(const Wall& w,const Wall& z,I x,I y,I h):
         i(w.anchor),j(z.anchor),u(x),v(y),K(pos(U[i][j]/roots[j]).lo()),
         cap(h.hi()),count(rotation>=2?5:1){
        cost.fill(8*unit);
    }
    // An upper bound on sin(A), when sin(B)>=l, with
    // cos(A)cos(B)-g sin(A)sin(B)>=K.
    I limit(I l,I g)const{
        I d=pos(1-square(l));
        I x=l*g;
        return I::exact(positive_root(d+square(x),K*x,d-square(K),true));
    }
    void corner(I x,I y,I one,I two){
        I A=root(pos(1-square(x))).lo(),B=root(pos(1-square(y))).lo();
        for(int k=0;k<count;++k){
            I L=a[k]*x,H=b[k]*y;
            // f+f'<=two and both <= one. The larger coefficient
            // takes the first share.
            I m=I::exact(min(L.l,H.l)),p=I::exact(max(L.h,H.h));
            I gap=a[k]*A+b[k]*B-m*two-(p-m)*one;
            cost[k]=min(cost[k],gap.l);
        }
        live=true;
    }
    void cell(I low,I high,I one,I two){
        if(low.l>high.h)return;
        // high serves only as a feasibility test here. The caller
        // already used its upper endpoint for disjoint height prices.
        ++rotation_cells;
        I g=I::exact(min(4*unit,low.l));
        I x=I::exact(min(u.h,limit(v.lo(),g).h));
        I y=I::exact(min(v.h,limit(u.lo(),g).h));
        if(x.l<u.l||y.l<v.l)return;
        one=I::exact(min(one.h,two.h));
        two=I::exact(min(2*one.h,two.h));
        I R=K+(g-1)*(g.l>=unit?u.lo()*v.lo():x*y);
        R=I::exact(clamp(R.l,-unit,unit));
        // Work on the box clipped by A+B<=acos(R). At fixed
        // heights the price is decreasing in each angle and concave
        // on its whole rectangle. The two maximal ends suffice.
        I a0=root(pos(1-square(x))).lo(),b0=root(pos(1-square(y))).lo();
        I sum=a0*b0-x*y;
        if(sum.h>=R.l){
            corner(x,y,one,two);return;
        }
        I S=root(pos(1-square(R))).hi();
        auto rest=[&](I x,I h){
            I bound=S*root(pos(1-square(x)))-R*x;
            return I::exact(clamp(bound.h,i64(0),h.h));
        };
        corner(x,rest(x,y),one,two);
        corner(rest(y,x),y,one,two);
    }
    void impose(Data& d,I delta,I scale){
        ++rotated;
        I lo=0,hi=8;
        if(scale.h>0)lo=(I::exact(min(delta.l,4*scale.h))/scale.hi()).lo();
        if(scale.l>0&&delta.h<8*scale.l)hi=(delta.hi()/scale.lo()).hi();
        if(lo.l<unit){
            if(lo.zero())cell(0,0,cap,2*cap);
            if(lo.l<=cosines[3].h&&hi.h>=cosines[3].l){
                I two=1;
                if(unit_simple())two=root(fracI(49,80));
                cell(cosines[3],cosines[3],cap,two);
            }
            if(hi.h>=cosines[4].l){
                I lower=I::exact(max(lo.l,cosines[4].l));
                I p=unit_pair()?root(projected_cost(n-2)):I(1);
                I one=p*root(pos(1-square(lower)));
                I two=p*root(pos(2-2*lower));
                cell(lower,hi,I::exact(min(one.h,cap.h)),two);
            }
        }
        if(hi.h>=unit){
            I l=I::exact(max(unit,lo.l));
            // Split by an upper bound on (g-1)/(g+1). At the two
            // feet we have f+g f', g f+f' <= sqrt(g^2-1).
            for(int index:{1,2,3,4}){
                I p=cap*fracI(index,4);
                I h=index==4?hi:(1+square(p))/(1-square(p));
                I end=I::exact(min(hi.h,h.h));
                if(l.l<=end.h){
                    I two=2*root(pos((end-1)/(end+1)));
                    I one=root(pos(1-1/square(end)));
                    // The last cell also includes every g>8 if
                    // the upper interval was truncated.
                    if(index==4){one=cap;two=2*cap;}
                    cell(l,end,I::exact(min(cap.h,one.h)),two);
                }
                if(h.l>hi.h||index==4)break;
                l=I::exact(max(l.l,h.l));
            }
        }
        if(!live){d.impossible=true;return;}
        for(int k=0;k<count;++k){
            d.add(a[k]*U[i]+b[k]*U[j],I::exact(cost[k]));
            ++rotation_rows;
        }
    }
};
inline void sine_rows(Data& d,const Wall& a,const Wall& b,I delta,I cap){
    if(!rotation||!a.p->q.zero()||!b.p->q.zero()||(a.mask&b.mask))return;
    int i=a.anchor,j=b.anchor;
    if(a.A[i].l<=0||b.A[j].l<=0)return;
    I u=a.z/a.A[i],v=b.z/b.A[j];
    if(max(u.h,v.h)*10>=unit*9||min(u.l,v.l)<0||cap.h>unit*3/4)return;
    // All the affine functions cos(A)-f sin(A) must stay
    // nonnegative on the rectangle, even at the largest f.
    if((square(I::exact(max(u.h,v.h)))*(1+square(cap))).h>unit)return;
    SinePair(a,b,u,v,cap).impose(d,delta,a.z*b.z);
}

// The same two angles for a disjoint opening with retained contacts.
// x and y are y_i/sqrt(D_i), y_j/sqrt(D_j) in the original chart.
inline long long bend_psd=0,bend_rows=0;
struct EdgeSum{
    const Wall &a,&b;
    int i,j;
    I x,y,h,k,u,v,K,A,B,C0;
    EdgeSum(const Wall& a,const Wall& b):
        a(a),b(b),i(a.anchor),j(b.anchor),x(a.y/roots[i]),y(b.y/roots[j]),
        h(root(pos(1-a.p->q))),k(root(pos(1-b.p->q))),u(h*x),v(k*y),
        K(pos(U[i][j]/roots[j])),A(a.p->residual[j]/roots[j]),
        B(b.p->residual[i]/roots[i]),C0(dotI(a.p->residual,b.p->b)-b.p->rho*a.p->residual[j]){}
    I low(I g)const{
        // Bilinear function on an enclosing rectangle.
        i64 t=2*unit;
        for(I X:{x.lo(),x.hi()})for(I Y:{y.lo(),y.hi()})
            t=min(t,(K+A*X+B*Y+(C0+g)*X*Y).l);
        return I::exact(t);
    }
    void impose(Data& d,I delta,I cap){
        if(u.h>=unit||v.h>=unit||min(h.l,k.l)<unit/16||x.l<0||y.l<0)return;
        I scale=a.z*b.z;
        if(scale.h<=0)return;
        I g=(I::exact(min(delta.l,4*scale.h))/scale.hi()).lo();
        if((delta.l>0||separate_support(a,b))&&g.l<unit/2)g=I::exact(unit/2);
        I l=low(g-h*k),m=low(g);
        // cos(A+B) >= max(2*cos A*cos B-1, lower bilinear price).
        I r=I::exact(max({-unit,l.l,(2*m-1).l}));
        if(r.l>unit){d.impossible=true;return;}
        if(r.l<=-unit)return;
        I t=root(pos((1+r)/2)),s=root(pos((1-r)/2));
        if(t.l<=0)return;
        // The determinant (t X_i+s)(t X_j+s)-1 is nonnegative.
        auto price=[&](I p,I q){
            I rhs=2*p*q-(square(p)+square(q))*s;
            d.add((square(p)*t)*U[i]+(square(q)*t)*U[j],rhs);
            ++bend_psd;
        };
        price(1,1);
        if(rotation>=6){
            price(8,7);price(7,8);
        }
        if(!unit_cap()||rotation<5)return;
        // On this rectangle the height price is decreasing and
        // concave in the angle. Cover both extreme ends at each
        // coefficient ratio. x.hi()*R_i has nonnegative true height.
        if((square(u)+square(cap*x)).h>unit||(square(v)+square(cap*y)).h>unit)return;
        I X=u.hi(),Y=v.hi();
        I L=root(pos(1-square(X))),H=root(pos(1-square(Y)));
        I x0=X,y0=Y;
        // If one uncertainty reaches the whole quadrant, keep the
        // enclosing box. Otherwise the difference formula gives the
        // intersection with the angle-sum line or a safe outer end.
        if((L*H-X*Y).h<r.l){
            I S=root(pos(1-square(r)));
            x0=I::exact(clamp((S*H-r*Y).h,i64(0),X.h));
            y0=I::exact(clamp((S*L-r*X).h,i64(0),Y.h));
        }
        auto lower=[&](I sine,I divisor){
            return (root(pos(1-square(sine)))-cap*sine/divisor).lo();
        };
        I x1=lower(X,h),x2=lower(x0,h),y1=lower(Y,k),y2=lower(y0,k);
        Vec lhs=U[i]+x.hi()*a.p->residual,rhs=U[j]+y.hi()*b.p->residual;
        auto row=[&](int z,int w){
            I p=z*x1+w*y2,q=z*x2+w*y1;
            d.add(z*lhs+w*rhs,I::exact(min(p.l,q.l)));
            ++bend_rows;
        };
        row(1,1);
        if(rotation>=6){row(1,2);row(2,1);}
    }
};
inline void edge_sum(Data& d,const Wall& a,const Wall& b,I delta,I cap){
    if(rotation<4||!a.p->dotted||!b.p->dotted||(a.mask&b.mask))return;
    EdgeSum(a,b).impose(d,pos(delta),cap);
}
