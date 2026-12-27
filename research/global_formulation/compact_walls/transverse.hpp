#pragma once
// Test transverse directions at a common perpendicular, without making
// a choice of the unknown walls meeting either foot.
inline int transverse=0;
inline long long missing_link=0,cone_pairs=0;
// At full rank the projected exterior directions lie in the negative
// dual cone of the common link. Their Gram entries must be nonnegative
// even after clearing any of the known old link normals.
inline bool partial_link(const Star& R,int i,int j,int S,I D){
    I z2=square(R.z[i]),w2=square(R.z[j]),h=R.angles[i][j];
    struct Test{int index;I x,y,l,r;Vec coeff;};
    array<Test,XN+1> earlier;int count=0;
    for(int k=-1;k<R.total;++k){
        if(k==i||k==j)continue;
        I a=k<0?R.s[i]:R.angles[i][k],b=k<0?R.s[j]:R.angles[j][k];
        if(k>=0&&a.l<=0&&b.l<=0)continue;
        I l=w2*a+h*b,r=z2*b+h*a;
        for(int m=0;m<count;++m){
            const auto& f=earlier[m];
            I positive=l*f.x+r*f.y;
            I cost=f.index<0?R.s[k]:R.angles[f.index][k];
            EACH(u,S)cost+=f.coeff[u]*R.angles[k][u];
            ++cone_pairs;
            if(positive.h<(D*cost).l){++missing_link;return true;}
        }
        Vec coeff{};
        if(k>=0&&S){
            Vec g{};EACH(u,S)g[u]=R.angles[k][u];
            coeff=matvec(res[S].C,g,S);
        }
        earlier[count++]={k,a,b,l,r,coeff};
    }
    return false;
}

inline void transverse_rows(Data& d,const Star& R){
    auto f=[&](int j){return Form{R.s[j],R.v[j]};};
    for(int i=n;i<R.total;++i)for(int j=0;j<i;++j){
        I z=R.z[i],w=R.z[j],p=z*w,h=R.angles[i][j];
        if(p.l<unit/50000||h.l<=p.h||h.l>5*p.h)continue;
        I D=square(h)-square(p);
        if(D.l<unit/100000)continue;
        I t=(p/root(4*D+square(p))).lo(),r=root(pos(1-square(t))).hi();
        I delta=root(D);
        I A=h/(z*delta),B=z/delta,C=w/delta,L=h/(w*delta);
        int S=0;
        AXIS(k)if(k!=i&&k!=j&&R.angles[i][k].zero()&&R.angles[j][k].zero())S|=bit(k);
        if(transverse>=3&&partial_link(R,i,j,S,D)){
            (A.lo()*f(i)+B.lo()*f(j)).at_most(d,r);
            (C.lo()*f(i)+L.lo()*f(j)).at_most(d,r);
        }
        auto add=[&](I a,I b,I len,Form e){
            I left=square(w)*a+h*b,right=square(z)*b+h*a;
            if(max(left.h,right.h)>i128(D.l)*1200)return;
            I m=left/D,u=right/D;
            I T2=len+m*a+u*b;
            if(T2.l<unit/2500)return;
            I k=t/root(T2);
            // Coefficients are rounded down against positive heights.
            ((A-k*m).lo()*f(i)+(B-k*u).lo()*f(j)+k.lo()*e).at_most(d,r);
            ((C-k*m).lo()*f(i)+(L-k*u).lo()*f(j)+k.lo()*e).at_most(d,r);
        };
        add(R.s[i],R.s[j],-1,Form{1,{}});
        for(int k=0;k<R.total;++k)if(k!=i&&k!=j){
            I a=R.angles[i][k],b=R.angles[j][k];
            if(a.l<=0&&b.l<=0)continue;
            add(a,b,square(R.z[k]),f(k));
            if(!S||transverse<2)continue;
            Vec v{};
            EACH(l,S)v[l]=R.angles[k][l];
            Vec u=matvec(res[S].C,v,S);
            I cost=dotI(v,u,S);
            if(cost.h>0)add(a,b,square(R.z[k])-cost,f(k)+Form{0,-u});
        }
    }
}
