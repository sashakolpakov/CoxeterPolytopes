#pragma once
// A positive jump after a shadow. The retained block is the
// principal Gram with i deleted, evaluated by a Schur complement.
inline int jump_steps=0;
inline long long jump_windows=0,jump_cuts=0,jump_gains=0;
inline I length_jump(I bound,int i,const Mat& inv,I length,const Vec& v,I s,I z){
    if(s.l<=0||s.h>300*unit||z.l<=0||length.l<=0||inv[i][i].l<=0)return bound;
    I a=pos(v[i]/length);
    if(a.h>0&&a.h>=(s*bound).l)return bound;
    ++jump_windows;
    I gap=z.lo()/2;
    AXIS(j)if(j!=i){
        I q=inv[j][i]/inv[i][i];
        I b=pos(v[j]-q*v[i]);
        if(!b.h)continue;
        I C=inv[j][j]-q*inv[i][j];
        if(C.l>=4*unit)continue;
        if(!b.l)return bound;
        I m=pos(4-C.lo());
        if(b.l>=gap.h*2&&C.l>=0)continue;
        I floor=root(m).hi();
        if(floor.l<=unit/4096)floor=fracI(1,2048);
        gap=I::exact(min(gap.l,(b.lo()/floor.hi()).l));
        if(!gap.l)return bound;
    }
    // s t >= a + gap sqrt(1-t^2). Weaken s upwards and a downwards.
    I S=s.hi(),A=a.lo(),D=square(S)+square(gap);
    if(S.l<=A.h||D.l<unit/1000000)return bound;
    I t=(S*A+gap*root(pos(D-square(A))))/D;
    if(t.l<=bound.l||t.l>=unit)return bound;
    ++jump_cuts;
    if(t.l>bound.l+unit/100)++jump_gains;
    return t.lo();
}
