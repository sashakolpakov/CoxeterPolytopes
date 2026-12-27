#pragma once
// Quantized Schur complements except at a two-node component.
inline int schur_gaps=0;
inline long long discrete_close=0,discrete_link=0,discrete_force=0,discrete_fail=0,discrete_tests=0;
inline bool spherical_band(I& pivot,int touched,const Vec& beta){
    if(!schur_gaps||pivot.l>=unit/256)return true;
    if(countbits(touched)==1&&beta[first(touched)].h>=cosines[6].l)return true;
    if(pivot.h<unit/256){++discrete_link;return false;}
    pivot.l=unit/256;
    return true;
}
inline bool finite_band(I& distance2){
    if(!schur_gaps)return distance2.h>0;
    if(distance2.h<unit/64){++discrete_close;return false;}
    distance2.l=max(distance2.l,unit/64);
    return true;
}
// S is all rows except i. An isolated pair with high or disjoint
// contact is the only way to be closer to zero on either side.
inline bool separated_band(int i,const Vec& b,I z,const Mat& B){
    AXIS(j)if(i!=j&&b[j].h>=(cosines[6]*z).l){
        bool single=true;
        AXIS(k)if(k!=i&&k!=j&&(b[k].l>0||B[j][k].h<0)){single=false;break;}
        if(single)return false;
    }
    return true;
}
