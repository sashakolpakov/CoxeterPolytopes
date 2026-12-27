#pragma once
// A unit contact in the compact projected chamber would give a
// feasible ideal point. Omit its preimages before interval arithmetic.
// Class zero is perpendicular to the removed D4. The other classes
// have one simple bond at the indicated leaf.
inline long long fg12_dropped=0,fg12_pairs=0,fg12_saved=0,fg12_checked=0;
inline bool fork_null(int a,int b,int m){
    if(!a&&!b)return false;
    if(!a||!b)return m==4;
    return a==b&&m==2;
}
inline bool fork_contact(int a,int b,I h,I z,bool finite=false){
    if(!a&&!b)return true;
    auto overlap=[&](I value){
        I p=z*value;
        return h.l<=p.h&&p.l<=h.h;
    };
    if(!a||!b){
        if(overlap(0)||overlap(cos_label(4)))return true;
        return !finite&&h.h>=(z*root(2)*cos_label(5)).l;
    }
    if(a==b)return !finite&&h.h>=(z*2).l;
    return overlap(cos_label(3))||(!finite&&h.h>=(z*fracI(3,2)).l);
}
inline int fork_candidates(int possible,int allowed,I g){
    int keep=0;
    EACH(a,possible)EACH(b,allowed)if(fork_contact(a,b,g,1,true)){
        keep|=bit(a);break;
    }
    return keep;
}
