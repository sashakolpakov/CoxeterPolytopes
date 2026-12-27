#pragma once
// Reconstruct the contacts of one unknown projected side against
// every fixed side, retaining one common attachment for the new wall.
// The radius price applies to original unit heights only.
inline long long fo11_test=0,fo11_block=0,fo11_pair=0,fo11_rows=0,fo11_direct=0;
inline I restored_support(I u,I v,int a,int b,I allowance,I room){
    I sq=square(u)*correction[a][a]+2*u*v*correction[a][b]+square(v)*correction[b][b];
    return (allowance+room*root(pos(sq))).hi();
}
struct RestoredPrice{
    I cap=0,single=0,both=0;
    bool pair=false;
    // X and A are respective projected UNIT heights. Bound X, A
    // and X+A. The removed heights are represented by one vector.
    bool test(int current,int previous,I h,I scale,I room){
        if(scale.l<unit/8192||h.h>24*unit)return true;
        int hits=0;
        EACH(a,current)EACH(b,previous){
            if(marked_fork()&&!fork_contact(a,b,h,scale))continue;
            I g=h*norm_factor[a][b]-scale*correction[a][b];
            if(!spectrum(g,scale))continue;
            ++hits;
            auto support=[&](int x,int y){
                I u=I(x)/norm_factor[0][a],v=I(y)/norm_factor[0][b];
                return restored_support(u,v,a,b,ambient_allowance(u,v,g,scale,9),room);
            };
            cap=I::exact(max(cap.h,support(1,0).h));
            single=I::exact(max(single.h,support(0,1).h));
            both=I::exact(max(both.h,support(1,1).h));
        }
        pair=hits>0;
        return pair;
    }
};
