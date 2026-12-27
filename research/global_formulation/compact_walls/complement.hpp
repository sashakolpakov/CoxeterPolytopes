#pragma once
// If the released plane has squared projection >=b^2, its orthogonal
// complement has squared projection <=e-b^2. Project onto the span of
// the complementary old normals. This is an additional PSD test.
inline int complements=0;
inline long long complementary_rows=0;
inline bool plane_cuts(Data& d,const Mat& costs,const Vec& hint,const Vec& X){
    bool changed=false;
    Vec proposed=matvec(U,hint);
    AXIS(i)for(int j=0;j<i;++j){
        I b=costs[i][j];
        if(!b.l)continue;
        I k=pos(U[i][j]/roots[j]);
        I top=fracI(energy_limit,10000)-square(b);
        if(top.h<=0){d.impossible=true;return true;}
        // The approximate point only selects which valid rows to add.
        double t=k.mid();
        double u=proposed[i].mid(),v=proposed[j].mid(),h=b.mid();
        if(t<1&&(u*u+v*v-2*t*u*v)>=(h*h+.0005)*(1-t*t))continue;
        int S=all^bit(i)^bit(j);
        if(complements>=1){
            Vec a=matvec(res[S].C,hint,S);
            I q=pos(dotI(a,hint,S));
            if(q.h>top.l){
                d.add(-a,-root(pos(top*q)));
                ++complementary_rows;changed=true;
            }
        }
        if(complements>=2){
            Data tmp;
            angle_rows(tmp,i,j,b,X[i],X[j]);
            if(tmp.impossible){d.impossible=true;return true;}
            for(int r=0;r<tmp.size();++r){
                auto first=tmp.rows.begin()+r*(n+1);
                double slack=-double(first[n]);
                AXIS(l)slack+=first[l]*hint[l].mid();
                if(slack<0){
                    d.rows.insert(d.rows.end(),first,first+n+1);
                    ++complementary_rows;changed=true;
                }
            }
        }
    }
    return changed;
}
inline bool complement(Data& d,const Mat& costs){
    for(int i=0;i<cap_rounds;++i){
        Vec xi{},X{};
        if(d.exclude(&xi,nullptr,&X))return false;
        if(!plane_cuts(d,costs,xi,X))return true;
    }
    return !d.exclude();
}
