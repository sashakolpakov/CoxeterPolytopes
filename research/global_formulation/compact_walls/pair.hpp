#pragma once
// Prices valid independently of the labels at the two opposite walls.
// For a pair of distinct closing walls, the displacement y is between
// their two projected directions. Its two scalar products with the
// original unit duals are bounded by the larger of r_i and r_j.
inline I released_price(I k){
    k=k.lo();
    if(k.l<=0||k.l>=unit)return 0;
    I a2=(1-k)/(1+k),u=root(k),v=1-a2;
    I old=(1+k)*root(k/(1+root(pos(1-square(k)))));
    I relaxed=v/(u+root(pos(a2*k+v*square(1-u))));
    I reverse=I(1)/(1+root((1-k)/2));
    I b=I::exact(min(relaxed.l,reverse.l));
    return I::exact(max(old.l,((1+k)*b).l));
}
inline I released_slope(I k,I t){
    I slope=(t/(1+k)).hi();
    if(k.l>=unit/50&&k.h<unit){
        I a=root(pos((1-k)/(1+k))),price=released_price(k);
        if(price.l>0)slope=I::exact(min(slope.h,((1-a)/price).h));
    }
    return slope;
}
inline Mat distinct_price,disjoint_price;
inline void init_pair_prices(){
    AXIS(i)for(int j=0;j<i;++j){
        I k=(U[i][j]/roots[j]).lo();
        if(!k.l)continue;
        assert(k.l>0&&k.h<unit);
        I p=2-root(2*(1-k));
        I D=1-square(k);
        i64 a=root(k).l;
        for(int step=1;step<=256;++step){
            i64 b=root(k).l+(unit-root(k).l)*step/256;
            I t=I::exact(a),u=I::exact(b);
            // (1-t^2)*(t^2-k^2)/t^2 is decreasing on [sqrt(k),1].
            // The first endpoint may round just below sqrt(k).
            I r=step==1?square(1-k)/D:pos((1-square(t))*(square(t)-square(k)))/(D*square(t));
            I price=(1+k)*(1-root(r))/u;
            if(price.l<p.l)p=price;
            a=b;
        }
        distinct_price[i][j]=distinct_price[j][i]=p.lo();
        I h=root(1-k)/(root(1+k)+root(2));
        I l=(1+k)*root((1-h)/(1+h));
        disjoint_price[i][j]=disjoint_price[j][i]=l.lo();
    }
}
inline bool force_pair=true;
inline void split_rows(Data& rows,int group){
    if(force_pair)EACH(i,group)EACH(j,all^group)if(distinct_price[i][j].l>0)
        rows.add(U[i]+U[j],distinct_price[i][j]);
}
