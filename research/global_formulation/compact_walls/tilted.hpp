#pragma once
// Ask for a price near the end of one of the coordinate intervals.
// Retain the part of the price which does not use the test inequality.
// That part bounds all coordinates of every original solution.
inline int tilts=0,tilt_size=32,tilt_start=1;
inline long long tilt_tries=0,tilt_direct=0,tilt_cross=0,tilt_totals=0;
inline bool tilted_prices(const Data& d,const Vec& hint,Vec& X,Vec* normal=nullptr){
    if(!tilts||d.impossible)return !d.impossible;
    int saved=thin;
    if(tilt_size)thin=tilt_size;
    Data part=d.shortlist(hint);thin=saved;
    int m=part.size();
    if(m<2||m>1200)return true;
    vector<i64> prices(m+1);
    // The approximate solution only decides what to try first.
    AXIS(i){
        I x=dotI(U[i],hint);
        if(x.l<X[i].l||x.h>X[i].h)continue;
        for(int sign:{1,-1}){
            i64 pivot=sign>0?x.h:-x.l;
            for(int k=0;k<tilts;++k){
                // Re-evaluate the proposal after the preceding price
                // has tightened the opposite side of the same interval.
                pivot=max(pivot,sign>0?X[i].l:-X[i].h);
                i64 end=sign>0?X[i].h:-X[i].l;
                if(end<=pivot+unit/4096)break;
                i64 at=pivot+(end-pivot)*(k?3:4)/5;
                auto size=part.rows.size();
                part.add(I(sign)*U[i],I::exact(at));
                if(part.impossible){
                    if(sign>0)X[i].h=at;
                    else X[i].l=-at;
                    part.impossible=false;continue;
                }
                if(part.size()==m)break;
                ++tilt_tries;
                fill(prices.begin(),prices.end(),0);
                propose_prices(part.rows.data(),m+1,prices.data(),1.2);
                bool cut=part.verify(prices);
                part.rows.resize(size);
                if(cut){
                    ++tilt_direct;
                    if(sign>0)X[i].h=at;
                    else X[i].l=-at;
                }else pivot=at;
                if(!prices[m])continue;
                prices[m]=0;
                if(part.verify(prices))return false;
                Vec y{},f{};f.fill(I::raw(0,unit));
                part.cap(prices,y,normal?&f:nullptr);
                AXIS(j){
                    if(X[j].l<y[j].l||X[j].h>y[j].h){
                        ++tilt_totals;tilt_cross+=i!=j;
                    }
                    if(!cross_interval(X[j],y[j]))return false;
                    if(normal&&!cross_interval((*normal)[j],f[j]))return false;
                }
            }
        }
    }
    return true;
}
