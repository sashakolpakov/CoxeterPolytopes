#pragma once
// Whenever all pairwise meetings are known in the simply laced tail,
// the entire diagram has to be spherical. For two replacements the
// retained contacts are independent of the two continuous distances.
#include <unordered_map>
inline int linkage=0;
// A branch restricts a pair only after both opposites are selected.
// Lower and upper are label indices. Zero is an absent bound.
inline Marks lower_label[N]{},upper_label[N]{};
inline int contact_split=0;
inline long long labeled=0;
inline bool restricted(int a,int b){return lower_label[a][b]||upper_label[a][b];}
inline bool within(int i,int j,int m){
    return m>=lower_label[i][j]&&(!upper_label[i][j]||m<=upper_label[i][j]);
}
inline I with_label(I d,I z,int i,int j){
    if(d.h<0||!restricted(i,j))return d;
    int a=lower_label[i][j],b=upper_label[i][j];
    if(a){
        I low=(flag_tail&&a>3)?I(1):cosines[a];
        d.l=max(d.l,(low*z).l);
    }
    if(b)d.h=min(d.h,(cosines[b]*z).h);
    return d.l>d.h?I(-1):d;
}
inline long long checked_links=0,bad_links=0;
template<size_t M> inline bool positive_forest(const array<int,M>& a,int rest=all){
    while(rest){
        int seed=first(rest),group=0,pending=bit(seed),branch=-1,twice=0;
        while(pending){
            int i=first(pending);group|=bit(i);
            pending=(pending|a[i])&~group;
            int d=countbits(a[i]);
            if(d>3)return false;
            if(d==3){
                if(branch>=0)return false;
                branch=i;
            }
            twice+=d;
        }
        if(twice!=2*(countbits(group)-1))return false;
        if(branch>=0){
            int v[3]{},k=0;
            EACH(j,a[branch]){
                int p=branch,q=j,len=2;
                while(a[q]&~bit(p)){
                    int t=first(a[q]&~bit(p));
                    p=q;q=t;++len;
                }
                v[k++]=len;
            }
            int x=v[0],y=v[1],z=v[2];
            if(x*y+x*z+y*z<=x*y*z)return false;
        }
        rest&=~group;
    }
    return true;
}
#include "affine.hpp"
inline int permitted_links(const Wall& a,const Wall& b){
    if(!flag_tail){
        if(linkage>=3&&n+2<=N&&!(a.mask&b.mask))return Forbidden::alternatives(a,b);
        return 31;
    }
    if(!linkage||a.anchor==b.anchor)return 3;
    int i=a.anchor,j=b.anchor,retained=all^bit(i)^bit(j);
    int u=a.p->contact&retained,v=b.p->contact&retained;
    uint64_t key=(((uint64_t(i)*N+j)<<N|u)<<N)|v;
    static unordered_map<uint64_t,int> answers;
    if(auto it=answers.find(key);it!=answers.end())return it->second;
    Marks t=graph;
    EACH(k,retained)t[k]&=retained;
    t[i]=u;t[j]=v;
    EACH(k,u)t[k]|=bit(i);
    EACH(k,v)t[k]|=bit(j);
    int allowed=0;
    if(positive_forest(t)){
        allowed=1;t[i]|=bit(j);t[j]|=bit(i);
        if(positive_forest(t))allowed|=2;
    }
    ++checked_links;
    bad_links+=allowed!=3;
    return answers[key]=allowed;
}
inline I supported_interval(I d,const Wall& a,const Wall& b){
    if(!linkage||d.h<0||a.mask&b.mask)return d;
    I z=a.z*b.z;
    if(d.l>=z.h)return d;
    int allow=permitted_links(a,b);
    i64 lo=d.h+1,hi=-1;
    auto keep=[&](I cell){
        if(cell.h<d.l||cell.l>d.h)return;
        lo=min(lo,max(cell.l,d.l));
        hi=max(hi,min(cell.h,d.h));
    };
    if(allow&1)keep(0);
    if(allow&2)keep(cosines[3]*z);
    if(!flag_tail)for(int j=4;j<=cutoff;++j){
        if(j<=6&&!(allow&bit(j-2)))continue;
        I p=cosines[j]*z;
        if(p.l>d.h)break;
        keep(p);
    }
    i64 left=flag_tail?z.l:(cosines[cutoff+1]*z).l;
    if(left<=d.h)keep(I::raw(left,d.h));
    return hi<lo?I(-1):I::raw(lo,hi);
}
