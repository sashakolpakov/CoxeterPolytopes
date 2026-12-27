#pragma once
#include "many_links.hpp"
inline long long complete_links=0,rejected_links=0;
inline bool all_links(const vector<Wall>& ws){
    if(linkage>=4&&!MildContacts().run(ws))return false;
    if(!flag_tail||linkage<2||ws.size()<3)return true;
    Marks meet{},joined{},touch{};
    int mask=0;
    for(int k=0;k<int(ws.size());++k){
        auto& a=ws[k];int i=a.anchor;
        mask|=bit(i);touch[i]=a.p->contact;
        for(int l=0;l<k;++l){
            auto& b=ws[l];int j=b.anchor;
            I d=contact(a,b);
            if(d.h<0)return false;
            if(d.h>=(a.z*b.z).l)continue;
            meet[i]|=bit(j);meet[j]|=bit(i);
            if(d.l>0){joined[i]|=bit(j);joined[j]|=bit(i);}
        }
    }
    // Any subcollection with all pairwise meetings forced, together
    // with all unremoved old walls, has a common point. Test the least
    // possible graph by dropping uncertain simple bonds.
    auto verify=[&](int selected){
        ++complete_links;
        Marks a{};
        int rest=all^selected;
        EACH(i,rest)a[i]=graph[i]&rest;
        EACH(i,selected){
            int arms=touch[i]&rest;
            a[i]=arms|(joined[i]&selected);
            EACH(j,arms)a[j]|=bit(i);
        }
        if(!positive_forest(a)){++rejected_links;return false;}
        return true;
    };
    auto expand=[&](auto&& self,int group,int rest)->bool{
        if(countbits(group)>=3&&!verify(group))return false;
        while(rest){
            int i=first(rest);rest^=bit(i);
            if(!self(self,group|bit(i),rest&meet[i]))return false;
        }
        return true;
    };
    return expand(expand,0,mask);
}
