#pragma once
// Try the corners of known high-label faces before a general corner
// calculation. The selection order is immaterial. Every selected
// corner has a fresh Gram test.
inline int section_tests=0,section_start=2,section_limit=6;
inline long long section_calls=0,section_vertices=0,section_cuts=0,section_next=0,section_closed=0;
struct SectionCorner{
    const Star& r;
    Data& d;
    Vec hint{};
    int limit=0,trials=0;
    vector<int> seen{};
    bool check(int mask,int marked){
        if(countbits(mask)!=n||limit>=section_limit||d.size()>30000)return false;
        for(int j:seen)if(j==mask)return false;
        seen.push_back(mask);
        Index ids{};
        int lost=all&~mask;
        AXIS(i)ids[i]=i;
        EACH(j,mask&~all){int i=first(lost);lost^=bit(i);ids[i]=j;}
        Shift q(r,ids);
        if(!q.valid)return false;
        ++limit;++section_vertices;
        int vacancy=0;
        AXIS(i)if(!(marked&bit(ids[i]))){
            bool open=true;
            for(auto& w:q.ext)if((w.v[i]/q.length[i]).h>=w.s.l){open=false;break;}
            if(open)vacancy|=bit(i);
        }
        Data extras;
        q.add(extras,1,{},1);
        q.rows(extras,nullptr,&hint);
        d.append(extras);
        if(d.exclude(&hint)){++section_cuts;return true;}
        if(section_tests<2||!vacancy||trials>=section_limit)return false;
        Data base=d.shortlist(hint);
        EACH(i,vacancy){
            if(trials++>=section_limit||stop_now())return false;
            ++section_next;
            Continuation c(q,d,base,i);
            if(!c.visit(0,0,0)){++section_closed;return true;}
        }
        return false;
    }
    bool choose(int marked){
        if(limit>=section_limit)return false;
        int mask=marked,remaining=0;
        for(int i=0;i<r.total;++i)if(!(marked&bit(i))){
            bool orth=true;
            EACH(j,marked)if(r.angles[i][j].h)orth=false;
            if(!orth)continue;
            if(i<n)mask|=bit(i);
            else remaining|=bit(i);
        }
        if(countbits(mask)==n)return check(mask,marked);
        if(countbits(mask)==n-1)EACH(j,remaining)if(check(mask|bit(j),marked))return true;
        return false;
    }
    bool run(){
        vector<int> pairs;
        for(int a=0;a<r.total;++a)for(int b=0;b<a;++b){
            I z=r.z[a]*r.z[b],g=r.angles[a][b];
            if(z.l>0&&g.l>=(z*cosines[section_tests==3?3:6]).l&&g.h<z.l)pairs.push_back(bit(a)|bit(b));
        }
        if(pairs.empty())return false;
        ++section_calls;
        if(d.exclude(&hint))return true;
        for(int i=0;i<int(pairs.size());++i)for(int j=0;j<i;++j)
            if(!(pairs[i]&pairs[j])&&choose(pairs[i]|pairs[j]))return true;
        for(int m:pairs)if(choose(m))return true;
        return false;
    }
};
inline bool section_cuts_at(Data& d,const List& ws){
    if(!section_tests||int(ws.size())<section_start||d.size()>30000)return false;
    Star r(ws);
    SectionCorner corner{r,d};
    return corner.run();
}
