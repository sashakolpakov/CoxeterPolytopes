#pragma once
using Word=uint64_t;
struct Set{
    vector<Word> b;
    Set():b((cells.size()+63)/64){}
    void set(int i){b[i>>6]|=Word(1)<<(i&63);}
    void clear(int i){b[i>>6]&=~(Word(1)<<(i&63));}
    bool has(int i)const{return (b[i>>6]>>(i&63))&1;}
    bool empty()const{for(Word x:b)if(x)return false;return true;}
    void intersect(const Set& a){for(size_t i=0;i<b.size();++i)b[i]&=a.b[i];}
    bool overlaps(const Set& a)const{
        for(size_t i=0;i<b.size();++i)if(b[i]&a.b[i])return true;
        return false;
    }
    bool common(const Set& a,const Set& c)const{
        for(size_t i=0;i<b.size();++i)if(b[i]&a.b[i]&c.b[i])return true;
        return false;
    }
    int size()const{
        int v=0;for(Word x:b)v+=popcount(x);return v;
    }
    template<class Fn>
    void each(Fn f)const{
        for(size_t k=0;k<b.size();++k)for(Word w=b[k];w;w&=w-1)f(int(64*k+countr_zero(w)));
    }
    vector<int> ids()const{
        vector<int> v;each([&](int i){v.push_back(i);});return v;
    }
};
struct Supports{
    array<Set,N> axes;
    vector<Set> link;
    Set active;
    Supports(const vector<int>& live):link(cells.size()){
        for(int i:live){
            active.set(i);
            const Wall& a=cells[i].w;
            EACH(j,a.mask)axes[j].set(i);
            for(int k:live){
                if(k>=i)break;
                if(pair_allowed(a,cells[k].w)){link[i].set(k);link[k].set(i);}
            }
        }
    }
    int64_t edges()const{
        int64_t cnt=0;active.each([&](int i){cnt+=link[i].size();});return cnt/2;
    }
    void drop(int i){
        active.clear(i);
        EACH(j,cells[i].w.mask)axes[j].clear(i);
        link[i].each([&](int k){link[k].clear(i);});
        link[i]=Set{};
    }
    bool covers(const Set& s,int needed)const{
        EACH(i,needed)if(!s.overlaps(axes[i]))return false;
        return true;
    }
    bool path(int i,int k)const{
        EACH(j,all^(cells[i].w.mask|cells[k].w.mask))
            if(!link[i].common(link[k],axes[j]))return false;
        return true;
    }
    bool support(Data& rows,const Set& pool,int remaining)const{
        if(!remaining)return true;
        // Lower envelopes in the *same* coordinates under alternatives.
        array<array<i64,N>,N> prices;
        EACH(i,remaining)prices[i].fill(unit+1);
        pool.each([&](int k){
            const Wall& w=cells[k].w;
            EACH(i,w.mask&remaining)AXIS(j)prices[i][j]=min(prices[i][j],w.minJ[j].l);
        });
        AXIS(j){
            i64 h=0;EACH(i,remaining)h=max(h,prices[i][j]);
            if(h>unit)return false;
            rows.add(U[j],I::exact(h));
        }
        return true;
    }
    bool prune(bool with_pairs,bool deep){
        bool changed=false;
        for(int i:active.ids()){
            const Wall& a=cells[i].w;
            if(!covers(link[i],all^a.mask)){drop(i);changed=true;continue;}
            Data d=cells[i].rows;
            if(!support(d,link[i],all^a.mask)||d.exclude()){drop(i);changed=true;continue;}
            for(int k:link[i].ids()){
                if(k>=i)break;
                auto fail=[&]()->bool{
                    if(!path(i,k))return true;
                    if(!with_pairs)return false;
                    const Wall& b=cells[k].w;
                    Data rows=d;
                    b.add(rows,deep?2:1);
                    pair_rows(rows,a,b);
                    if(deep){
                        Set pool=link[i];pool.intersect(link[k]);
                        if(!support(rows,pool,all^(a.mask|b.mask)))return true;
                    }
                    return rows.exclude();
                };
                if(fail()){link[k].clear(i);link[i].clear(k);changed=true;}
            }
        }
        return changed;
    }
    void filter(){
        cout<<"angles "<<active.size()<<" edges "<<edges()<<" seconds "<<elapsed()<<endl;
        for(int k=0;k<passes;++k){
            bool pairs=(phase>=2&&k==1)||(phase>=3&&k==2);
            bool changed=prune(pairs,k==2);
            cout<<"support "<<k<<" cells "<<active.size()<<" edges "<<edges()<<" seconds "<<elapsed()<<endl;
            if(!changed&&k>=min(phase-1,2))break;
        }
    }
};
