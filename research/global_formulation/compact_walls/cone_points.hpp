#pragma once
// All points certified solely by positive combinations of known normals
// and the original vertex. Floating Schur complements only choose subsets.
inline int point_pass=0,point_cap=36,point_work=32000,point_trace=0;
inline int point_stage=0,point_history=0;
inline long long point_visits=0,point_offers=0,point_exact=0,point_kills=0;
inline long long point_remembered=0;
struct ConePoints{
    struct Box{
        double g[XN][XN],h[XN];
    };
    struct Pick{
        double margin=0;
        int mask=0,source=-1;
        bool operator<(const Pick& b)const{return margin<b.margin;}
    };
    struct Word{
        int old=0;
        vector<int> added;
        int source=-1,closing=0;
    };
    static inline vector<Word> saved;
    const Star& r;
    int end;
    I entries[XN][XN]{};
    Form f[XN]{};
    int active=0,work=0;
    vector<Pick> batch;
    Box initial{};
    ConePoints(const Star& r,const Vec& hint):r(r),end(r.total){
        if(end>=XN)throw domain_error("long point list");
        for(int j=0;j<=end;++j){
            if(j<end&&(r.omit[j]||r.z[j].l<unit/1024||r.s[j].h>96*r.z[j].l))continue;
            f[j]=j==end?Form{1,{}}:(I(1)/r.z[j])*Form{r.s[j],r.v[j]};
            initial.h[j]=max(0.,f[j].eval(hint).mid());
            initial.g[j][j]=j==end?-1:1;
            entries[j][j]=j==end?-1:1;
            EACH(k,active){
                I g=j==end?r.s[k]/r.z[k]:snap(r.angles[j][k]/(r.z[j]*r.z[k]));
                entries[j][k]=entries[k][j]=g;
                initial.g[j][k]=initial.g[k][j]=-g.mid();
            }
            active|=bit(j);
        }
    }
    // A word records just which actual normals to test again.
    Word word(const Pick& a)const{
        Word t;
        t.old=a.mask&all;
        EACH(k,a.mask&~all)t.added.push_back(r.source[k]->mask);
        if(a.source<end){
            if(a.source<n)t.source=a.source;
            else t.closing=r.source[a.source]->mask;
        }
        return t;
    }
    Pick lookup(const Word& w)const{
        auto find=[&](int mask){
            for(int i=n;i<end;++i)if(r.source[i]->mask==mask)return i;
            return -1;
        };
        int S=w.old;
        for(int tag:w.added){
            int i=find(tag);
            if(i<0)return {};
            S|=bit(i);
        }
        int j=w.closing?find(w.closing):w.source>=0?w.source:end;
        if(j<0||(S&bit(j))||((S|bit(j))&~active))return {};
        return {1,S,j};
    }
    void propose(int mask,int source,double margin){
        if(!isfinite(margin)||margin<-.0002||point_cap<1)return;
        ++point_offers;
        if(int(batch.size())>=point_cap){
            if(margin<=batch.front().margin)return;
            pop_heap(batch.begin(),batch.end());batch.pop_back();
        }
        batch.push_back({margin,mask,source});
        push_heap(batch.begin(),batch.end());
    }
    void walk(const Box& parent,int rest,int mask,int rank){
        if(work>=point_work||rank>=n)return;
        Box next;
        // Descending order visits subsets with the new normals first.
        for(int i=end-1;i>=0;--i)if(rest&bit(i)){
            if(mask&&i>=first(mask))continue;
            double pivot=parent.g[i][i];
            if(!(pivot>1.e-7))continue;
            if(++work>point_work)return;
            int left=rest^bit(i),S=mask|bit(i);
            EACH(j,left){
                double x=-parent.g[j][i]/pivot;
                next.h[j]=parent.h[j]+x*parent.h[i];
                EACH(k,left&(bit(j+1)-1)){
                    double t=parent.g[j][k]+x*parent.g[i][k];
                    next.g[j][k]=next.g[k][j]=t;
                }
                if(!(x>0))continue;
                double a=-next.g[j][j];
                if(!(a>1.e-10))continue;
                double err=next.h[j]-sqrt(a);
                if(j!=end){
                    double second=(next.h[j]+a*initial.h[j]-sqrt(a*(1+a)))/(1+a);
                    err=max(err,second);
                }
                propose(S,j,err);
            }
            walk(next,left,S,rank+1);
            if(work>=point_work)return;
        }
    }
    // Repeat the chosen projection in outward arithmetic, proving
    // sphericity by positive pivots. All skipped choices weaken the test.
    bool certify(Data& d,const Pick& a)const{
        int j=a.source;
        if(j<0||a.mask&bit(j)||countbits(a.mask)>n)return false;
        Index ids{};int cnt=0;
        EACH(i,a.mask)ids[cnt++]=i;
        Mat inverse{};Vec v{};
        for(int l=0;l<cnt;++l){
            int i=ids[l],prefix=bit(l)-1;
            Vec c{};
            for(int k=0;k<l;++k)c[k]=entries[i][ids[k]];
            Vec b=matvec(inverse,c,prefix);
            I pivot=1-dotI(c,b,prefix);
            if(pivot.l<unit/2000)return false;
            b[l]=1;
            for(int k=0;k<=l;++k)for(int h=0;h<=k;++h){
                I t=inverse[k][h]+b[k]*b[h]/pivot;
                if(t.h>1000*unit)return false;
                inverse[k][h]=inverse[h][k]=t;
            }
            v[l]=entries[i][j];
            if(v[l].h>100*unit)return false;
        }
        Vec y=matvec(inverse,v,bit(cnt)-1);
        I b=0;Form h=f[j];
        for(int i=0;i<cnt;++i){
            if(y[i].h>2500*unit)return false;
            b+=y[i]*v[i];h=h+y[i].lo()*f[ids[i]];
        }
        I t=b-entries[j][j];
        if(t.l<=0||t.h>4500*unit)return false;
        h.at_most(d,root(t));
        if(j!=end)(h+t.lo()*f[j]).at_most(d,root(t*(1+t)));
        ++point_exact;
        return true;
    }
    bool separate(Data& d,bool recall){
        vector<Pick> proved;
        int before=d.size();
        if(recall){
            for(auto& w:saved){
                auto a=lookup(w);
                if(certify(d,a))++point_remembered;
            }
            return before!=d.size()&&d.exclude();
        }
        walk(initial,active,0,0);
        point_visits+=work;
        sort(batch.rbegin(),batch.rend());
        for(auto& a:batch)if(certify(d,a))proved.push_back(a);
        if(point_trace>1)
            cout<<" complete cone work "<<work<<" proposed "<<batch.size()
                <<" rows "<<d.size()-before<<endl;
        if(before==d.size()&&!d.impossible)return false;
        if(!d.exclude())return false;
        if(point_history)saved.clear();
        for(auto& a:proved){
            if(point_history&&int(saved.size())<point_history)saved.push_back(word(a));
            if(point_trace)cout<<" complete cone point "<<a.mask<<" from "<<a.source<<" gap "<<a.margin<<endl;
        }
        return true;
    }
};
inline bool cone_points(Data& d,const vector<Wall>& list,bool recall=false){
    if(!point_pass||d.size()>40000||(recall&&ConePoints::saved.empty()))return false;
    Vec hint{};
    if(d.exclude(&hint))return true;
    Star r(list);
    ConePoints test(r,hint);
    if(!test.separate(d,recall))return false;
    ++point_kills;
    return true;
}
