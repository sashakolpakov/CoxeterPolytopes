#pragma once
// All orders of orthogonal elimination yield the same partial norm.
// Optimize the chord of a sum of squares over those orders. Only the
// selected path is used, and is evaluated again on the interval grid.
inline int face_frames=0,ff_period=1;
inline long long ff_seen=0,ff_chords=0,ff_orders=0,ff_terms=0,ff_products=0,ff_blocks=0;
struct PartialFrame{
    struct Direction{
        Vec v{},r{};
        bool ok=false;
        void init(int S,int i){
            const auto& c=res[S].C[i];
            if(c[i].l<=unit/4)return;
            I h=root(c[i]);
            v=(I(1)/h)*c;
            EACH(j,all^S)r[j]=roots[j]*dotI(G[j],v,S);
            r[i]=roots[i]/h;
            ok=true;
        }
    };
    static const Direction& get(int S,int i){
        static vector<array<Direction,N>> cache(1<<n);
        auto& a=cache[S][i];
        if(!a.ok)a.init(S,i);
        return a;
    }
    const Vec& X;
    const Vec& f;
    const Vec& at;
    int keep;
    I bound;
    Mat M{};
    I at_value;
    PartialFrame(const Vec& X,const Vec& f,const Vec& at,int keep,I bound):
        X(X),f(f),at(at),keep(keep),bound(bound){
        AXIS(i)AXIS(j){
            I removed=keep&bit(i)&&keep&bit(j)?res[keep].C[i][j]:I(0);
            M[i][j]=C[i][j]-removed;
        }
        at_value=dotI(at,matvec(M,at));
    }
    // v is supported in S. In the old dual coordinates only i and
    // the complement of S occur, since G_SS v_S=e_i/sqrt(C^S_ii).
    bool range(const Direction& a,int S,int i,I& result)const{
        I u=dotI(a.v,f,S),w=dotI(a.r,X,(all^S)|bit(i));
        result=I::raw(0,unit);
        result.l=max({result.l,u.l,w.l});
        result.h=min({result.h,u.h,w.h});
        return result.l<=result.h;
    }
    void optimal(Data& d)const{
        struct Path{double score;int i;};
        static vector<Path> paths(1<<n);
        int free=all^keep;
        paths[keep]={0.,-1};
        // Increasing subsets of free. A child always has smaller mask.
        for(int extra=(-free)&free;extra;extra=(extra-free)&free){
            int S=keep|extra;
            auto& best=paths[S];best={1.e90,-1};
            EACH(i,extra){
                auto& a=get(S,i);
                if(!a.ok||paths[S^bit(i)].score>1.e80)continue;
                I z;
                if(!range(a,S,i,z)){d.impossible=true;return;}
                double v=dotI(a.v,at,S).mid(),l=z.lo().mid(),h=z.hi().mid();
                double score=paths[S^bit(i)].score+(l+h)*v-l*h;
                if(score<best.score)best={score,i};
            }
        }
        if(paths[all].i<0)return;
        Vec v{};I b=bound;
        for(int S=all;S!=keep;){
            int i=paths[S].i;assert(i>=0&&((S^keep)&bit(i)));
            auto& a=get(S,i);
            I z;
            if(!range(a,S,i,z)){d.impossible=true;return;}
            b+=z.lo()*z.hi();
            EACH(j,S)v[j]+=(z.lo()+z.hi())*a.v[j];
            S^=bit(i);++ff_terms;
        }
        d.add(v,b);++ff_orders;
    }
    void mixed(Data& d,const ThroughFace& face)const{
        Vec row{};I b=bound;
        EACH(i,face.active){
            const auto& p=face.proj[i];I z=dotI(p,f);
            I x=X[i].lo(),y=X[i].hi(),l=z.lo(),h=z.hi();
            // Pick one of the two valid product majorants at the hint.
            double a=dotI(p,at).mid(),c=dotI(U[i],at).mid();
            if((y-x).mid()*a+(l-h).mid()*c>(l*y-h*x).mid()){l=h;y=x;}
            row=row+roots[i]*(l*U[i]+y*p);
            b+=roots[i]*l*y;
        }
        d.add(row,b);++ff_chords;
    }
    void run(Data& d,const ThroughFace* face,bool audit=false)const{
        if(face)mixed(d,*face);
        if(!audit&&at_value.l>bound.h+unit/64)return;
        if((face&&face_frames>=2)||(!face&&face_frames>=3)||audit)optimal(d);
        if(!face||d.impossible||(!audit&&(!multiply||face_frames<4||at_value.l>=bound.h)))return;
        ProductUpper test(at,f,M);
        test.prepare(d,X);
        test.fit(.94*(bound-at_value).mid());
        if(test.impose(d,bound,audit))++ff_products;
    }
};
inline void face_supports(Data& d,const Vec& X,const Vec& f,const Vec& at,int size){
    if(!face_frames||!prior||d.impossible||++ff_seen%ff_period)return;
    AXIS(i)if(f[i].l<0||f[i].h>unit||X[i].l<0||X[i].h>unit||
               at[i].l<0||at[i].h>unit||C[i][i].h>300*unit)return;
    ++ff_blocks;
    for(auto& face:through){
        PartialFrame cut(X,f,at,all^face.active,face.floor);
        cut.run(d,&face);
        if(d.impossible)return;
    }
    if(face_frames>=3&&(n<=7||size>=n-2))
        PartialFrame(X,f,at,0,fracI(prior,10000)).run(d,nullptr);
}
