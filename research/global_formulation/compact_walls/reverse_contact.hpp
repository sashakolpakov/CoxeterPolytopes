#pragma once
// A new opposite imposes a spectrum on the original dotted variables,
// too. Solve each of these monotone equations back in the original
// parameter. The restrictions below are local to this trial opposite.
inline long long rc9_uses=0,rc9_clean=0,rc9_changes=0,rc9_empty=0,rc9_rows=0;
struct ReverseContact{
    const Star& r;
    int a;
    Vec beta{},v{};
    I s2;
    bool ready=false;
    explicit ReverseContact(const Star& r,int a):r(r),a(a){
        if(fold||r.z[a].h>2*unit||r.s[a].h>32*unit)return;
        AXIS(i){
            beta[i]=pos(r.angles[a][i]);
            if(beta[i].h>12*unit)return;
        }
        v=matvec(C,beta);
        AXIS(i){
            if(v[i].h>192*unit)return;
            ProjectionSteps::intersect(v[i],r.v[a][i]);
        }
        s2=square(pos(r.s[a]));
        ProjectionSteps::intersect(s2,pos(dotI(beta,v)-square(r.z[a])));
        ready=true;
    }
    Range support(int m)const{
        const Wall& w=*r.source[m];
        Range out(w.y.l,w.y.h);
        if(!ready||!w.p->dotted||w.y.h<=w.y.l+1)return out;
        int i=w.anchor;
        I P=pos(v[i]),K=pos(1-w.p->q),L=pos(dotI(w.p->residual,beta));
        if(K.l<=unit/8192||L.h>24*unit||C[i][i].h>128*unit)return out;
        I H=K*s2,delta=C[i][i]*s2-square(P);
        ++rc9_uses;
        int S=all^bit(i);
        // Delete the current axis before taking the projected norm.
        // The two expressions have different dependency losses.
        I direct=C[i][i]*(dotI(beta,matvec(res[S].C,beta,S),S)-square(r.z[a]));
        ProjectionSteps::intersect(delta,direct);
        if(delta.h<=0)return {};
        I g=r.angles[a][m],b=r.z[a]*r.z[m];
        int first=(P.zero()&&L.zero()?3:2),last=cutoff+1;
        while(first<=cutoff&&g.l>(cosines[first]*b).h)++first;
        while(last>=first&&g.h<(cosines[last]*b).l)--last;
        if(first>last)return {};
        auto boundary=[&](int j,bool upper){
            I p=L+cosines[j]*r.z[a];
            return positive_root(H+square(p),P*p,delta,upper);
        };
        out.hi=min(out.hi,boundary(first,true));
        if(last<=cutoff)out.lo=max(out.lo,boundary(last,false));
        return out;
    }
    bool apply(Data& rows,int hidden=-1,bool verify=false)const{
        if(!ready)return true;
        for(int m=n;m<a;++m)if(!r.omit[m]&&m!=hidden&&r.source[m]){
            const Wall& w=*r.source[m];
            if(!w.p||!w.p->dotted)continue;
            Range range=support(m);
            if(verify){
                ++rc9_clean;
                if(range.empty()||range.hi<w.y.l||range.lo>w.y.h)
                    throw domain_error("reverse contact removed an observed wall");
            }
            if(range.empty()){++rc9_empty;return false;}
            if(range.lo==w.y.l&&range.hi==w.y.h)continue;
            ++rc9_changes;
            Wall reduced(*w.p,range.iv());
            if(!reduced.possible)return false;
            int before=rows.size();
            reduced.add(rows,0);
            rc9_rows+=rows.size()-before;
        }
        return !rows.impossible;
    }
};
