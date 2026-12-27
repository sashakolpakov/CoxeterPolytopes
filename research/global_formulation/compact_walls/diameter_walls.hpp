#pragma once
// Only in the ambient near-diameter calculation. All wall caps used
// here first hold at EVERY centre. Restrict the timelike square of
// the same original vector by distances visible in the current star.
inline long long dmt_calls=0,dmt_raised=0,dmt_local=0;
inline int dmt_peak=0;
inline bool use_diameter(){
    return near_diameter&&!fold&&(n==9||n==10)&&energy_limit==10000&&prior>0;
}
struct DiameterFloor{
    I gap=1;
    I cap;
    explicit DiameterFloor(I bound):cap(bound){}
    // If C >= numerator/denominator for the diameter cosine, take the
    // centre sufficiently near an endpoint so that cosh(R) > C/1.0001.
    void bound(I numerator,I denominator){
        if(numerator.l<=0||denominator.h>=numerator.l||denominator.h<0)return;
        I d=square(fracI(10001,10000)*denominator.hi()/numerator.lo());
        if(d.h<gap.h)gap=d.hi();
    }
    void wall(I s,I z){bound(s,z*cap);}
    int floor()const{return int(i128(unit-gap.h)*10000/unit);}
    // The pair of incident old walls i,j with a multiple bond has
    // projection cost <= 1-B. Use this on the centre of a comparison,
    // first with only one known height, then with both.
    void pair(I x,I y,I cosine,I z,I ridge){
        if(cosine.l<=unit/2||cosine.h>=unit||x.l<0||y.l<0)return;
        I full=square(x.lo())+square(y.lo())+2*cosine.lo()*x.lo()*y.lo();
        bound(root(full),z*root(pos(ridge*(1-square(cosine.lo())))));
    }
    void initial(const vector<Wall>& walls,I ridge){
        Vec old{};AXIS(i)old[i]=cap;
        AXIS(i)EACH(j,graph[i])if(old_labels[i][j]>=4){
            I c=-G[i][j];
            I smaller=root(pos(ridge*(1-square(c.lo()))));
            if(smaller.h<old[i].h)old[i]=smaller.hi();
        }
        for(const Wall& w:walls){
            wall(w.s,w.z);
            EACH(j,w.p->multiple)if(w.p->m[j]>=4)
                pair(w.s,0,w.p->b[j],w.z,ridge);
            EACH(i,w.mask){
                // At the endpoint of axis i, the released old wall
                // has unscaled height sinh(L)/length[i].
                I a=w.A[i],s=w.s;
                I sigma=w.project(all^bit(i)).sigma;
                if(sigma.h<=0||a.h<=0)continue;
                I den=root(sigma.hi());
                bound(a,den);
                bound(s,den*old[i]*roots[i]);
                if(a.l<=0)continue;
                // Heights of the other walls there, without dividing
                // by the possibly tiny last pivot.
                for(const Wall& v:walls)if(&v!=&w)
                    bound(a*v.s-s*v.A[i],den*v.z*cap);
            }
        }
    }
    int improve(int previous){
        ++dmt_calls;int b=floor();
        if(b>previous){++dmt_raised;dmt_peak=max(dmt_peak,b);}
        return max(previous,b);
    }
};
struct DiameterScope{
    int saved;
    explicit DiameterScope(const vector<Wall>& walls):saved(prior){
        if(use_diameter()&&!walls.empty()){
            DiameterFloor rule(fracI(height_per_mille,1000));
            rule.initial(walls,1-radius_floor(n-2));
            prior=rule.improve(saved);
        }
    }
    ~DiameterScope(){prior=saved;}
};
