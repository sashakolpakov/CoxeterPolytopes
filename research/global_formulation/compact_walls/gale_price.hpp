#pragma once
// A wall missed by every old edge has nonnegative contacts with all
// n old walls. Its contacts with the known exits are fixed by the Gale
// relations. Price the resulting polytope in n variables. Only replayed
// nonnegative dyadic row combinations supply an upper bound.
inline long long gp_calls=0,gp_pivots=0,gp_prices=0,gp_splits=0,gp_gains=0;
inline long long gp_faces=0,gp_stars=0,gp_heights=0,gp_project=0,gp_threshold=0;
struct GalePrice {
    static constexpr int limit=12*N+18;
    struct Row {Vec a{}; I b;};
    Row rows[limit]{};
    int m=0;
    Vec hi{},objective{};
    I cost;
    struct Gap {Vec a{};I h,step;};
    Gap gaps[2*N]{};
    double trial[N]{};
    // For the first cutter, all original walls off the ray are
    // incident. Set up the restricted inverse and the linear form
    // for the norm of the projection to the released directions.
    int retained=0,impossible=0;
    int parts[N]{},blocks=0;
    Vec projected{},mass{},diagonal{},scale{},threshold{};
    Mat visible{};
    void geometry(const Mat& gram,const Vec& length,const Vec& ray){
        AXIS(i)if(ray[i].zero())retained|=bit(i);
        if(!retained)return;
        Mat temp{};
        if(&gram!=&G){
            int done=0;
            EACH(i,retained){
                Vec v=-matvec(temp,gram[i],done);
                I pivot=1+dotI(v,gram[i],done);
                if(pivot.l<unit/512){retained=0;return;}
                v[i]=1;done|=bit(i);
                I q=I(1)/pivot;
                EACH(j,done)EACH(k,done)temp[j][k]+=v[j]*v[k]*q;
            }
        }
        const Mat& D=&gram==&G?res[retained].C:temp;
        int remain=retained;
        while(remain){
            int todo=bit(first(remain)),mask=0;
            while(todo){
                int i=first(todo);
                todo^=bit(i);mask|=bit(i);
                EACH(j,remain&~mask)if(gram[i][j].h<0)todo|=bit(j);
            }
            parts[blocks++]=mask;remain^=mask;
        }
        ++gp_faces;
        EACH(i,all^retained){
            visible[i][i]=1;
            EACH(j,retained)
                visible[i][j]=length[i]*pos(-dotI(gram[i],D[j],retained))/length[j];
            projected=projected+hi[i]*visible[i];
        }
        EACH(j,retained){
            I d=D[j][j].lo();
            diagonal[j]=d;
            scale[j]=length[j];
            if(d.l>=4*unit){
                impossible|=bit(j);Vec z{};z[j]=1;add(z,0);
            }else{
                // beta_j^2 D_jj < 1. Any finite label above the
                // last permitted one strengthens the contradiction.
                I b=I(1)/root(d);
                for(int label=4;label<=6;++label)if((square(cosines[label])*d).l>=unit){
                    b=cosines[label-1].hi();break;
                }
                mass[j]=I(1)/(length[j]*b);
            }
        }
    }
    Mat K{};
    void add(const Vec& a,I b){
        assert(m<limit);
        Row& t=rows[m++];
        AXIS(j)t.a[j]=a[j].lo();
        t.b=b.hi();
    }
    // A dual simplex proposal. The first n rows are the implicit
    // upper bounds p[j]<=hi[j]. Nonbasic variables are initially their
    // slacks. A singular or incomplete basis is harmless.
    I price(){
        ++gp_prices;
        double a[limit+N+1][N+1],maxval=0;
        int basic[limit+N]{},free[N]{};
        int r=n+m;
        AXIS(i){
            basic[i]=i;free[i]=n+i;
            AXIS(j)a[i][j]=i==j;
            a[i][n]=hi[i].mid();
            a[r][i]=objective[i].mid();
            maxval+=a[r][i]*a[i][n];
        }
        a[r][n]=maxval;
        for(int i=0;i<m;++i){
            basic[n+i]=2*n+i;
            double h=rows[i].b.mid();
            AXIS(j){
                a[n+i][j]=-rows[i].a[j].mid();
                h+=a[n+i][j]*hi[j].mid();
            }
            a[n+i][n]=h;
        }
        for(int it=0;it<40;++it){
            int k=-1,b=-1;
            for(int i=0;i<r;++i)
                if(a[i][n]<-1.e-8&&(k<0||a[i][n]<a[k][n]))k=i;
            if(k<0)break;
            double ratio=1.e50;
            AXIS(j)if(a[k][j]<-1.e-8){
                double t=-max(0.,a[r][j])/a[k][j];
                if(t<ratio){ratio=t;b=j;}
            }
            if(b<0){
                // A row of the inverse basis may give an infeasibility
                // price. The replay below also pays every residual.
                for(int j=0;j<n;++j)a[r][j]+=8*a[k][j];
                break;
            }
            ++gp_pivots;
            swap(basic[k],free[b]);
            double v=1/a[k][b];a[k][b]=1.;
            for(int j=0;j<=n;++j)a[k][j]*=v;
            for(int i=0;i<=r;++i)if(i!=k&&a[i][b]){
                double t=a[i][b];a[i][b]=0;
                for(int j=0;j<=n;++j)a[i][j]-=t*a[k][j];
            }
        }
        AXIS(i)trial[i]=0;
        for(int i=0;i<r;++i)if(basic[i]<n)trial[basic[i]]=a[i][n];
        Vec residual=objective;
        I charge=0;
        AXIS(i)if(free[i]>=2*n){
            double v=a[r][i];
            if(!(v>0&&v<128.))continue;
            I w=I::exact(i64(v*unit));
            const auto& row=rows[free[i]-2*n];
            charge+=w*row.b;
            AXIS(j)residual[j]-=w*row.a[j];
        }
        AXIS(j)charge+=pos(residual[j])*hi[j];
        return charge.hi();
    }
    // If the slope is at least level, rho=1/s is at least
    // sqrt(level^2/cost-1). The Euclidean projection orthogonal
    // to U[i] has squared norm at least 1+rho^2-hi[i]^2.
    void lower(I level){
        I g=I::exact(max(unit,(square(level.lo())/cost.hi()).l));
        add(-hi,-g);
        threshold={};
        if(retained){
            add(-projected,-g);
            // Let Q' be the squared projected spatial norm. Since
            // Q' >= g, rho^2 >= g-1 + sum_j D_jj (u_j/l_j)^2.
            // A positive contact has u_j/l_j >= rho/2. Pay the
            // resulting lower bound in each gap and in the norm.
            if(g.l>unit){
                Vec a=-hi;
                EACH(j,retained&~impossible){
                    I d=diagonal[j];
                    I room=I::exact(max(unit/1024,(4-d).h));
                    I v=root((g-1)/room).lo();
                    threshold[j]=(scale[j]*v).lo();
                    a[j]+=(d*v/scale[j]).lo();
                    ++gp_threshold;
                }
                add(a,-g);
            }
            // At most one positive contact on each connected part.
            // Thus mass.u <= 1/s on each part. Use Q <= hi.u.
            for(int i=0;i<blocks;++i){
                Vec w{};EACH(j,parts[i])w[j]=mass[j];
                for(I a:{fracI(1,8),fracI(1,2)})
                    add((2*a)*w-hi,square(a)-1);
            }
        }
        AXIS(i){
            I x=pos(g-square(hi[i]));
            Vec a{},b{};
            if(retained&&!(retained&bit(i))){
                EACH(j,(all^retained)^bit(i)){
                    I h=pos(1-square(K[i][j]));
                    a=a-root(h)*visible[j];
                    b=b-(h*hi[j])*visible[j];
                }
                ++gp_project;
                add(a,-root(x));add(b,-x);
                continue;
            }
            AXIS(j)if(i!=j){
                a[j]=-root(pos(1-square(K[i][j])));
                // K[i,k]>=K[i,j]K[j,k] by deletion of j.
                // Thus A[i]>=K[i,j]A[j] for the unseen wall.
                b[j]=-pos(1-square(K[i][j]))*hi[j];
            }
            add(a,-root(x));
            add(b,-x);
        }
    }
    // Write the SAME functional at this vertex as H-tangent.
    // If X is its value on the unit duals then
    //       0 <= H-X.u <= h*rho.
    // The square of rho is bounded above by hi.u - 1.
    void heights(I H,const Vec& X,I h){
        Vec lower{},upper{};
        AXIS(i){
            lower[i]=X[i].lo();upper[i]=X[i].hi();
            if(absI(X[i]).h>2*unit)return;
        }
        add(lower,H.hi());
        for(I t:{fracI(1,16),fracI(1,4),fracI(1,2),I(1)})
            add(-(2*t)*upper-h*hi,h*(square(t)-1)-2*t*H.lo());
        ++gp_heights;
    }
    // Each old or known contact is either zero or >=rho/2 after
    // undoing the fixed scale of its normal. A trial point is only
    // used to choose which gap to split. Test both sides of the gap.
    I disjunction(int todo,I top,I goal,int depth){
        I here=price();
        if(here.h<top.h)top=here;
        if(top.h<=goal.h||!depth||!todo)return top;
        for(int j=0;j<blocks;++j){
            int i=-1;
            EACH(k,parts[j])if(trial[k]>1.e-6){
                if(i<0){i=k;continue;}
                ++gp_stars;
                Vec a{},b{};a[i]=1;
                EACH(h,parts[j]^bit(i))b[h]=1;
                int old=m;add(a,0);
                I left=disjunction(todo,top,goal,depth-1);m=old;
                if(left.h>=top.h)return top;
                add(b,0);
                I right=disjunction(todo,top,goal,depth-1);m=old;
                return I::exact(max(left.h,right.h));
            }
        }
        int k=-1;
        double gain=1.e-8;
        EACH(j,todo){
            auto& g=gaps[j];
            double slack=-g.h.mid();
            AXIS(i)slack+=trial[i]*g.a[i].mid();
            double cut=min(slack,g.step.mid()-slack);
            if(cut>gain){gain=cut;k=j;}
        }
        if(k<0)return top;
        ++gp_splits;
        const Gap& g=gaps[k];
        int old=m;
        add(g.a,g.h);
        I left=disjunction(todo^bit(k),top,goal,depth-1);m=old;
        if(left.h>=top.h)return top;
        add(-g.a,-g.h-g.step);
        I right=disjunction(todo^bit(k),top,goal,depth-1);m=old;
        return I::exact(max(left.h,right.h));
    }
    template<class Known>
    I strengthen(const Mat& metric,const Vec& length,const Vec& bounds,const Vec& ray,
                 const Mat& closers,const Known& known,I area,I old,int depth,
                 const Mat* gram=nullptr,const Vec* X=nullptr,I H=1,I h=1){
        if(area.l<unit/128||old.h<=0||old.h>4*unit)return old;
        // Price only a wall that closes no axis. First pay the largest
        // possible slope over all the wall choices that close any axis.
        I fixed=0;
        AXIS(i){
            if(bounds[i].h>unit||bounds[i].l<0||length[i].h>32*unit||length[i].l<unit/2)return old;
            auto c=dotI(closers[i],ray);
            if(c.h>=old.h)return old;
            if(c.h>fixed.h)fixed=c.hi();
        }
        if(root(area.hi()).h>=old.h)return old;
        ++gp_calls;
        K=metric;cost=area;
        AXIS(i){
            hi[i]=bounds[i].hi();
            objective[i]=dotI(K[i],ray).hi();
            add(K[i],hi[i]);
        }
        for(auto& w:known)if(w.s.h<=64*unit)add(w.A,w.s);
        if(gram)geometry(*gram,length,ray);
        if(X)heights(H,*X,h);
        I goal=I::exact(max(fixed.h,root(area.hi()).h));
        int initial=m;
        lower(goal);
        auto top=price();if(top.h>old.h)top=old;
        i64 start=goal.h;
        for(int pass=0;pass<(depth>=4?5:1)&&top.h>start+unit/4000000;++pass){
            I cut=I::exact(start+(top.h-start)/3);
            I rho=root(pos(square(cut)/area.hi()-1)).lo();
            if(rho.l>unit/65536){
                // Replace the preliminary lower bounds by stronger
                // bounds valid for the test of a slope at least cut.
                m=initial;
                lower(cut);
                int active=all^impossible;
                AXIS(i){
                    auto& g=gaps[i];g.a[i]=1;g.h=0;g.step=length[i]*rho/2;
                    if(threshold[i].l>g.step.l)g.step=threshold[i];
                    if((active&bit(i))&&g.step.l>hi[i].h){
                        add(g.a,0);active^=bit(i);
                    }
                }
                int j=n;
                for(const auto& w:known)if(w.z.l>0&&w.s.h<=64*unit&&j<2*n){
                    auto& g=gaps[j];g.a=-w.A;g.h=-w.s;g.step=w.z*rho/2;
                    if(g.step.l>w.s.h)add(g.a,g.h);
                    else active|=bit(j);
                    ++j;
                }
                auto next=disjunction(active,top,cut,depth);
                top=I::exact(max(cut.h,next.h));
                if(next.h>cut.h)start=cut.h;
            }else break;
        }
        // lower(goal) only covered slopes >=goal. Slopes up to sqrt(area)
        // must be retained unless infeasibility is proved separately.
        I answer=I::exact(max(goal.h,top.h));
        if(answer.h>=old.h)return old;
        ++gp_gains;
        return answer;
    }
};
