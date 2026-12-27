#pragma once
// The projected and removed coordinates are two orthogonal blocks.
// A height on a removed normal is a single variable for the whole star.
inline int unfold_period=3,unfold_limit=36,unfold_move=0;
inline int unfold_join=0,unfold_pack=0;
inline long long joined_steps=0,joined_lists=0,joined_closed=0,joined_ranges=0;
inline long long unfold_vertices=0,unfold_moved_rows=0,unfold_secondary=0,unfold_moved_cuts=0;
inline long long unfold_projected_cuts=0,unfold_shadow_pairs=0;
inline long long unf_calls=0,unf_direct=0,unf_skips=0,unf_forced=0;
inline long long unf_sites=0,unf_ranges=0,unf_choices=0,unf_cuts=0,unf_dual=0;
inline long long unf_contacts=0,unf_contact_drops=0;
struct WholePrice{
    int visible,d;
    Mat gram{};
    int floor,ceiling;
    vector<i64> rows;
    bool impossible=false;
    WholePrice(int k,int dim,const Mat& g,int low,int high):
        visible(k),d(dim),gram(g),floor(low),ceiling(high){
        assert(0<visible&&visible<d&&d<=N&&floor>=0&&floor<ceiling&&ceiling<=10000);
    }
    void add(const Vec& v,I b){
        bool pos=false,neg=false;
        for(int j=0;j<d;++j){pos|=v[j].h>0;neg|=v[j].h<0;}
        if(!pos&&b.l>0){impossible=true;return;}
        if(!neg&&b.l<=0)return;
        for(int j=0;j<d;++j)rows.push_back(v[j].h);
        rows.push_back(b.l);
    }
    void inherit_rows(const Data& projected){
        assert(n==visible);
        impossible|=projected.impossible;
        for(int i=0;i<projected.size();++i){
            auto a=projected.rows.data()+(n+1)*i;
            for(int j=0;j<n;++j)rows.push_back(a[j]);
            for(int j=n;j<d;++j)rows.push_back(0);
            rows.push_back(a[n]);
        }
    }
    int size()const{return int(rows.size()/(d+1));}
    bool verify(const vector<i64>& weights,int p,int q,int* side=nullptr)const{
        array<i128,N+1> a{};
        for(int i=0;i<size();++i)if(weights[i]){
            if(weights[i]<0||weights[i]>100000000000000LL)return false;
            for(int j=0;j<=d;++j)a[j]+=i128(weights[i])*rows[(d+1)*i+j];
        }
        if(a[d]<=0)return false;
        i128 top=a[d];
        for(int i=0;i<d;++i)top=max({top,a[i],-a[i]});
        int bits=0;
        while(top>=(i128(1)<<32)){top>>=1;++bits;}
        for(int i=0;i<d;++i)a[i]=-((-a[i])>>bits);
        a[d]>>=bits;
        if(a[d]<=0)return false;
        i128 t[2]{};
        for(int i=0;i<d;++i)for(int j=0;j<d;++j){
            i128 b=a[i]*a[j];
            t[i>=visible]+=b*(b<0?gram[i][j].l:gram[i][j].h);
        }
        // For r=p/q the metric acting on the price is G + r B.
        // The dual cost is E_J + E_S/r. Use the appropriate endpoint.
        int b=p>=q?ceiling:floor;
        i128 cap=a[d]*a[d]*unit*(10000*p*q);
        if((q*t[0]+p*t[1])*(p*b+q*(10000-b))<=cap)return true;
        if(!pieces)return false;
        if(split_support(t[0],t[1],a[d],10000,floor,ceiling)){
            ++block_lifts;return true;
        }
        if(side){
            i128 u=q*q*t[0],v=p*p*t[1];
            *side=10000*u<floor*(u+v)?-1:10000*u>ceiling*(u+v)?1:0;
        }
        return false;
    }
    bool exclude(int mode=1,vector<int>* active=nullptr)const{
        if(impossible)return true;
        if(size()<1||size()>49000)return false;
        int side=0;
        auto try_price=[&](int p,int q){
            array<i64,N*N> g{};
            for(int i=0;i<d;++i)for(int j=0;j<d;++j){
                i64 v=(gram[i][j].l+gram[i][j].h)/2;
                g[d*i+j]=i>=visible?(v*p)/q:v;
            }
            int b=p>=q?ceiling:floor;
            vector<i64> weights(size());
            double limit=(p*b+q*(10000.-b))/(10000.*p);
            if(pieces>=2&&(d==9||d==10)){
                if(d==9)propose<9>(rows.data(),size(),85,weights.data(),limit,g.data());
                else propose<10>(rows.data(),size(),85,weights.data(),limit,g.data());
                ++block_proposals;
            }else active_set(g.data(),rows.data(),d,size(),85,weights.data(),limit,unit);
            ++unf_dual;
            if(active)for(int i=0;i<size();++i)if(weights[i]>0)active->push_back(i);
            return verify(weights,p,q,&side);
        };
        if(try_price(1,1))return true;
        // The side of the support maximum only orders or omits proposals.
        // If none succeeds the alternative is retained.
        if(pieces>=3&&mode>1){
            int dir=side;
            if(!dir)return false;
            if(dir<0){
                if(try_price(1,2))return true;
                if(side<0&&try_price(1,4))return true;
                if(pieces>=4&&try_price(3,4))return true;
            }else if(ceiling<10000){
                if(try_price(2,1))return true;
                if(side>0&&try_price(4,1))return true;
                if(pieces>=4&&try_price(4,3))return true;
            }
            return false;
        }
        if(mode>1&&(try_price(1,2)||try_price(1,4)))return true;
        if(mode>1&&ceiling<10000&&(try_price(2,1)||try_price(4,1)))return true;
        return false;
    }
    // The proposal only chooses a subset of the original dyadic rows.
    // The final test always sums the preserved rows in integer arithmetic.
    void compact(vector<int>& subset){
        if(subset.empty())return;
        sort(subset.begin(),subset.end());
        subset.erase(unique(subset.begin(),subset.end()),subset.end());
        int stride=d+1;
        for(int i=0;i<int(subset.size());++i){
            int j=subset[i];
            if(i==j)continue;
            for(int k=0;k<stride;++k)rows[i*stride+k]=rows[j*stride+k];
        }
        rows.resize(stride*subset.size());
    }
    bool prepare(bool reduce){
        if(!reduce||size()<140)return exclude(2);
        vector<int> active;
        if(exclude(2,&active))return true;
        compact(active);
        return false;
    }
    void check(const Vec& height)const{
        if(impossible)throw domain_error("height block ruled out known data");
        for(int i=0;i<size();++i){
            I h=0;
            for(int j=0;j<d;++j)h+=I::exact(rows[(d+1)*i+j])*height[j];
            if(h.h<rows[(d+1)*i+d])throw domain_error("height block misses fixture");
        }
    }
};
// The visible rows at another vertex are f'_i=(s_i-v_i.f)/z_i.
// The removed coordinates stay fixed and H=(1+mult.f')/time.
struct BlockChange{
    bool active=false;
    I time;
    Vec mult{},s{},z{};
    Mat v{};
    void map(WholePrice& lp,const Vec& u,I b,I bound)const{
        if(!active){lp.add(u,b-bound);return;}
        Vec row{};
        I h=b/time,rhs=h-bound;
        for(int i=lp.visible;i<lp.d;++i)row[i]=u[i];
        for(int i=0;i<lp.visible;++i){
            I c=(h*mult[i]-u[i]).lo()/z[i];
            rhs+=c*s[i];
            for(int j=0;j<lp.d;++j)row[j]+=c*v[i][j];
        }
        lp.add(row,rhs);
        ++unfold_moved_rows;
    }
};
struct WholeWall{
    Vec beta{},v{},row{};
    I time,scale;
};
struct WholeSite{
    int h;
    Vec b{},residual{};
    I k,rho,mu;
    bool dotted;
};
struct WholeFrame{
    int k,d,r,mask;
    Mat gram{},inverse{},direction{},old{};
    Vec length{},sigma{};
    Marks colours{};
    BlockChange change{};
    // b H - u.f' <= bound. At the farthest vertex H=1.
    void row(WholePrice& lp,const Vec& u,I b,I bound=0)const{
        change.map(lp,u,b,bound);
    }
    void shadow(WholePrice& lp,const Vec& u,I length,I t)const{
        if(t.l<=0||length.h<=0)return;
        if(!change.active){lp.add(u,length*j_lower(t));return;}
        t=t.lo();
        row(lp,linear(t,u),length,length*root(pos(1-square(t))));
    }
    void distinct(WholePrice& lp,int i,int j,I k)const{
        if(k.l<=0||k.l>=unit)return;
        Vec v=linear(1,direction[i],1,direction[j]);
        if(!change.active){lp.add(v,released_price(k));return;}
        k=k.lo();
        I t=root(pos(2*k/(1+k))).lo();
        row(lp,linear(released_slope(k,t),v),1,root(pos(1-square(t))));
    }
    vector<WholeSite> sites[4];
    static I hidden_gram(int i,int j,int r){
        if(i==j)return 1;
        if(fold==7)return -cos_label(7);
        if(fold==1)return i==3||j==3?-cos_label(3):I(0);
        if(abs(i-j)!=1)return 0;
        return max(i,j)==r-1?-cos_label(4):-cos_label(3);
    }
    WholeFrame(int visible,const Mat& g,const Mat& c,const Marks& labels):
        k(visible),d(k+(fold==1?4:fold==7?2:fold)),r(d-k),mask(bit(d)-1),colours(labels){
        assert(d<=N&&((fold>=1&&fold<=4)||fold==7));
        for(int i=0;i<k;++i){
            sigma[i]=norm_factor[0][colours[i]];
            old[i][i]=sigma[i];
            I len=root(c[i][i]);
            for(int j=0;j<k;++j)direction[i][j]=c[i][j]/len;
        }
        for(int i=0;i<k;++i)for(int j=0;j<k;++j){
            gram[i][j]=g[i][j];
            inverse[i][j]=c[i][j]/(sigma[i]*sigma[j]);
        }
        for(int h=0;h<r;++h){
            old[k+h][k+h]=1;
            for(int i=0;i<k;++i){
                I entry=Returned::entry(h,colours[i]);
                old[i][k+h]=-entry*sigma[i];
                for(int j=0;j<k;++j)direction[k+h][j]+=entry*c[i][j];
            }
            for(int j=0;j<k;++j)
                inverse[k+h][j]=inverse[j][k+h]=direction[k+h][j]/sigma[j];
            for(int t=0;t<r;++t){
                gram[k+h][k+t]=hidden_gram(h,t,r);
                I a=direction[k+h][k+t]=deleted_entry(h,t);
                for(int j=0;j<k;++j)a+=direction[k+h][j]*Returned::entry(t,colours[j]);
                inverse[k+h][k+t]=a;
            }
        }
        for(int i=0;i<d;++i){
            length[i]=root(inverse[i][i]);
            if(i>=k)for(int j=0;j<d;++j)direction[i][j]=direction[i][j]/length[i];
            for(int j=0;j<d;++j)inverse[i][j]=pos(inverse[i][j]);
        }
    }
    I dot(const Vec& a,const Vec& b)const{
        I h=0;
        for(int j=0;j<d;++j)h+=a[j]*b[j];
        return h;
    }
    Vec linear(I a,const Vec& x,I b=0,const Vec& y={})const{
        Vec w{};
        for(int i=0;i<d;++i)w[i]=a*x[i]+b*y[i];
        return w;
    }
    Vec cut(const Vec& beta,const Vec& v)const{
        Vec x{};
        for(int i=0;i<k;++i)x[i]=sigma[i]*v[i];
        for(int i=0;i<r;++i)for(int j=0;j<r;++j)
            x[k+i]+=deleted_entry(i,j)*beta[k+j];
        return x;
    }
    WholeWall recover(I s,I z,const Vec& contacts,int kind)const{
        WholeWall w;w.time=s*norm_factor[0][kind];w.scale=z;
        for(int j=0;j<k;++j)
            w.beta[j]=pos(contacts[j]*norm_factor[kind][colours[j]]-z*correction[kind][colours[j]]);
        if(kind)w.beta[k+deleted_node(kind)]=z/2;
        for(int i=0;i<d;++i)w.v[i]=dot(inverse[i],w.beta);
        w.row=cut(w.beta,w.v);
        return w;
    }
    WholeWall triangle()const{
        assert(fold==7);
        WholeWall e;e.time=triangle_s;e.scale=1;e.beta[k]=fracI(1,2);
        if(change.active){
            e.time=e.time*change.time;
            for(int i=0;i<k;++i)e.beta[i]=triangle_s*change.s[i]/change.z[i];
        }
        for(int i=0;i<d;++i)e.v[i]=dot(inverse[i],e.beta);
        e.row=cut(e.beta,e.v);
        return e;
    }
    WholeWall lift(I s,I z,const Vec& beta,int kinds)const{
        WholeWall a;bool first=true;
        EACH(t,kinds){
            WholeWall b=recover(s,z,beta,t);
            if(first){a=b;first=false;continue;}
            auto join=[](I& x,I y){x=I::raw(min(x.l,y.l),max(x.h,y.h));};
            join(a.time,b.time);
            for(int i=0;i<d;++i){
                join(a.beta[i],b.beta[i]);join(a.v[i],b.v[i]);join(a.row[i],b.row[i]);
            }
        }
        if(first)throw domain_error("no allowed extension");
        return a;
    }
    // Enumerate projections on the nodes retained on the edge.
    // A second positive contact in one component would give a cycle.
    void generate(int h){
        assert(k<=h&&h<d);
        Mat kept{};
        I D=inverse[h][h];
        for(int i=0;i<d;++i)if(i!=h)for(int j=0;j<d;++j)if(j!=h)
            kept[i][j]=pos(inverse[i][j]-inverse[i][h]*inverse[h][j]/D);
        Vec b{};
        auto visit=[&](auto&& self,int begin,I cost)->void{
            if(cost.l>=unit)return;
            Vec v{};
            for(int i=0;i<d;++i)v[i]=dot(kept[i],b);
            I q=dot(b,v);
            if(q.l>=unit)return;
            I price=pos(1-q),rho=dot(inverse[h],b)/D;
            for(int a=2;a<=cutoff+1;++a){
                I mu=a>cutoff?I::raw(cos_label(a).l,unit):cos_label(a);
                if((D*square(mu+rho)-price).h<=0)continue;
                sites[h-k].push_back({h,b,v,price,rho,mu,false});
            }
            sites[h-k].push_back({h,b,v,price,rho,0,true});
            for(int i=begin;i<d;++i)if(i!=h&&v[i].l<=0){
                for(int a=3;a<=cutoff+1;++a){
                    I p=a>cutoff?I::raw(cos_label(a).l,unit):cos_label(a);
                    I paid=cost+square(p)*kept[i][i];
                    if(paid.l>=unit)break;
                    b[i]=p;self(self,i+1,paid);b[i]=0;
                }
            }
        };
        visit(visit,0,I(0));
    }
    bool candidate(const WholeSite& a,I y,WholeWall& w)const{
        int h=a.h;
        I u=a.dotted?I(1):a.mu+a.rho;
        I z=w.scale=a.dotted?y:I(1);
        I time2=inverse[h][h]*square(u)-square(z)*a.k;
        if(time2.h<=0)return false;
        w.time=root(pos(time2));
        for(int j=0;j<d;++j){
            w.beta[j]=z*a.b[j];
            w.v[j]=inverse[h][j]*u+z*a.residual[j];
        }
        w.beta[h]=a.dotted?pos(1-z*a.rho):a.mu;
        w.row=cut(w.beta,w.v);
        return true;
    }
    // Every wall other than the selected ones has to miss each
    // already closed edge. The same condition is valid on a partial star.
    bool external(const WholeWall& w,int taken)const{
        EACH(i,taken)if(w.v[i].l>=(w.time*length[i]).h)return false;
        return true;
    }
    bool compatible(const WholeWall& w,const WholeWall& e,I& delta)const{
        I scale=w.scale*e.scale;
        I a=dot(w.beta,e.v),b=dot(e.beta,w.v);
        if(a.l>b.h||b.l>a.h)return false;
        delta=w.time*e.time-both(a,b);
        if(delta.h<0||!spectrum(delta,scale))return false;
        if(w.time.l>0&&e.time.l>0&&!min(a.h,b.h)&&delta.h<(scale/2).l)return false;
        delta=pos(delta);return true;
    }
    bool trim(const WholeSite& a,const vector<WholeWall>& known,I& y)const{
        int h=a.h;I D=inverse[h][h];
        for(int pass=0;pass<3;++pass){
            I before=y;
            for(auto& b:known){
                I P=b.v[h],L=dot(a.residual,b.beta);
                I R=D*square(b.time)-square(P),H=a.k*square(b.time);
                if(R.h<=0)return false;
                I f=root(pos(D-a.k*square(y)))*b.time-P-L*y;
                if(f.h<0)return false;
                I scale=y*b.scale;Range kept;
                for(int m=(!P.h&&!L.h?3:2);m<=cutoff+1;++m){
                    I g=cos_label(m),goal=g*scale;
                    if(goal.l>f.h)break;
                    if(m<=cutoff&&goal.h<f.l)continue;
                    I W=L+g*b.scale,A=H+square(W),B=P*W;
                    i64 hi=min(y.h,positive_root(A,B,R,true));
                    i64 lo=m>cutoff?y.l:max(y.l,positive_root(A,B,R,false));
                    kept.combine({lo,hi});
                }
                if(kept.empty())return false;
                y=kept.iv();
            }
            if(before.l==y.l&&before.h==y.h)break;
        }
        return true;
    }
    // Retain the union of the finite contact bands and the entire
    // unbounded tail. The initial trimming is just their convex hull.
    vector<I> bands(const WholeSite& a,const vector<WholeWall>& known)const{
        if(!a.dotted)return {I(1)};
        I y=I::raw(0,(I(1)/(1+a.rho)).h);
        if(!trim(a,known,y))return {};
        vector<I> active{y};
        int h=a.h;I D=inverse[h][h];
        for(auto& b:known){
            I P=b.v[h],L=dot(a.residual,b.beta);
            I R=D*square(b.time)-square(P),H=a.k*square(b.time);
            if(R.h<=0)return {};
            vector<I> pieces;
            for(int m=(!P.h&&!L.h?3:2);m<=cutoff+1;++m){
                I W=L+cos_label(m)*b.scale,A=H+square(W),B=P*W;
                i64 upper=positive_root(A,B,R,true);
                i64 lower=m>cutoff?0:positive_root(A,B,R,false);
                for(auto& interval:active){
                    i64 l=max(lower,interval.l),r=min(upper,interval.h);
                    if(l<=r)pieces.push_back(I::raw(l,r));
                }
            }
            if(pieces.empty())return {};
            if(pieces.size()>160)continue;
            sort(pieces.begin(),pieces.end(),[](I x,I y){return x.l<y.l;});
            active.clear();
            for(auto& z:pieces){
                if(active.empty()||z.l>active.back().h)active.push_back(z);
                else active.back().h=max(z.h,active.back().h);
            }
        }
        joined_ranges+=active.size();
        return active;
    }
    // Each closing wall chosen at an earlier step stays in the list.
    // Skip an axis if any of those walls could already close it.
    bool exhaust(WholePrice& lp,vector<WholeWall>& known,int taken,int& work){
        if(work<=0||stop_now())return false;
        int axis=-1;
        for(int h=k;h<d;++h){
            if(taken&bit(h))continue;
            bool known_close=false;
            for(auto& w:known)
                if(w.v[h].h>=(length[h]*w.time).l){known_close=true;break;}
            if(known_close)continue;
            if(sites[h-k].empty())generate(h);
            if(axis<0||sites[h-k].size()<sites[axis-k].size())axis=h;
        }
        if(axis<0)return false;
        ++joined_lists;
        for(auto& a:sites[axis-k]){
            if(work<=0||stop_now())return false;
            auto part=[&](auto&& self,I range,int depth)->bool{
                if(work<=0||stop_now())return false;
                --work;++joined_steps;
                WholeWall w;
                if(!candidate(a,range,w)||!external(w,taken))return true;
                size_t save=lp.rows.size();
                bool before=lp.impossible;
                auto keep=[&](){
                    for(auto& b:known){
                        I h;
                        if(!compatible(w,b,h))return false;
                        pair(lp,w,b,h);release_both(lp,w,b);
                    }
                    impose(lp,w);
                    if(lp.exclude(2))return false;
                    if(range.h-range.l>unit/18)return true;
                    known.push_back(w);
                    bool closed=exhaust(lp,known,taken|bit(axis),work);
                    known.pop_back();
                    return !closed;
                };
                bool ok=keep();
                lp.rows.resize(save);lp.impossible=before;
                if(!ok)return true;
                if(work<=0||depth>=10||!a.dotted||range.h-range.l<=unit/256)return false;
                i64 mid=(range.l+range.h)/2;
                return self(self,I::raw(range.l,mid),depth+1)&&self(self,I::raw(mid,range.h),depth+1);
            };
            for(auto& range:bands(a,known))if(!part(part,range,0))return false;
        }
        return true;
    }
    // The hidden squared norm is at least the difference between
    // the ambient floor and the visible ceiling. Apply the triangle
    // inequality to its positive expansion on the hidden duals.
    void hidden_shell(WholePrice& a,int lower,int upper)const{
        if(lower<=upper)return;
        I m=root(fracI(lower-upper,10000));
        Vec w{};
        for(int j=0;j<r;++j)w[k+j]=root(deleted_entry(j,j));
        a.add(w,m);
        for(int i=0;i<r;++i){
            I least=1;
            for(int j=0;j<r;++j){
                I c=deleted_entry(i,j);
                w[k+j]=c;
                least=I::exact(min(least.l,(c/root(deleted_entry(j,j))).l));
            }
            a.add(w,least*m);
        }
    }
    void basics(WholePrice& a,bool control=false)const{
        I cap=control?I(1):original_height();
        for(int i=0;i<d;++i){
            Vec e{};e[i]=1;a.add(e,0);
            row(a,old[i],0);
            row(a,linear(-1,old[i]),0,cap);
        }
        if(change.active)return;
        for(int i=k;i<d;++i){
            Vec e{};
            e[i]=-1;
            a.add(e,-root(fracI(10000-a.floor,10000)/deleted_entry(i-k,i-k)));
        }
    }
    // The span of two original unit duals can also contain a longer
    // displacement. Keep it in the same LP as the separate heights.
    struct SectorData{
        I u,v,norm,p,q;
    };
    SectorData plane(const WholeWall& w,int i,int j,I c,I det)const{
        I p=pos(w.v[i]/length[i]),q=pos(w.v[j]/length[j]);
        I u=pos((p-c*q)/det),v=pos((q-c*p)/det);
        return {u,v,p*u+q*v,p,q};
    }
    static I step(I a,I b){
        if(a.l<=0||b.l<=0)return 0;
        I t=1;
        if(a.l<b.h)t=(a.lo()/b.hi()).lo();
        if(b.l<a.h)t=I::exact(min(t.l,(b.lo()/a.hi()).l));
        return t;
    }
    // Project the shadow of the missing axis back onto the cleared
    // wall. This needs no second opposite and uses only old heights.
    void edge_shadow(WholePrice& lp,int i,int j,I a,I b,I t,I c,I det)const{
        if(a.l<=t.h||b.h>=t.l||t.h>32*unit||a.h>64*unit)return;
        I s2=square(t),delta=pos(s2-square(b)),W=pos(a-c*b);
        I R=pos(square(W)-delta*det);
        I L=pos(a*b-c*s2);
        row(lp,linear(delta,direction[i],L,direction[j]),t*W,root(pos(delta*R)));
        ++unfold_shadow_pairs;
    }
    void release_one(WholePrice& lp,const WholeWall& w)const{
        for(int i=k;i<d;++i)for(int j=0;j<i;++j){
            I c=pos(inverse[i][j]/(length[i]*length[j]));
            I det=1-square(c);if(det.l<unit/256)continue;
            SectorData a=plane(w,i,j,c,det);
            edge_shadow(lp,i,j,a.p,a.q,w.time,c,det);
            edge_shadow(lp,j,i,a.q,a.p,w.time,c,det);
            I r=root(pos(a.norm)),t=step(r,w.time);
            if(t.l<unit*3/4)continue;
            shadow(lp,linear(a.u,direction[i],a.v,direction[j]),r,t);
        }
    }
    void release_both(WholePrice& lp,const WholeWall& w,const WholeWall& e)const{
        int left=0,right=0;
        for(int i=0;i<d;++i){
            if(w.v[i].l>(w.time*length[i]).h)left|=bit(i);
            if(e.v[i].l>(e.time*length[i]).h)right|=bit(i);
        }
        if(left&right){lp.impossible=true;return;}
        EACH(i,left)EACH(j,right){
            if(i<k&&j<k)continue;
            I c=pos(inverse[i][j]/(length[i]*length[j]));
            I det=1-square(c);if(det.l<unit/256)continue;
            distinct(lp,i,j,c);
            SectorData a=plane(w,i,j,c,det),b=plane(e,i,j,c,det);
            if(a.norm.h>200*unit||b.norm.h>200*unit)continue;
            I ab=a.p*b.u+a.q*b.v;
            I delta=a.norm*b.norm-square(ab);
            if(delta.l<=unit/16384)continue;
            I l=pos(b.norm*w.time-ab*e.time),r=pos(a.norm*e.time-ab*w.time);
            I m=l*w.time+r*e.time;
            if(m.h>5000*unit||i128(m.h)*delta.h>i128(1<<24)*unit*unit)continue;
            I t=root(pos(step(m,delta))).lo();
            if(t.l<unit*3/4)continue;
            shadow(lp,linear(l*a.u+r*b.u,direction[i],l*a.v+r*b.v,direction[j]),
                   root(pos(m*delta)),t);
        }
    }
    void pair(WholePrice& a,const WholeWall& w,const WholeWall& e,I h,bool control=false)const{
        I scale=w.scale*e.scale;
        if(scale.l<unit/2048||h.l<=0)return;
        if(control&&h.l<=scale.h)return;
        auto add=[&](I u,I v){
            I c;
            if(control){
                I t=(scale.hi()/h.lo()).hi();
                I s=(scale.lo()/h.hi()).lo();
                if(t.h>=unit)return;
                c=root(pos(1-square(s)))*I::exact(max({u.h,v.h,((u+v)/(1+s)).h}));
            }else c=ambient_allowance(u,v,h,scale,d);
            I x=u*e.scale.lo(),y=v*w.scale.lo();
            row(a,linear(x,w.row,y,e.row),x*w.time+y*e.time,scale*c);
        };
        add(1,1);
        if(h.l>(scale*cos_label(3)).h){
            add(1,0);add(0,1);
            if(h.h<scale.l){
                I v=(h.lo()/scale.hi()).lo();
                add(v,1);add(1,v);
            }
        }
    }
    void impose(WholePrice& a,const WholeWall& w,bool control=false)const{
        release_one(a,w);
        row(a,linear(-1,w.row),-w.time);
        row(a,w.row,w.time,(control?I(1):original_height())*w.scale);
        for(int j=0;j<d;++j){
            I v=w.v[j]/length[j],s=w.time;
            if(v.h>0&&s.l>0){
                I t=1;
                if(s.l<v.h)t=(s.lo()/v.hi()).lo();
                if(v.l<s.h)t=I::exact(min(t.l,(v.lo()/s.hi()).l));
                if(t.l>0)shadow(a,direction[j],1,t);
                if(v.l>s.h)
                    row(a,linear(-1,direction[j]),-s.hi()/v.lo());
            }
            if(w.beta[j].l>0){
                WholeWall normal;normal.scale=1;normal.row=linear(-1,old[j]);
                pair(a,w,normal,w.beta[j],control);
            }
        }
    }
    bool same(const WholeWall& a,const WholeWall& b)const{
        if(a.scale.l<=0||b.scale.l<=0)return true;
        for(int i=0;i<d;++i){
            I h=a.scale*b.beta[i]-b.scale*a.beta[i];
            if(h.l>0||h.h<0)return false;
        }
        return true;
    }
    // One additional wall, or a pair on two different directions.
    // The original rows and the removed heights stay the same.
    bool fits(WholePrice& lp,const vector<WholeWall>& known,const WholeWall& a,
              const WholeWall* b=nullptr)const{
        size_t prior_size=lp.rows.size();
        bool previous=lp.impossible;
        auto add=[&](const WholeWall& w){
            for(auto& e:known){
                I h;if(!compatible(w,e,h))return false;
                pair(lp,w,e,h);release_both(lp,w,e);
            }
            impose(lp,w);
            return !lp.impossible;
        };
        bool ok=add(a);
        if(ok&&b){
            I h;
            ok=compatible(a,*b,h)&&add(*b);
            if(ok){pair(lp,a,*b,h);release_both(lp,a,*b);}
        }
        if(ok){++unf_choices;ok=!lp.exclude(unfold_level>=4?2:1);}
        lp.rows.resize(prior_size);
        lp.impossible=previous;
        return ok;
    }
    bool trial(WholePrice& lp,const vector<WholeWall>& known,int taken){
        if(unfold_level<2)return false;
        array<vector<WholeWall>,4> groups;
        for(int h=k;h<d;++h){
            if(stop_now())return false;
            bool may_be_known=false;
            for(auto& w:known)if(w.v[h].h>=(length[h]*w.time).l)may_be_known=true;
            if(may_be_known){++unf_skips;continue;}
            auto& domains=sites[h-k];
            if(domains.empty())generate(h);
            auto& group=groups[h-k];
            int tested=0;
            bool omitted=false;
            for(auto& a:domains){
                if(tested>=unfold_limit||stop_now()){omitted=true;break;}
                ++unf_sites;
                I y=1;
                if(a.dotted){
                    y=I::raw(0,(I(1)/(1+a.rho)).h);
                    if(!trim(a,known,y))continue;
                    ++unf_ranges;
                }
                int parts=!a.dotted||unfold_level==2?1:unfold_level==3?3:6;
                for(int j=0;j<parts;++j){
                    i64 lo=y.l+(y.h-y.l)*j/parts,hi=y.l+(y.h-y.l)*(j+1)/parts;
                    WholeWall w;
                    if(!candidate(a,I::raw(lo,hi),w)||!external(w,taken))continue;
                    if(!fits(lp,known,w))continue;
                    ++tested;
                    group.push_back(w);
                    if(unfold_level==2)break;
                }
                if(!group.empty()&&unfold_level==2)break;
            }
            if(omitted){group.clear();++unf_skips;continue;}
            if(group.empty()){++unf_forced;return true;}
        }
        if(unfold_level>=3){
            for(int pass=0;pass<2;++pass)for(int i=0;i<r;++i)if(!groups[i].empty()){
                auto& group=groups[i];
                for(int j=0;j<r;++j)if(i!=j&&!groups[j].empty()){
                    if(stop_now())return false;
                    erase_if(group,[&](const WholeWall& a){
                        for(auto& b:groups[j]){
                            ++unf_contacts;
                            if(same(a,b))return false;
                            I h;
                            if(!compatible(a,b,h))continue;
                            if(unfold_level<4||fits(lp,known,a,&b))return false;
                        }
                        ++unf_contact_drops;return true;
                    });
                    if(group.empty()){++unf_forced;return true;}
                }
            }
        }
        return false;
    }
};
// Return to the same block variables after changing the vertex of
// the projected chamber. The optional second pass enumerates missing
// ambient opposites at these vertices, never assuming they are maxima.
inline bool revisit_vertex(WholePrice& lp,const Shift& q,bool extend){
    if(!q.valid||q.time.h>48*unit)return false;
    Marks labels{};
    AXIS(i){
        int a=q.allowed_lifts(q.ids[i]);
        if(countbits(a)!=1)return false;
        labels[i]=first(a);
        if(q.CC[i][i].h>64*unit)return false;
    }
    WholeFrame f(n,q.B,q.CC,labels);
    f.change.active=true;
    f.change.time=q.time;f.change.mult=q.mult;
    AXIS(i){
        int a=q.ids[i];
        f.change.s[i]=q.r.s[a];
        f.change.z[i]=q.r.z[a];
        f.change.v[i]=q.r.v[a];
    }
    ++unfold_vertices;
    f.basics(lp);
    int taken=0;
    vector<WholeWall> known;
    auto impose=[&](const WholeWall& w){
        for(auto& e:known){
            I h;
            if(!f.compatible(w,e,h))return false;
            f.pair(lp,w,e,h);f.release_both(lp,w,e);
        }
        f.impose(lp,w);
        for(int i=0;i<f.d;++i)if(w.v[i].l>(w.time*f.length[i]).h)taken|=bit(i);
        known.push_back(w);
        return !lp.impossible;
    };
    if(fold==7&&!impose(f.triangle()))return true;
    for(auto& w:q.ext){
        int possible=q.allowed_lifts(w.id);
        if(!possible)continue;
        if(!impose(f.lift(w.s,w.z,w.b,possible)))return true;
    }
    if(!extend||unfold_level==1)return false;
    ++unfold_secondary;
    return f.trial(lp,known,taken);
}
inline bool revisit_blocks(WholePrice& lp,const vector<Wall>& ws,bool reduce){
    if(!unfold_move||ws.empty()||stop_now())return false;
    Star r(ws);Index ids{};AXIS(i)ids[i]=i;
    auto visit=[&](bool extend){
        if(stop_now()||lp.size()>16000)return false;
        Shift q(r,ids);
        if(revisit_vertex(lp,q,extend)){++unfold_moved_cuts;return true;}
        return false;
    };
    for(int a=0;a<int(ws.size());++a){
        EACH(i,ws[a].mask){
            ids[i]=n+a;
            if(visit(unfold_move>=3))return true;
            if(unfold_move>=2)for(int b=0;b<a;++b)EACH(j,ws[b].mask){
                ids[j]=n+b;
                if(visit(unfold_move>=4))return true;
                ids[j]=j;
            }
            ids[i]=i;
        }
    }
    if(lp.prepare(reduce)){++unfold_projected_cuts;return true;}
    return false;
}
inline bool unfolded(const Data& original,const vector<Wall>& ws,bool terminal=false){
    if(!unfold_level||(!deleted_rank&&fold!=7)||ws.empty()||stop_now())return false;
    ++unf_calls;
    static WholeFrame f(n,G,C,paint);
    int low=max(prior,n==5?4480:n==6?7150:8000);
    if(low>=energy_limit)return false;
    WholePrice lp(n,f.d,f.gram,low,energy_limit);
    lp.inherit_rows(original);
    f.basics(lp);
    if(pieces&&family!='X')f.hidden_shell(lp,ambient_floor(),energy_limit);
    int taken=0;
    vector<WholeWall> known;
    if(fold==7){
        known.push_back(f.triangle());
        f.impose(lp,known.back());
    }
    for(auto& wall:ws){
        auto w=f.lift(wall.s,wall.z,wall.beta,wall.kinds);
        for(auto& e:known){
            I h;
            if(!f.compatible(w,e,h))return true;
            f.pair(lp,w,e,h);f.release_both(lp,w,e);
        }
        f.impose(lp,w);
        taken|=wall.mask;
        known.push_back(w);
    }
    bool reduce=unfold_pack&&!terminal;
    if(lp.prepare(unfold_pack>=2&&reduce)){++unf_direct;return true;}
    if(revisit_blocks(lp,ws,reduce))return true;
    if(!unfold_move&&reduce&&unfold_pack==1&&lp.prepare(true))return true;
    if(fold!=7&&f.trial(lp,known,taken)){++unf_cuts;return true;}
    if(fold!=7&&unfold_join&&terminal){
        int work=unfold_join;
        if(f.exhaust(lp,known,taken,work)){++joined_closed;return true;}
    }
    return false;
}
