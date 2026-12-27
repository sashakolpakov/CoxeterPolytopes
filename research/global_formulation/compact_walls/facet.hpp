#pragma once
// Maximize F on a facet with greatest wall height. All comparisons
// in this file refer to that single maximum, including the tests at
// adjacent vertices. No Coxeter assumption on the facet is made.
inline int facet_power=0;
inline long long facet_gains=0,facet_contractions=0;
inline int facet_level=0,facet_two=0,facet_floor=0,facet_full=1;
struct OnFacet{
    int m;
    int keep;
    // A pair of interchangeable leaves of a D diagram, away from the mark.
    int first_leaf=-1,second_leaf=-1;
    void orient_leaves(){
        if(n!=9||facet_full||facet_power<2||graph[m])return;
        EACH(i,keep)if(countbits(graph[i])==1)EACH(j,keep&(bit(i)-1)){
            if(graph[j]!=graph[i])continue;
            int v=first(graph[i]);
            if(old_labels[i][v]!=old_labels[j][v]||countbits(graph[v])<3)continue;
            first_leaf=j;second_leaf=i;
            return;
        }
    }
    // Label the leaves so that y_first >= y_second. Finite y equals 1.
    bool order(Wall& u,const List& known)const{
        if(first_leaf<0||!(u.mask&(bit(first_leaf)|bit(second_leaf))))return true;
        bool first=(u.mask&bit(first_leaf))!=0;
        int other=first?second_leaf:first_leaf;
        if(u.mask&bit(other))return true;
        for(auto& w:known)if(w.mask&bit(other)){
            i64 l=u.y.l,h=u.y.h;
            if(first)l=max(l,w.y.l);
            else h=min(h,w.y.h);
            if(l>h)return false;
            if(u.p->dotted&&(l!=u.y.l||h!=u.y.h))u=Wall(*u.p,I::raw(l,h));
            return u.possible;
        }
        return true;
    }
    I b,ratio=1;
    Vec mark{};
    Data original;
    long long initial_count=0,tries=0,advanced=0;
    OnFacet(int j,int target):m(j),keep(all^bit(j)),b(fracI(target,1000)){mark[m]=1;}
    // F'(w) <= a z for every wall, where F' is divided by the
    // facet maximum, z is the wall scale, and a is the marked height.
    void greatest(Data& d,const Wall& w)const{
        d.add(-w.v,-w.s);
        d.add(w.v+(w.z*ratio)*mark,w.s);
    }
    // A pair of meeting walls with a multiple bond has the indicated
    // Coxeter face. The cost is stated for F, hence F' has cap a/b
    // times the original one. Use no marked-wall estimate here.
    void heavy(Data& d,I f,const Vec& u,I z,I g,const Vec& v,I w,I cosine)const{
        if(cosine.l<=cosines[3].h||cosine.l>=unit)return;
        I c=cosine.lo(),cap=root(pos(1-radius_floor(n-2)))/b;
        I h=z*w*cap*root(pos(1-square(c)));
        I a=w.lo(),e=z.lo();
        d.add(a*u+(e*c)*v+h*mark,a*f+(e*c)*g);
        d.add((a*c)*u+e*v+h*mark,a*c*f+e*g);
        d.add(a*u+e*v+(z*w*cap*root(pos(2-2*c)))*mark,a*f+e*g);
    }
    // This inequality refers to F, not to the projected angles of
    // the facet. Its scale for F' is bounded by a/b.
    void simple(Data& d,I x,const Vec& u,I z,I y,const Vec& v,I w)const{
        if(n<9||!facet_power)return;
        I a=w.lo(),c=z.lo();
        I h=z*w*root(fracI(49,80))/b;
        d.add(a*u+c*v+h*mark,a*x+c*y);
        ++facet_gains;
    }
    // A retained unmarked direction is perpendicular to the marked
    // wall. Entire unmarked components have independent energy floors.
    void impose_blocks(Data& d)const{
        if(n<9)return;
        auto price=[](int r){return r>=5?414:r>=3?267:r==2?90:0;};
        int main=component(m,all);
        auto rest=[&](int skip){
            int count=0,single=0,sum=0;
            for(int a:res[all].parts)if(a!=main&&a!=skip){
                ++count;single+=countbits(a)==1;sum+=price(countbits(a));
            }
            if(single>=2)sum+=single*267/2;
            if(count>=2)sum=max(sum,count*267/2);
            return fracI(sum,1000);
        };
        I lower=square(b);
        for(int a:res[all].parts){
            I left=pos(1-rest(a)-(a==main?lower:C[m][m]*lower));
            EACH(j,a&keep)d.add(-U[j],-root(left));
            if(a!=main&&countbits(a)>1){
                Vec v{};
                EACH(j,a)v[j]=roots[j];
                d.add(v,root(fracI(price(countbits(a)),1000)));
            }
        }
    }
    void start(Data& d)const{
        d.basics(false);
        d.add(mark,b);
        if(facet_power)d.add(-mark,-fracI(55,100));
        impose_blocks(d);
        EACH(i,keep){
            Vec e{};e[i]=1;
            if(facet_power)EACH(j,graph[i])
                if((j<i||j==m)&&old_labels[i][j]==3){
                    Vec f{};f[j]=1;
                    simple(d,0,-e,1,0,-f,1);
                }
            d.add(ratio*mark-e,0);
            d.add(-U[i],-root(pos(1-square(b))));
            EACH(j,graph[i])if(j<i){
                Vec f{};f[j]=1;
                heavy(d,0,-e,1,0,-f,1,-G[i][j]);
            }
        }
    }
    // Clearing a set which includes the mark keeps the comparison
    // inside the facet. The normalized spatial cost left there is
    // at most 1-a^2, with no condition on the incidence of other axes.
    void clear(Data& d,const Wall& w,int S)const{
        auto [v,t]=w.project(S);
        if(t.h<0)d.add(v,w.s-root(-t));
        else if(t.l>0){
            d.add(v,w.s.lo()/(1+root(t.hi()/(w.s2.lo()+t.hi()))));
            I s=root(pos(t));
            d.add(v,w.s-s*root(pos(1-square(b))));
            d.add(v-s*mark,w.s-s*root(I(2)));
        }
    }
    void single(Data& d,const Wall& w,bool deep=false)const{
        if(!w.possible){d.impossible=true;return;}
        greatest(d,w);
        if(facet_power){
            EACH(j,w.p->contact)if(w.p->m[j]==3){
                Vec e{};e[j]=-1;
                simple(d,w.s,w.v,w.z,0,e,1);
            }
            if(w.p->dotted&&w.anchor!=m)
                d.add(root(pos(1-w.p->q))*U[w.anchor]-w.p->residual,0);
            // Release only unmarked axes for the one-wall price.
            EACH(i,w.mask&keep)EACH(j,keep&~w.mask)w.edge_pair(d,i,j);
        }
        EACH(i,keep)d.add(U[i],w.minJ[i]);
        // The displacement orthogonal to every old normal other than
        // the marked one has only the global upper bound on F.
        I J=w.minJ[m].lo();
        if(J.l>0){
            I t=(2*J/(1+square(J))).lo();
            d.add((b*t)*U[m]+root(pos(1-square(t)))*mark,b);
            d.add(U[m],t/2);
        }
        EACH(i,w.p->multiple)if(w.p->m[i]>=4){
            Vec v{};v[i]=-1;
            heavy(d,w.s,w.v,w.z,0,v,1,w.p->b[i]);
        }
        EACH(i,w.mask&keep)EACH(j,keep&~w.mask)if(distinct_price[i][j].l)
            d.add(U[i]+U[j],distinct_price[i][j]);
        clear(d,w,bit(m));
        // With a known closing wall, all its other edge shadows
        // are projections as well. Only fully retained marks are used.
        if(!deep)return;
        EACH(i,keep)clear(d,w,all^bit(i));
        for(int S=0;S<=keep;++S)if(!(S&~keep)&&S&&(S&w.p->contact)&&
                      (countbits(S)<=2||countbits(S)>=n-3))clear(d,w,S|bit(m));
    }
    void both_walls(Data& d,const Wall& w,const Wall& v,bool deep=false)const{
        I g=contact(w,v);
        if(!spectrum(g,w.z*v.z)){d.impossible=true;return;}
        g=pos(g);
        if(facet_power&&g.l>0&&g.h<(cosines[4]*w.z*v.z).l)
            simple(d,w.s,w.v,w.z,v.s,v.v,v.z);
        if(facet_power>=2&&w.anchor!=m&&v.anchor!=m){
            joint_rows(d,w,v,g);
            sine_rows(d,w,v,g,fracI(55,100));
        }
        if(w.z.l>0&&v.z.l>0&&g.l>(w.z*v.z*cosines[3]).h&&g.h<(w.z*v.z).l)
            heavy(d,w.s,w.v,w.z,v.s,v.v,v.z,g/(w.z*v.z));
        double_clearance(d,w,v,g,bit(m));
        EACH(i,w.mask&keep)EACH(j,v.mask&keep)double_clearance(d,w,v,g,all^bit(i)^bit(j));
        if(deep)EACH(i,(w.p->contact|v.p->contact)&keep)
            double_clearance(d,w,v,g,bit(m)|bit(i));
    }
    void turn(Data& d,const Shift& q,const Vec& proposal){
        if(!q.valid||q.ids[m]!=m)return;
        ++advanced;
        Index active;active.fill(-1);
        Vec floor{};
        for(auto& w:q.ext)AXIS(i){
            I A=w.v[i]/q.length[i];
            if(A.l>w.s.h)active[i]=w.id;
            if(w.s.h<=0||A.h<=0)continue;
            I t=1;
            if(w.s.l<A.h)t=(w.s.lo()/A.hi()).lo();
            if(A.l<w.s.h)t=I::exact(min(t.l,(A.lo()/w.s.hi()).l));
            if(t.l>floor[i].l)floor[i]=t.lo();
        }
        if(jump_steps)AXIS(i)if(active[i]<0)for(int k=0;k<jump_steps;++k){
            i64 old=floor[i].l;
            for(auto& w:q.ext)
                floor[i]=length_jump(floor[i],i,q.CC,q.length[i],w.v,w.s,w.z);
            if(floor[i].l==old)break;
        }
        if(step_limit)stair_rows(q,active,floor,proposal);
        EACH(i,keep){
            q.axis(d,i,floor[i]);
            if(active[i]<0)continue;
            EACH(j,keep&~bit(i)){
                bool diff=active[j]>=0&&active[j]!=active[i]&&j<i;
                if(facet_power&&active[j]<0)for(auto& w:q.ext)if(w.id==active[i]
                          &&(w.v[j]/q.length[j]).h<w.s.l)diff=true;
                if(diff)q.distinct(d,j,i);
            }
        }
        I t=floor[m].lo();
        if(t.l>0)q.add(d,1,t*q.UU[m],0,-(root(pos(1-square(t)))/b)*mark);
    }
    void more(Data& d,const List& chosen){
        if(!facet_level||chosen.empty())return;
        Vec hint{};
        if(d.exclude(&hint)){d.impossible=true;return;}
        Star star(chosen);
        Index ids{};AXIS(i)ids[i]=i;
        for(int a=0;a<int(chosen.size());++a)EACH(i,chosen[a].mask&keep){
            ids[i]=n+a;
            turn(d,Shift(star,ids),hint);
            if(facet_two)for(int k=0;k<a;++k)EACH(j,chosen[k].mask&keep){
                ids[j]=n+k;turn(d,Shift(star,ids),hint);ids[j]=j;
            }
            ids[i]=i;
        }
    }
    bool assemble(Data& d,const List& ws,bool deep){
        d=original;
        Mat prices{};
        struct Restore{
            Mat* old=collecting;
            ~Restore(){collecting=old;}
        } reset;
        if(facet_power>=2&&deep)collecting=&prices;
        for(int i=0;i<int(ws.size());++i){
            single(d,ws[i],deep);
            for(int j=0;j<i;++j)both_walls(d,ws[i],ws[j],deep);
            if(d.impossible)return false;
        }
        collecting=nullptr;
        if(facet_power>=2&&deep&&!complement(d,prices))return false;
        more(d,ws);
        return !d.impossible;
    }
    bool common(Data& d,const List& pool,int rem)const{
        int seen=0;
        Mat ties=distinct_price;Vec upper{};
        array<Vec,N> low{};
        EACH(i,rem)low[i].fill(I(2));
        for(auto& w:pool)EACH(i,w.mask&rem){
            seen|=bit(i);
            if(facet_power){
                I v=w.A[i].l>w.s.h?(w.s.hi()/w.A[i].lo()).hi():I(1);
                if(v.h>upper[i].h)upper[i]=v.hi();
                EACH(j,w.mask&rem&keep){
                    I x=w.minJ[i].lo()+w.minJ[j].lo();
                    if(x.l<ties[i][j].l)ties[i][j]=x.lo();
                }
            }
            EACH(j,keep)low[i][j]=I::exact(min(low[i][j].l,w.minJ[j].l));
        }
        if(rem&~seen)return false;
        if(facet_power)EACH(i,rem){
            if(upper[i].h<unit)d.add(-U[i],-upper[i]);
            if(i!=m)EACH(j,rem&keep)if(j<i&&ties[i][j].l>0)
                d.add(U[i]+U[j],ties[i][j].lo());
        }
        EACH(j,keep){
            I best=0;
            EACH(i,rem)if(low[i][j].l>best.l)best=low[i][j];
            d.add(U[j],best);
        }
        return true;
    }
    // These tests use no marked-coordinate shadow bound.
    bool survives(const Wall& w,const Vec& X)const{
        EACH(i,keep)if(w.minJ[i].l>X[i].h)return false;
        EACH(i,w.mask)if((w.A[i]*X[i].lo()).l>w.s.h)return false;
        return true;
    }
    // The marked coordinate is not given an ordinary edge row.
    // Its upper bound in cut_chart is deliberately replaced by one.
    bool narrow_height(Wall& w,const Vec& X,const Vec& f)const{
        if(!survives(w,X))return false;
        if(!facet_power||!w.p->dotted||w.anchor==m)return true;
        i64 old=w.y.h-w.y.l;
        Vec z=X;z[m].h=unit;
        if(!cut_chart(z,w))return false;
        int i=w.anchor;
        I factor=pos(1-w.p->q),e=pos(1-square(b));
        I L=dotI(w.p->residual,f);
        I h=L.hi()+I::exact(min(fracI(55,100).h,(ratio.hi()*f[m].hi()).h));
        I lim=root(pos(factor*e));
        if(h.h<lim.h)lim=h.hi();
        I p=roots[i]*X[i].hi();
        i64 y=positive_root(factor+square(lim),p*lim,C[i][i]-square(p),false);
        if(y>w.y.h)return false;
        if(y>w.y.l)w=Wall(*w.p,I::raw(y,w.y.h));
        if(w.y.h-w.y.l<old)++facet_contractions;
        return w.possible&&survives(w,X);
    }
    bool prune(Data& d,Vec& hint,Vec& X,Vec& f)const{
        if(d.exclude(&hint,nullptr,&X,nullptr,&f))return false;
        if(!facet_power)return true;
        if(!propagate_heights(d,X))return false;
        impose_heights(d,X);
        return true;
    }
    // At the marked maximum project the whole disjunction for the
    // unused direction, including the original off-facet endpoint.
    bool leave(Data& d,const List& ws,Vec& hint)const{
        if(facet_full||facet_two||facet_power<2||!facet_level||n<9||n>10||graph[m]||
           ws.size()<2||ws.size()>N||fold||flag_tail)return false;
        for(const auto& w:ws)if(w.mask&bit(m))return false;
        Star star(ws);
        Index ids{};AXIS(i)ids[i]=i;
        Shift q(star,ids);
        if(!q.valid)return false;
        TurnPrice step(q,m,m,b);
        Data rows;
        if(!TurnEnvelope(step).apply(rows,d,hint,false,2,140))return false;
        if(rows.impossible)return true;
        if(d.size()+rows.size()>38000)return false;
        d.append(rows);
        return d.exclude(&hint);
    }
    // A first cutter of a ray in d cannot close the isolated marked
    // axis: its actual closer has product below -1 with d. Otherwise
    // use the ordinary complete list, including that closer in controls.
    bool face_rays(Data& d,const List& ws,const Vec& hint,const Vec& X,bool check=false)const{
        if(!check&&(facet_full||graph[m]||facet_power<2))return false;
        struct Restore{
            int save=ray_clip;
            Restore(){ray_clip=1;}
            ~Restore(){ray_clip=save;}
        } reset;
        RayPrice r;
        for(const auto& w:ws){
            r.witness(w.mask,w.s,w.A);
            r.remember(w.mask,w.s,w.A,w.z);
        }
        AXIS(i){
            r.Y[i]=dotI(U[i],hint).mid();
            AXIS(j)r.metric[i][j]=i==j?I(1):pos(U[i][j]/roots[j]);
        }
        if(r.bad||(r.mask&keep)!=keep)return false;
        if(check&&r.mask!=all)return false;
        if(!(r.mask&bit(m)))r.ceiling[m]=1;
        Vec bound=X;bound[m].h=unit;
        r.init(&bound);
        r.mask=keep;
        r.span_prices=true;r.retained_mark=m;
        r.height_box=&X;
        r.propose(3,check);
        r.certify(d,U,[&](I L,const Vec& y,I h){d.add(y,L-h);});
        return true;
    }
    vector<string> diagnostic;
    void record(const List& ws,int rem,int depth){
        if((nodes!=7&&nodes%32000!=0)||diagnostic.size()>=36)return;
        ostringstream log;
        log<<"facet sample "<<nodes<<" remaining "<<rem<<" depth "<<depth<<" time "<<elapsed();
        for(const auto& w:ws)log<<" "<<w.str();
        diagnostic.push_back(log.str());
    }
    void search(List ws,List pool,int rem,int depth=0,const Data& parent={}){
        if(stop_now())return;
        ++nodes;record(ws,rem,depth);
        if(!rem)++boxes;
        if(!contract(ws)||!all_links(ws)||cell_obstruction(ws))return;
        if(first_leaf>=0)for(auto& u:ws)if(!order(u,ws))return;
        Data d,carry;
        if(!assemble(d,ws,depth>=2||!rem))return;
        d.append(parent);
        Vec hint{},X{},f{};
        if(!rem){
            if(!prune(d,hint,X,f))return;
            if(facet_power){
                bool shrink=false;
                for(auto& w:ws){
                    auto b=w.y.h-w.y.l;
                    if(!narrow_height(w,X,f))return;
                    if(b>unit/100000&&4*(w.y.h-w.y.l)<3*b)shrink=true;
                }
                if(!contract(ws))return;
                if(!shrink||depth>=maximum){
                    if(depth==0||depth==5||depth==12||depth>=maximum)
                        face_rays(d,ws,hint,X);
                    if((!depth||depth==6)&&leave(d,ws,hint))return;
                }
                if(d.exclude(&hint,nullptr,nullptr,&carry))return;
                if(shrink&&depth<maximum){search(ws,{},0,depth+1,carry);return;}
            }
            int choice=-1,label=-1;
            i64 width=0;
            for(int a=0;a<int(ws.size());++a){
                auto& w=ws[a];if(!survives(w,X))return;
                if(w.p->dotted&&w.y.h-w.y.l>width){
                    width=w.y.h-w.y.l;choice=a;label=-1;
                }
                EACH(j,w.p->contact)if(w.p->m[j]>cutoff&&w.p->m[j]!=w.p->last[j]&&
                            w.p->m[j]<high_limit&&w.p->b[j].h-w.p->b[j].l>width){
                    width=w.p->b[j].h-w.p->b[j].l;choice=a;label=j;
                }
            }
            if(depth<maximum&&choice>=0&&width>1){
                if(contact_split&&split_contacts(ws,[&](){search(ws,{},0,depth+1,carry);}))return;
                auto a=ws[choice];
                if(label>=0){
                    int l=a.p->m[label],h=a.p->last[label],k=h?(h+l)/2:2*l-1;
                    for(int dir:{0,1}){
                        Profile p=*a.p;
                        if(!p.band(label,dir?k+1:l,dir?h:k)||a.y.l>p.zmax.h)continue;
                        ws[choice]=Wall(p,I::raw(a.y.l,min(a.y.h,p.zmax.h)));
                        if(ws[choice].possible)search(ws,{},0,depth+1,carry);
                    }
                }else{
                    i64 lo=(a.y.l+a.y.h)/2,hi=lo;
                    for(int z=0;z<int(ws.size());++z)if(z!=choice){
                        vector<Range> parts;
                        allowed_y(a,ws[z],&parts);
                        for(size_t j=1;j<parts.size();++j)if(parts[j].lo-parts[j-1].hi>hi-lo){
                            lo=parts[j-1].hi;hi=parts[j].lo;
                        }
                    }
                    for(I y:{I::raw(a.y.l,lo),I::raw(hi,a.y.h)}){
                        ws[choice]=Wall(*a.p,y);
                        if(ws[choice].possible)search(ws,{},0,depth+1,carry);
                    }
                }
                return;
            }
            if(facet_power>=2&&test_next_turn(d,ws,hint,m))return;
            open_report(ws,d,depth);return;
        }
        if(!common(d,pool,rem)||!prune(d,hint,X,f))return;
        if(ws.size()>=2&&ws.size()<=5&&(ws.size()<=3||nodes%4==0)&&
           leave(d,ws,hint))return;
        if(facet_power>=2&&ws.size()>=2&&ws.size()<=4&&pool.size()>28&&
           (ws.size()==2||nodes%8==0)){
            int old=d.size();
            if(project_next_edges(d,ws,m))return;
            if(old!=d.size()&&!prune(d,hint,X,f))return;
        }
        for(auto& w:ws)if(!narrow_height(w,X,f))return;
        if(facet_power&&!contract(ws))return;
        Data compact=d.shortlist(hint);
        List next;vector<Plane> cuts;vector<Vec> boxes;
        for(auto w:pool){
            if(!(w.mask&rem)||!order(w,ws)||!narrow_height(w,X,f)||!narrow(w,ws))continue;
            ++tries;
            Data alt=compact;
            single(alt,w);
            for(auto& v:ws)both_walls(alt,w,v);
            if(facet_power){
                Plane p;Vec z{},h{};
                if(alt.exclude(nullptr,nullptr,&z,nullptr,&h,nullptr,&p))continue;
                if(!narrow_height(w,z,h))continue;
                boxes.push_back(z);cuts.push_back(p);
            }else if(alt.exclude())continue;
            next.push_back(w);
        }
        if(facet_power){
            bool changed=false;
            CommonSupport common(next,ws,cuts,rem,&boxes);
            if(!common.reduce(d,hint,changed,nullptr,&compact))return;
        }
        if(!common(d,next,rem)||!prune(d,hint,X,f))return;
        // Contract the assigned distances against all admissible
        // alternatives on each of the remaining directions.
        for(auto& w:ws)if(w.p->dotted){
            array<Range,N> supported;
            for(auto& u:next){
                auto r=allowed_y(w,u);
                EACH(i,u.mask&rem)supported[i].combine(r);
            }
            Range allowed(w.y.l,w.y.h);
            EACH(i,rem)allowed.meet(supported[i]);
            if(allowed.empty())return;
            if(allowed.lo!=w.y.l||allowed.hi!=w.y.h)w=Wall(*w.p,allowed.iv());
            if(!w.possible)return;
        }
        if(facet_power&&d.exclude(nullptr,nullptr,nullptr,&carry))return;
        int axis=select_axis(next,rem);
        assert(axis>=0);
        if(interim)for(auto& w:ws){
            if(!w.p->dotted||i128(w.y.h-w.y.l)*interim<=w.p->zmax.h||w.y.h-w.y.l<=1)continue;
            auto a=w;i64 k=(a.y.l+a.y.h)/2;
            for(I y:{I::raw(a.y.l,k),I::raw(k,a.y.h)}){
                w=Wall(*a.p,y);if(w.possible)search(ws,next,rem,0,carry);
            }
            return;
        }
        for(auto& w:next)if(w.mask&bit(axis)){
            if(stop_now())return;
            ws.push_back(w);
            search(ws,next,rem&~w.mask,0,carry);
            ws.pop_back();
        }
    }
    void run(const string& name){
        assert((n==9||n==10)&&m>=0&&m<n);
        assert(facet_floor>=354&&facet_floor<=550&&energy_limit==10000);
        assert(prior==0&&cutoff>=6&&!flag_tail&&leaves>=1&&budget>0);
        assert(!use_cap&&!use_face&&!simple_faces&&!corners&&!radial&&!chord&&!boost);
        if(facet_power){
            // The generic price of a singleton is not applicable here.
            // Only polygon comparisons in two unmarked axes are used.
            corners=3;radial=2;visible=0;setup_angles();
            complements=2;propagate=2;chart=3;
            mutual=3;planes=1;partners=15;share=0;
            if(n==9&&cutoff>=7)linkage=4,contact_split=2,cell_dimension=2,finite_links=1;
            simultaneous_limit=96;simultaneous_size=4;
            simultaneous_start=1;simultaneous_price=0;
            joint=1;
        }
        int rem=facet_full?all:keep;
        cout<<"marked "<<name<<" rank "<<n<<" axis "<<m+1<<" test "<<facet_floor
            <<"/1000 remaining "<<rem<<" bonds";
        AXIS(i)for(int j=0;j<i;++j)if(old_labels[i][j])
            cout<<" "<<j+1<<"-"<<i+1<<"-"<<old_labels[i][j];
        cout<<endl;
        orient_leaves();
        if(!region.empty())cout<<"facet condition "<<selection<<" ordered "
            <<first_leaf+1<<" "<<second_leaf+1<<endl;
        start(original);
        bool strong=false;
        EACH(j,graph[m])if(old_labels[m][j]>=4)strong=true;
        vector<Profile> domain;
        List pool;
        if(!strong&&!original.exclude()){
            domain=profiles();
            for(auto& p:domain){
                if(!(p.mask&rem)||p.m[m]>=4)continue;
                if(p.mask&~component(p.anchor,all))continue;
                int count=p.dotted?slices:1;
                for(int k=0;k<count;++k){
                    I y=p.dotted?I::raw(i128(p.zmax.h)*k/count,i128(p.zmax.h)*(k+1)/count):I(1);
                    if(!region.empty()&&!restrict_region(p,y))continue;
                    Wall w(p,y);
                    if(!w.possible)continue;
                    ++initial_count;
                    Data d=original;single(d,w);
                    if(d.exclude())continue;
                    pool.push_back(w);
                }
            }
            search({},pool,rem);
        }
        if(stop_now())for(const string& s:diagnostic)cout<<s<<endl;
        if(stop_now()||!region.empty())cout<<"facet prices "<<gp_calls<<" rays "
             <<gp_gains<<" gains "<<ct_leave<<" departures "<<ct_hits<<" continuations"<<endl;
        cout<<"facet profiles "<<domain.size()<<" active "<<pool.size()<<"/"<<initial_count
            <<" nodes "<<nodes<<" boxes "<<boxes<<" open "<<countopen<<" tests "<<tries
            <<" shifted "<<advanced<<" exact "<<accepted<<" seconds "<<elapsed()<<endl;
        if(!region.empty())cout<<(stop_now()?"FACET_PART_STOPPED":"FACET_PART_COVERED")<<endl;
        else cout<<(stop_now()?"FACET_STOPPED":"FACET_COVERED")<<endl;
    }
};
// Test the comparisons on the original, fully known Bugaenko chamber.
// Here q is a global maximum. The directly measured ratio between
// heights replaces the assumption that the chosen wall is greatest.
inline void facet_control(const List& ws,const Vec& xi){
    int m=0;AXIS(i)if(xi[m].l<xi[i].l)m=i;
    if(dotI(U[m],xi).l<unit/2||xi[m].l<unit/10)
        throw domain_error("no large marked coordinate");
    OnFacet q(m,100);
    I top=xi[m].hi();
    AXIS(i)if(xi[i].h>top.h)top=xi[i].hi();
    for(auto& w:ws){
        I h=(w.s-dotI(w.v,xi))/w.z;
        if(h.h>top.h)top=h.hi();
    }
    if(top.h>fracI(55,100).l)throw domain_error("fixture height cap");
    q.ratio=(top/xi[m].lo()).hi();
    boost=chord=0;facet_power=2;corners=3;radial=2;visible=0;setup_angles();
    complements=2;propagate=2;chart=3;
    facet_level=facet_two=1;
    q.start(q.original);
    Data d;
    if(!q.assemble(d,ws,true)||d.exclude()||!q.advanced)
        throw domain_error("rejected true facet");
    int before=d.size();
    if(!q.face_rays(d,ws,xi,matvec(U,xi),true)||d.impossible||d.size()<=before)
        throw domain_error("lost marked ray");
    cout<<"FACET_RAY_LIFT "<<d.size()-before<<" prices"<<endl;
    for(int k=0;k<d.size();++k){
        I h=0;
        AXIS(i)h+=I::exact(d.rows[k*(n+1)+i])*xi[i];
        if(h.h<d.rows[k*(n+1)+n])throw domain_error("failed facet inequality");
    }
    Vec trial{},X{},f{};
    if(!q.prune(d,trial,X,f))throw domain_error("lost facet cap");
    int tightened=0;
    for(auto w:ws){
        auto orig=w.y;
        if(!q.narrow_height(w,X,f)||w.y.h<orig.l||w.y.l>orig.h)
            throw domain_error("lost true facet distance");
        if(w.p->dotted&&w.anchor!=m){
            w=Wall(*w.p,I::raw(0,w.p->zmax.h));
            if(!q.narrow_height(w,X,f)||w.y.h<orig.l||w.y.l>orig.h)
                throw domain_error("lost hidden facet distance");
            ++tightened;
        }
    }
    // The greatest height may itself be at the unique dotted
    // direction. In that case choose a different mark solely to
    // test the distance interval with the measured coordinates.
    for(auto w:ws)if(w.p->dotted&&w.anchor==m){
        int j=m?0:1;
        OnFacet other(j,0);
        Vec actual=matvec(U,xi),heights=xi;
        heights[j]=I::raw(0,top.h);
        auto orig=w.y;
        w=Wall(*w.p,I::raw(0,w.p->zmax.h));
        if(!other.narrow_height(w,actual,heights)||w.y.h<orig.l||w.y.l>orig.h)
            throw domain_error("projection hides real distance");
        ++tightened;
    }
    if(!tightened)throw domain_error("unexercised facet interval");
    int orders=0;
    for(auto u:ws)for(auto v:ws)if(!(u.mask&v.mask)&&u.y.h>=v.y.l){
        q.first_leaf=first(u.mask);q.second_leaf=first(v.mask);
        i64 a=u.y.h,c=v.y.l;
        Wall first_wall=u,second_wall=v;
        if(!q.order(first_wall,{v})||!q.order(second_wall,{u})||
           first_wall.y.h!=a||second_wall.y.l!=c)
            throw domain_error("lost ordered coordinates");
        ++orders;
    }
    if(!orders)throw domain_error("unexercised order test");
    cout<<"FACET_ORDER_LIFT "<<orders<<" pairs"<<endl;
    cout<<"FACET_INTERVAL "<<tightened<<" hidden "<<facet_contractions<<" trims"<<endl;
    cout<<"FACET_LIFT axis "<<m+1<<" rows "<<d.size()<<" shifts "<<q.advanced
        <<" ratio "<<q.ratio<<" old height "<<xi[m]<<endl;
}
