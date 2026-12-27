#pragma once
// Necessary pair marginals for choices in the entire current disjunction.
// A conditional plane is used only while the corresponding candidate is live.
inline int mutual=0,partners=18,planes=0;
inline long long mutual_checks=0,mutual_cuts=0,mutual_pairs=0,mutual_axes=0,
    mutual_rows=0,mutual_bands=0;
// Capsule for the complete spatial vector, including every retained
// contact. Test a closed endpoint against the same support as the axes.
inline int vector_steps=0;
inline long long vector_tests=0,vector_cuts=0,vector_drops=0;
inline bool spatial_bound(Wall& w,const Plane& plane){
    if(!vector_steps||!plane.set()||!w.p->dotted||!w.p->q.h||w.y.h-w.y.l<unit/8192)
        return true;
    auto& p=*w.p;
    int i=w.anchor;
    I e=fracI(energy_limit,10000);
    I g=dotI(plane.image,p.residual),d=C[i][i],k=pos(1-p.q);
    I h=root(pos(k*e));
    if(unit_cap()&&h.h>fracI(height_per_mille,1000).h)h=fracI(height_per_mille,1000);
    auto failed=[&](i64 arg,bool left){
        ++vector_tests;
        I y=I::exact(arg),s=root(pos(d-k*square(y)));
        I A=plane.a[i]+g*y,q=d+p.q*square(y);
        I err=root(pos(q-square(A)))*plane.gap;
        if(left){
            // s <= x.v + y H, and x.v + y H is increasing in y.
            I b=root(pos(q*e));
            if(A.h<=(plane.h*root(pos(q))/root(e)).l)b=A*plane.h+err;
            return s.l>(b+y*h).h;
        }
        // s >= x.v. Both tests concern the whole subinterval.
        return A.l>=0&&(A*plane.h-err).l>s.h;
    };
    Range band(w.y.l,w.y.h);
    if(failed(band.hi,true)||failed(band.lo,false)){++vector_drops;return false;}
    for(bool left:{true,false}){
        i64 a=band.lo,b=band.hi;
        if(!failed(left?a:b,left))continue;
        for(int pass=0;pass<vector_steps&&b-a>1;++pass){
            i64 m=(a+b)/2;
            if(failed(m,left)==left)a=m;else b=m;
        }
        if(left)band.lo=a;else band.hi=b;
    }
    if(band.lo!=w.y.l||band.hi!=w.y.h){
        ++vector_cuts;
        w=Wall(p,band.iv());
    }
    return w.possible;
}
inline int share=0,strip_limit=0;
inline long long shared_caps=0,shared_seen=0,shared_own=0,shared_reverse=0,shared_misses=0;
inline bool cut_chart(const Vec& X,Wall& w);
inline int simultaneous_limit=0,simultaneous_start=2,simultaneous_price=0,simultaneous_size=6;
inline long long simultaneous_calls=0,simultaneous_checks=0,simultaneous_failed=0;
inline long long simultaneous_prices=0,simultaneous_drops=0;
inline long long mixed_box_rows=0,adaptive_rows=0;
struct CommonSupport{
    List& pool;
    const List& known;
    vector<Plane>& cuts;
    int remaining;
    array<vector<int>,N> axis;
    vector<uint8_t> live;
    vector<int8_t> notes;
    vector<vector<Range>> allowed;
    vector<int> owner;
    const vector<Vec>* enclosures;
    int length;
    CommonSupport(List& pool,const List& known,vector<Plane>& cuts,int remaining,
                  const vector<Vec>* boxes=nullptr):
        pool(pool),known(known),cuts(cuts),remaining(remaining),live(pool.size(),1),
        enclosures(boxes),length(int(pool.size())){
        assert(!boxes||boxes->size()==pool.size());
        assert(cuts.size()==pool.size());
        for(int a=0;a<length;++a)EACH(i,pool[a].mask&remaining)axis[i].push_back(a);
        if(length<=220)notes.resize(length*length,-1);
        if(mutual>=3&&length<=220){
            for(int p=0;p<int(known.size());++p){
                auto& w=known[p];
                if(!w.p->dotted||w.y.h==w.y.l)continue;
                owner.push_back(p);
                auto& row=allowed.emplace_back();
                for(int a=0;a<length;++a){
                    auto range=allowed_y(w,pool[a]);
                    if(boxes&&share>=2&&live[a]){
                        ++shared_seen;
                        Wall trial=w;
                        if(!cut_chart((*boxes)[a],trial)||(share>=3&&!spatial_bound(trial,cuts[a])))
                            range={};
                        else{
                            Range earlier=range;
                            range.meet({trial.y.l,trial.y.h});
                            shared_reverse+=range.lo!=earlier.lo||range.hi!=earlier.hi;
                        }
                        if(range.empty()){live[a]=0;++shared_misses;}
                    }
                    row.push_back(range);
                }
            }
        }
    }
    bool test(int a,int b)const{
        const Wall& u=pool[a];const Wall& v=pool[b];
        if(u.mask&v.mask)return false; // cannot be distinct assignments
        ++mutual_checks;
        if(enclosures)AXIS(i){
            I x=(*enclosures)[a][i],y=(*enclosures)[b][i];
            if(x.l>y.h||y.l>x.h){++shared_caps;return false;}
        }
        if(cuts[a].disjoint(cuts[b])){++mutual_cuts;return false;}
        for(auto& row:allowed)if(max(row[a].lo,row[b].lo)>min(row[a].hi,row[b].hi)){
            ++mutual_bands;return false;
        }
        return mutual<2||pair_allowed(u,v);
    }
    bool okay(int a,int b){
        if(notes.empty())return test(a,b);
        int index=max(a,b)*length+min(a,b);
        auto& t=notes[index];
        if(t<0)t=test(a,b);
        return t;
    }
    // Each alternative encloses every X_j. Find two signed coordinates
    // for which a common linear price improves on the proposal. The
    // interval of useful slopes chooses a multiplier only.
    void mixed_boxes(const vector<int>& group,Data& d,const Vec& hint)const{
        if(!enclosures)return;
        int ids[20]{},k=0;
        for(int a:group)if(live[a]){
            if(k==20)return;
            ids[k++]=a;
        }
        if(k<2)return;
        double gap[2*N][20]{};
        int useful=0;
        bool any[20]{};
        AXIS(j){
            double x=dotI(U[j],hint).mid();
            for(int a=0;a<k;++a){
                I v=(*enclosures)[ids[a]][j];
                gap[2*j][a]=double(v.l)/unit-x;
                gap[2*j+1][a]=x-double(v.h)/unit;
                for(int s:{2*j,2*j+1})if(gap[s][a]>1e-6){
                    useful|=bit(s);any[a]=true;
                }
            }
        }
        for(int a=0;a<k;++a)if(!any[a])return;
        double best=0;int first=-1,second=-1;
        double coef=0;
        EACH(i,useful)EACH(j,useful&(bit(i)-1)){
            if(j/2==i/2)continue;
            double left=0,right=1;
            for(int a=0;a<k&&left<right;++a){
                double x=gap[i][a],y=gap[j][a];
                if(x<=0&&y<=0){right=0;break;}
                if(x<=0)right=min(right,y/(y-x));
                if(y<=0)left=max(left,y/(y-x));
            }
            if(left>=right)continue;
            double t=.5*(left+right),value=1;
            for(int a=0;a<k;++a)value=min(value,t*gap[i][a]+(1-t)*gap[j][a]);
            if(value>best){best=value;first=i;second=j;coef=t;}
        }
        if(first<0||!isfinite(coef)||coef<0||coef>1)return;
        I w=I::exact(i64(unit*coef));
        I a=first%2?-w:w,b=second%2?w-1:1-w;
        int i=first/2,j=second/2;
        Vec m=a*U[i]+b*U[j];
        I value=2;
        for(int r:group)if(live[r]){
            const auto& x=(*enclosures)[r];
            I price=a*x[i]+b*x[j];
            if(price.l<value.l)value=price.lo();
        }
        if(value.l>dotI(m,hint).h){
            d.add(m,value);++mixed_box_rows;
        }
    }
    // Try to separate the hint from the convex hull of the spherical
    // caps. A subgradient of the least supported height is the point
    // at which a worst cap supports the given direction. Only test()
    // can add a row, by a full interval computation on every live cap.
    template<class Function>
    void choose_normal(const vector<int>& group,const Vec& mean,const Vec& hint,Function test)const{
        using DVec=array<double,N>;
        DVec m{},x{};
        AXIS(i){
            m[i]=mean[i].mid();
            AXIS(j)x[i]+=C[i][j].mid()*hint[j].mid();
        }
        int total=0;
        for(int a:group)if(live[a]){
            double value=0;
            AXIS(i)value+=cuts[a].a[i].mid()*hint[i].mid();
            if(value>=cuts[a].h.mid())return;
            ++total;
        }
        if(total<2)return;
        auto norm=[](const DVec& v){
            double r=0;
            AXIS(i){
                r+=v[i]*v[i];
                EACH(j,graph[i]&(bit(i)-1))r+=2*G[i][j].mid()*v[i]*v[j];
            }
            return r;
        };
        for(int pass=0;pass<14;++pass){
            double size=norm(m);
            if(!(size>1e-10&&size<1e6))return;
            double scale=1/sqrt(size),target=0;
            AXIS(i){
                m[i]*=scale;
                if(!isfinite(m[i])||abs(m[i])>200)return;
                target+=m[i]*hint[i].mid();
            }
            int id=-1;double low=10,cosine=0,sine=0;
            for(int a:group)if(live[a]){
                const Plane& p=cuts[a];
                double t=0;
                AXIS(j)t+=m[j]*p.image[j].mid();
                if(t<0)return;
                t=min(t,1.);
                double s=sqrt(max(0.,1-t*t));
                double h=t*p.h.mid()-s*p.gap.mid();
                if(h<low){low=h;id=a;cosine=t;sine=s;}
            }
            if(id<0)return;
            if(low>target+1e-8){
                Vec v{};
                AXIS(i)v[i]=I::exact(i64(unit*m[i]));
                auto before=mutual_rows;
                test(v);
                if(mutual_rows>before)++adaptive_rows;
                return;
            }
            const auto& p=cuts[id];
            DVec grad{};
            double slope=sine>1e-8?p.gap.mid()/sine:0;
            AXIS(i)grad[i]=(p.h.mid()+slope*cosine)*p.a[i].mid()-slope*m[i]-x[i];
            double step=norm(grad);
            if(!(step>1e-12&&step<20))return;
            double rate=min(1.25,1.3*(target-low+1e-5)/step);
            AXIS(i)m[i]+=rate*grad[i];
        }
    }
    // Take the minimum of a common linear price over an entire group.
    // No sign or size condition on the proposed direction is used.
    void price(const vector<int>& group,Data& d,const Vec& hint)const{
        Vec mean{};int total=0;
        for(int a:group)if(live[a]){
            if(!cuts[a].set())return;
            mean=mean+cuts[a].a;++total;
        }
        if(!total||total>partners)return;
        mean=fracI(1,total)*mean;
        AXIS(j)mean[j]=I::exact((mean[j].l+mean[j].h)/2);
        auto test_direction=[&](const Vec& m){
            I best=1,r2=dotI(m,matvec(G,m));
            if(r2.l<unit/10000||r2.h>4*unit)return;
            I bound=dotI(m,hint);
            best=root(r2).hi();
            for(int a:group)if(live[a]){
                const auto& p=cuts[a];
                I k=dotI(m,p.image);
                if(k.l<0)return;
                I h=k*p.h-root(pos(r2-square(k)))*p.gap;
                if(h.l<best.l)best=h.lo();
                if(best.l<=bound.h)return;
            }
            d.add(m,best);++mutual_rows;
        };
        test_direction(mean);
        if(planes==2)for(int a:group)if(live[a])test_direction(cuts[a].a);
        if(planes>=4)choose_normal(group,mean,hint,test_direction);
    }
    // Complete a choice on one unassigned axis by choosing alternatives
    // on the others. A timeout or a wide pool leaves this test undecided.
    bool simultaneous(const Data& d,bool& changed){
        if(!simultaneous_limit||length<=1||countbits(remaining)<2||
           int(known.size())<simultaneous_start)return true;
        vector<int> roster;
        EACH(i,remaining)roster.push_back(i);
        auto count=[&](int i){
            int c=0;
            for(int a:axis[i])if(live[a])++c;
            return c;
        };
        sort(roster.begin(),roster.end(),[&](int i,int j){
            return pair{count(i),i}<pair{count(j),j};});
        int active=0;
        for(int k:roster){
            int size=count(k);
            if(!size)return false;
            if(size>partners||countbits(active)>=simultaneous_size)break;
            active|=bit(k);
        }
        if(countbits(active)<2)return true;
        ++simultaneous_calls;
        vector<int> selected;
        vector<unsigned char> witness(length,0);
        int quota=simultaneous_limit;
        vector<int8_t> tested;
        if(simultaneous_price&&length<=128)tested.resize(length*length,-1);
        auto together=[&](int a,int b)->bool{
            if(!okay(a,b))return false;
            if(tested.empty())return true;
            int8_t& value=tested[max(a,b)*length+min(a,b)];
            if(value>=0)return value;
            if(quota<=0)return true;
            --quota;++simultaneous_prices;
            auto check=[&](){
                Wall u=pool[a],v=pool[b];
                auto shrink=[](Wall& p,const Wall& q){
                    Range band=allowed_y(p,q);
                    if(band.empty())return false;
                    if(p.y.l!=band.lo||p.y.h!=band.hi)p=Wall(*p.p,band.iv());
                    return p.possible;
                };
                if(!shrink(u,v)||!shrink(v,u))return false;
                Data child=d;
                auto impose=[&](int k){
                    if(cuts[k].set())child.add(cuts[k].a,cuts[k].h);
                    if(enclosures&&simultaneous_price>=2){
                        const Vec& box=(*enclosures)[k];
                        AXIS(j){
                            if(box[j].l>0)child.add(U[j],box[j].lo());
                            if(box[j].h<unit)child.add(-U[j],-box[j].hi());
                        }
                    }
                };
                impose(a);impose(b);
                cached(child,u);cached(child,v);
                if(simultaneous_price>=3)for(auto& p:known){
                    cached(child,u,&p);cached(child,v,&p);
                }
                cached(child,v,&u);
                if(child.size()>46000)return true;
                return !child.exclude();
            };
            value=check();
            simultaneous_drops+=!value;
            return value;
        };
        auto extend=[&](auto&& self,int uncovered)->bool{
            if(!uncovered){
                for(int a:selected)witness[a]=1;
                return true;
            }
            if(quota<=0)return true;
            int i=-1;
            for(int k:roster)if(uncovered&bit(k)){i=k;break;}
            assert(i>=0);
            for(int b:axis[i])if(live[b]){
                if(--quota<0)return true;
                ++simultaneous_checks;
                bool ok=true;
                for(int a:selected)if(!together(a,b)){ok=false;break;}
                if(!ok)continue;
                selected.push_back(b);
                bool done=self(self,uncovered&~pool[b].mask);
                selected.pop_back();
                if(done)return true;
            }
            return false;
        };
        for(int i:roster)if(active&bit(i)){
            bool found=false;
            for(int a:axis[i])if(live[a]){
                if(quota<=0)return true;
                if(witness[a]){found=true;continue;}
                selected.push_back(a);
                bool ok=extend(extend,active&~pool[a].mask);
                selected.pop_back();
                if(ok)found=true;
                else{
                    live[a]=0;changed=true;++simultaneous_failed;
                }
            }
            if(!found)return false;
        }
        return true;
    }
    bool reduce(Data& add,const Vec& hint,bool& changed,vector<Range>* hulls=nullptr,
                const Data* reduced=nullptr){
        for(int sweep=0;sweep<4;++sweep){
            bool progress=false;
            EACH(i,remaining){
                int active=0;
                for(int b:axis[i])if(live[b])++active;
                if(!active){++mutual_axes;return false;}
                if(active>partners)continue;
                for(int a=0;a<length;++a)if(live[a]&&!(pool[a].mask&bit(i))){
                    bool found=false;
                    for(int b:axis[i])if(live[b]&&okay(a,b)){found=true;break;}
                    if(!found){
                        live[a]=0;progress=changed=true;++mutual_pairs;
                    }
                }
            }
            if(!progress)break;
        }
        if(reduced&&!simultaneous(*reduced,changed))return false;
        if(planes)EACH(i,remaining){
            if(planes==3||planes>=5)mixed_boxes(axis[i],add,hint);
            price(axis[i],add,hint);
        }
        if(hulls)for(size_t j=0;j<allowed.size();++j){
            int u=owner[j];
            EACH(i,remaining){
                Range range;
                for(int a:axis[i])if(live[a])range.combine(allowed[j][a]);
                (*hulls)[u].meet(range);
                if((*hulls)[u].empty())return false;
            }
        }
        int j=0;
        for(int a=0;a<length;++a)if(live[a]){
            if(j!=a)pool[j]=pool[a];
            ++j;
        }
        pool.erase(pool.begin()+j,pool.end());
        return j>0;
    }
};
