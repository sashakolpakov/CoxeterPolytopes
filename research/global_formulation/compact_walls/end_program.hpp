#pragma once
#include "path_prices.hpp"
// Additional variables for a disjoint opening. r is the reciprocal
// edge cosh, H is the F-height at the far end, Y is its reverse height.
// Use a single copy for every comparison from that assigned opening.
// Eliminate them algebraically, adding only rows in the original xi.
inline int paths=0,path_stage=0;
inline bool path_control=false;
inline const vector<Wall>* path_actual=nullptr;
inline const Vec* path_xi=nullptr;
inline long long local_programs=0,local_rules=0,local_bounds=0,local_prices=0;
struct EndProgram{
    static constexpr int count=3*N;
    struct Term {int j;I a;};
    struct Bound {Form f{};double value=0;};
    struct Rule{
        Form rhs{};
        array<Term,4> v{};
        int arity=0;
        double b=0;
    };
    array<Bound,count> lower{},upper{};
    int used=0;
    vector<Rule> rules;
    const Vec& point;
    bool exercise;
    static int R(int i){return 3*i;}
    static int H(int i){return 3*i+1;}
    static int Y(int i){return 3*i+2;}
    bool has(int i)const{return used&bit(i);}
    static Form constant(I a){return {a,{}};}
    static Form forward(int i){return {0,-U[i]};}
    static Form orient(Form f,bool up){
        f.h=up?f.h.hi():f.h.lo();
        AXIS(i)f.v[i]=up?f.v[i].lo():f.v[i].hi();
        return f;
    }
    static bool small_form(const Form& f){
        if(absI(f.h).h>4096*unit)return false;
        AXIS(i)if(absI(f.v[i]).h>4096*unit)return false;
        return true;
    }
    double eval(const Form& f)const{
        double a=f.h.mid();
        AXIS(i)a-=f.v[i].mid()*point[i].mid();
        return a;
    }
    // Every auxiliary coordinate lies in [0,1]. Round the left down
    // and the affine right up. If a substitution would be expensive or
    // too close to a zero divisor, omit that optional substitution.
    void add(Form f,Term p,Term q={},Term t={},Term last={}){
        if(!small_form(f)||rules.size()>=6000)return;
        Rule m;
        m.rhs=orient(f,true);m.b=eval(m.rhs);
        for(auto u:{p,q,t,last})if(u.a.l){
            if(absI(u.a).h>256*unit)return;
            if(!has(u.j/3))return;
            m.v[m.arity++]={u.j,u.a.lo()};
        }
        if(!m.arity)return;
        rules.push_back(m);++local_rules;
    }
    void low(int k,Form f){add(I(-1)*f,{k,-1});}
    void high(int k,Form f){add(f,{k,1});}
    bool update(const Rule& m,int chosen){
        auto [id,c]=m.v[chosen];
        bool up=c.l>0;
        I mag=up?c:-c;
        if(mag.l<unit/8192)return false;
        auto selected=[&](int k)->const Bound&{
            Term t=m.v[k];
            return t.a.l>0?lower[t.j]:upper[t.j];
        };
        auto& old=up?upper[id]:lower[id];
        double b=m.b;
        for(int k=0;k<m.arity;++k)if(k!=chosen)
            b-=m.v[k].a.mid()*selected(k).value;
        double score=b/c.mid();
        if(up?score>=old.value-1.e-8:score<=old.value+1.e-8)return false;
        Form rest=m.rhs;
        for(int k=0;k<m.arity;++k)if(k!=chosen)
            rest=rest-m.v[k].a*selected(k).f;
        if(!small_form(rest))return false;
        // Product magnitude at most 4096*8192 on the dyadic grid.
        Form test=orient((I(up?1:-1)/mag)*rest,up);
        if(!small_form(test))return false;
        double value=eval(test);
        if(up?value>=old.value-1.e-8:value<=old.value+1.e-8)return false;
        old={test,value};++local_bounds;
        return true;
    }
    void price(Data& d){
        // Each bound is a consequence on its own. The hint affects only
        // the choice of which such bound to propagate along another row.
        for(int pass=0;pass<paths;++pass){
            bool change=false;
            for(size_t k=0;k<rules.size();++k){
                auto& r=rules[pass%2?rules.size()-1-k:k];
                for(int j=0;j<r.arity;++j)change|=update(r,j);
            }
            if(!change)break;
            bool cut=false;
            EACH(i,used)for(int j=R(i);j<=Y(i);++j){
                if(!exercise&&lower[j].value<=upper[j].value+1.e-9)continue;
                (upper[j].f-lower[j].f).at_least(d,0);
                cut=true;++local_prices;
            }
            if(cut&&!exercise)break;
        }
        if(paths<6||rules.empty()||d.impossible)return;
        for(int pass=0;pass<min(6,paths-5);++pass){
            Vec at=point;
            if(!exercise&&d.exclude(&at)){d.impossible=true;return;}
            if(!endpoint_price(rules,used,at,d)||exercise)break;
            if(d.impossible||d.size()>=47900)break;
            if(d.exclude()){d.impossible=true;++ep_success;break;}
        }
    }
    // A shared endpoint chart has two forward equations and two
    // inverse equations. Retain all their rectangular product supports.
    struct Turn{
        I a=0,r=0,h=0,y=0,x=0;
        friend Turn operator+(const Turn& p,const Turn& q){
            return {p.a+q.a,p.r+q.r,p.h+q.h,p.y+q.y,p.x+q.x};
        }
        friend Turn operator-(const Turn& p,const Turn& q){
            return {p.a-q.a,p.r-q.r,p.h-q.h,p.y-q.y,p.x-q.x};
        }
        friend Turn operator*(I k,const Turn& p){
            return {k*p.a,k*p.r,k*p.h,k*p.y,k*p.x};
        }
    };
    void reverse_equations(const DottedLength& e,I lo,I hi){
        int i=e.i;
        const Turn one{1},r{0,1},h{0,0,1},y{0,0,0,1},x{0,0,0,0,1};
        auto keep=[&](const Turn& p){
            add(constant(-p.a)-p.x*forward(i),{R(i),p.r},{H(i),p.h},{Y(i),p.y});
            ++ep_added;
        };
        I t0=e.L.lo(),t1=e.H.hi();
        I d0=(t0/(1+e.h)).lo(),d1=(t1/(1+e.l)).hi();
        keep(d0*(one+h)-x-y);
        keep(x+y-d1*(one+h));
        keep(d0*(x-y)-one+h);
        keep(one-h-d1*(x-y));
        // Each expression bounds a product from one side on a box.
        // The coefficient of the tangent is always nonnegative.
        auto bound=[&](const Turn& z,I a,I b,bool tangent,bool upper,int k){
            I c=k?(tangent?t1:e.h):(tangent?t0:e.l);
            I d=(bool(k)==upper)?a:b;
            Turn u=tangent?(upper?Turn{I(1)/e.t,-e.r/e.t}:Turn{e.alpha,-e.beta}):r;
            return c*z+d*u-(c*d)*one;
        };
        for(bool high:{false,true})for(int k:{0,1}){
            auto emit=[&](const Turn& w){keep(high?Turn{}-w:w);};
            emit(r+bound(y,0,hi,true,high,k)-h);
            for(int j:{0,1}){
                emit(bound(x,lo,hi,true,high,k)+bound(h,e.l,1,false,high,j)-one);
                emit(bound(h,e.l,1,true,high,k)-bound(x,lo,hi,false,!high,j)-y);
            }
        }
        // X^2+H^2=1+Y^2. Upper chords on one side, lower tangents
        // on the other. Y lies between zero and hi.
        for(I a:{lo,(lo+hi)/2,hi}){
            I b=I::exact(max(e.l.l,root(pos(1-square(a))).l));
            keep((2*a)*x+(2*b)*h-hi*y-(1+square(a)+square(b))*one);
        }
        for(I u:{I(0),hi/2,hi})
            keep((1+lo*hi+e.l-square(u))*one+(2*u)*y-(lo+hi)*x-(1+e.l)*h);
    }
    void opening(const DottedLength& e,const Vec* caps){
        int i=e.i,r=R(i),h=H(i),y=Y(i);
        used|=bit(i);
        I l=e.l,u=e.h;
        I zlo=j_lower(e.L),zhi=e.H.hi();
        if(caps){
            zlo=I::exact(max(zlo.l,(*caps)[i].l));
            zhi=I::exact(min(zhi.h,(*caps)[i].h));
            if(zlo.l>zhi.h){zlo=j_lower(e.L);zhi=e.H.hi();}
        }
        Form X=forward(i),one=constant(1);
        low(r,constant(l));high(r,constant(u));
        for(auto& g:e.low)low(r,Form{g.a,g.v});
        if(curves){
            auto g=radial_support(e);
            low(r,Form{g.a,g.v});
        }
        high(r,Form{e.high.a,e.high.v});
        low(y,Form{0,-e.R});high(y,X);
        if(unit_cap())high(y,Form{fracI(height_per_mille,1000)/e.k,-e.R});
        // H=r+tY. Also H +/- Y = exp(+/- length) (1 -/+ X).
        add({}, {r,1},{y,e.L},{h,-1});
        add({}, {r,-1},{y,-e.H},{h,1});
        if(l.l>=unit/512){
            I small=(1+e.L)/u,large=(1+e.H)/l;
            add(large*(one-X),{h,1},{y,1});
            add((-small)*(one-X),{h,-1},{y,-1});
            add((I(1)/small)*(one+X),{h,1},{y,-1});
            add((I(-1)/large)*(one+X),{h,-1},{y,1});
        }
        // X+rY=t. McCormick bounds over [l,u] x [0,zhi] and the
        // secant below / tangent above t=sqrt(1-r^2).
        add(X-constant(e.alpha+l*zhi),{r,-e.beta-zhi},{y,-l});
        add(X-constant(e.alpha),{r,-e.beta},{y,-u});
        add(constant(I(1)/e.t)-X,{r,e.r/e.t},{y,l});
        add(constant(I(1)/e.t+u*zhi)-X,{r,e.r/e.t+zhi},{y,u});
        if(paths>=6)reverse_equations(e,zlo,zhi);
        // Additional supports for H-aY at the same distance and X.
        EndChord edge(I::raw(l.l,u.h),I::raw(e.L.l,e.H.h),I::raw(zlo.l,zhi.h));
        if(edge.valid&&edge.x.h-edge.x.l>=unit/1024){
            I x0=edge.x.lo(),x1=edge.x.hi();
            for(I v:{I(0),fracI(2,5),fracI(7,10),fracI(9,10)}){
                I A=edge.at(x0,1,v.lo()),B=edge.at(x1,1,v.lo());
                Form rhs=constant(x0*B-x1*A)+(A-B)*X;
                add(rhs,{h,x0-x1},{y,v.lo()*(x1-x0)});
            }
        }
    }
    // Contact and height use the very same two reciprocal coshes.
    // Combine a linear price on the contact with the product identity.
    void height_contact(const Wall& a,const Wall& b,const DottedLength& x,
                        const DottedLength& y,I delta){
        int i=x.i,j=y.i;
        I scale=a.z*b.z;
        if(scale.h<=0)return;
        I g=pos(delta.lo()/scale.hi()).lo();
        if((delta.l>0||separate_support(a,b))&&g.l<unit/2)g=fracI(1,2);
        if(g.h>8*unit)return;
        I cap=unit_cap()?2*fracI(height_per_mille,1000):I(2);
        I radius2=1;
        if(use_face&&(n==9||n==10)&&g.l>cos_label(3).h)
            radius2=1-radius_floor(n-2);
        else if(unit_simple()&&(n==9||n==10)&&g.l>=unit/2)
            radius2=fracI(49,80);
        if(fold&&a.kinds==1&&b.kinds==1){
            cap=fracI(11,10);
            if(g.l>cos_label(3).h)radius2=fracI(ambient()==9?1:3,ambient()==9?5:20);
            else if(g.l>=unit/2)radius2=fracI(49,80);
        }
        if(radius2.l<=unit/50)return;
        I K=pos(U[i][j]/roots[j]),A=pos(x.R[j]/roots[j]),B=pos(y.R[i]/roots[i]);
        I P=dotI(x.R,matvec(G,y.R));
        Vec rest=a.p->residual+b.p->residual;
        auto support=[&](I intercept,I slope,bool lower){
            I c=P+intercept/(x.k*y.k),d=slope/(x.k*y.k);
            if(absI(c).h>128*unit||d.h>128*unit)return;
            for(int upper:{0,1}){
                I E=upper?cap:I(0),Z=upper?x.h*y.h:x.l*y.l;
                I ratio=d*Z;
                if(ratio.h==0)continue;
                I value=lower?(c+E*d).lo():(c-E*d).hi();
                if(curves){
                    circle_price(x,y,K,A,B,value,lower,[&](I a,I b,I v,bool down){
                        I sign=down?I(1):I(-1);
                        Form f{sign*v+ratio*E,-ratio*rest};
                        add(f,{R(i),sign*a},{R(j),sign*b},{Y(i),ratio*x.k},{Y(j),ratio*y.k});
                        ++curve_mix;++ep_contacts;
                    });
                    continue;
                }
                auto emit=[&](I X,I Y,I V){
                    for(int k:{0,1}){
                        I u=k?x.h:x.l;
                        bool opposite=lower?value.l<0:value.l>=0;
                        I v=(k^int(opposite))?y.h:y.l;
                        I sgn=lower?I(1):I(-1);
                        Form f{sgn*(V+value*u*v)+ratio*E,-ratio*rest};
                        add(f,{R(i),sgn*(A+X+value*v)},{R(j),sgn*(B+Y+value*u)},
                            {EndProgram::Y(i),ratio*x.k},{EndProgram::Y(j),ratio*y.k});
                        ++ep_contacts;
                    }
                };
                if(lower){
                    I f=x.r*y.t/x.t,h=y.r*x.t/y.t;
                    emit(f,h,x.t*y.t+f*x.r+h*y.r-K);
                }else for(int k:{0,1}){
                    I s=k?x.H:x.L,t=k?y.H:y.L;
                    emit(t*x.beta,s*y.beta,t*x.alpha+s*y.alpha-s*t-K);
                }
            }
        };
        if(g.l>=unit/2){
            I ceiling=root(pos((2-2*g)*radius2)).hi();
            for(I z:{fracI(1,4),fracI(1,2),fracI(3,4),I(1)}){
                I den=4-square(z),slope=16*z/square(den);
                I intercept=(4+square(z))/den-slope*z;
                if(g.l<unit)intercept=I::exact(min(intercept.l,(g-slope*ceiling).l));
                if((intercept+slope*cap).h<=g.l)continue;
                support(intercept,slope,true);
            }
        }
        if(scale.l>delta.h&&g.l>=unit/2){
            for(I z:{fracI(1,4),fracI(1,2)})
                support(1+square(z)/(2*radius2),z/radius2,false);
        }
    }
    void at_edge(int i,I b,I a,I k,const Vec& w){
        if(has(i))add({k,-w},{H(i),b},{Y(i),-a});
    }
    struct WallHeight{
        int j;
        I scale;
        Form rest;
    };
    WallHeight height(const Wall& a)const{
        int i=a.anchor;
        if(has(i))
            return {Y(i),root(pos(1-a.p->q)),Form{0,a.p->residual}};
        return {0,0,(I(1)/a.z)*Form{a.s,a.v}};
    }
    void feet(WallHeight a,WallHeight b,I g){
        if(g.l<=0||g.h>80*unit)return;
        I v=g.lo(),cost=root(absI(1-square(g)));
        if(g.h<unit){
            if(unit_pair()&&v.l>cosines[3].h)
                cost=pair_radius(v)*root(pos(1-square(v)));
            if(unit_simple()&&g.h<cosines[4].l)
                cost=root(fracI(49,80)*pos(1-square(v)));
        }
        add(constant(cost)-(a.rest+v*b.rest),{a.j,a.scale},{b.j,v*b.scale});
        add(constant(cost)-(b.rest+v*a.rest),{b.j,b.scale},{a.j,v*a.scale});
    }
    void check(const Vec& xi,const vector<Wall>& actual)const{
        array<I,count> data{};
        Vec x=matvec(U,xi);
        for(auto& a:actual)if(a.p->dotted&&has(a.anchor)){
            int i=a.anchor;
            I c=a.y*root(pos(1-a.p->q))/roots[i];
            I t=root(pos(1-square(c)));
            data[R(i)]=c;
            data[H(i)]=(1-t*x[i])/c;
            data[Y(i)]=(t-x[i])/c;
        }
        for(auto& r:rules){
            I h=0;
            for(int i=0;i<r.arity;++i)h+=r.v[i].a*data[r.v[i].j];
            if(h.l>r.rhs.eval(xi).h)throw domain_error("unsupported endpoint inequality");
        }
        EACH(i,used)for(int j=R(i);j<=Y(i);++j){
            if(lower[j].f.eval(xi).l>data[j].h||upper[j].f.eval(xi).h<data[j].l)
                throw domain_error("unsupported endpoint envelope");
        }
    }
    EndProgram(const vector<Wall>& ws,const Vec& hint,const Vec* caps,bool check=false)
        :point(hint),exercise(check){
        ++local_programs;
        for(auto& b:upper)b={constant(1),1};
        rules.reserve(1000);
        for(auto& w:ws)if(w.p->dotted){
            DottedLength e(w);
            if(e.valid)opening(e,caps);
        }
        if(!used)return;
        for(size_t p=0;p<ws.size();++p){
            auto& w=ws[p];
            int i=w.anchor;
            if(has(i)&&w.z.l>unit/2048){
                EACH(k,w.p->contact){
                    Vec h{};h[k]=-1;
                    feet(height(w),{0,0,{0,h}},w.beta[k]/w.z);
                }
            }
            for(size_t q=0;q<p;++q){
                auto& a=ws[q];
                int j=a.anchor;
                if(!has(i)&&!has(j))continue;
                I delta=pos(contact(w,a));
                if(has(i)&&has(j)){
                    DottedLength x(w),y(a);
                    auto edge=[&](I A,I B,I v,bool lower){
                        if(!lower){A=-A;B=-B;v=-v;}
                        add(constant(v),{R(i),A},{R(j),B});
                    };
                    length_relations(w,a,x,y,delta,edge);
                    if(paths>=7)height_contact(w,a,x,y,delta);
                }
                I m=w.z*a.z;
                if(m.l<unit/4096)continue;
                I g=delta/m;
                if((delta.l>0||separate_support(w,a))&&g.l<unit/2&&g.h>=unit/2)g.l=unit/2;
                feet(height(w),height(a),g);
            }
        }
    }
};
