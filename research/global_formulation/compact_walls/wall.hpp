#pragma once
#include "price.hpp"
#include "pair.hpp"
inline bool use_cap=true,use_face=true;
inline int single_depth=2,pair_depth=1;
inline int simple_faces=1;
// For the face perpendicular to I2(7), all unit walls are original
// ambient units. No such identity is presumed for any other lift.
inline int vertical=0;
inline bool unit_cap(){return use_cap||vertical;}
inline bool unit_simple(){return simple_faces||vertical;}
inline bool unit_pair(){return use_face||vertical;}
inline int angular=0,edge_exchange=0;
inline long long exchange_rows=0;
inline I projected_cost(int d){
    if(vertical&&d==n-2)return fracI(1,5);
    return pos(fracI(energy_limit,10000)-radius_floor(d));
}
inline I pair_radius(I cosine){
    I d=root(vertical?fracI(1,5):1-radius_floor(n-2)),cap=root(projected_cost(n-2));
    if(cosine.l<=cos_label(6).h||cosine.l>=unit)return cap;
    I c=cosine.lo();
    I f=pos(1-3*(1-square(c))/square(c));
    I t=root(f).lo();
    I a=d*root(pos(1-square(t)))/(1-d*t);
    return a.h<cap.h?a.hi():cap;
}
// The projection onto two walls bounds every nonnegative linear
// combination of their heights. Use the lower contact for both the
// radius and the squared lengths of the test vectors.
inline void two_heights(Data& d,I f,const Vec& u,I z,I g,const Vec& v,I w,I cosine){
    if(!angular||!unit_pair()||(n<9&&!vertical)||cosine.l<=cos_label(3).h||cosine.l>=unit)return;
    I c=cosine.lo(),b=pair_radius(c),h=b*root(pos(1-square(c)));
    I a=w.lo(),e=z.lo();
    d.add(a*u+(e*c)*v,a*f+(e*c)*g-z*w*h);
    d.add((a*c)*u+e*v,(a*c)*f+e*g-z*w*h);
    d.add(a*u+e*v,a*f+e*g-z*w*b*root(pos(2-2*c)));
}
// Lift a compact Coxeter face back across D4 or a terminal Bj.
// Class zero is perpendicular to every removed node. The positive
// classes record which one of the available leaves is joined by a
// simple bond. This mode is confined to labelled through-face tests.
inline bool spectrum(I,I);
inline int fold=0,classes=0,attached=0;
inline Marks paint{};
inline I norm_factor[4][4]{},correction[4][4]{};
inline long long lifted_walls=0,lifted_pairs=0,lifted_rows=0;
inline I black_min,triangle_s;
inline int ambient(){return n+(fold==1?4:fold==7?2:fold);}
inline bool near_diameter=false;
// The uniform nine-dimensional estimate is on ORIGINAL unit walls.
// The five-dimensional comparison itself has no unit wall cap.
inline bool marked_fork(){return n==5&&fold==1&&near_diameter&&family!='X';}
inline I original_height(){return marked_fork()?fracI(21,50):fracI(11,20);}
// The choice of centre is made once in the ambient chamber.
// A projected prior, if any, is established separately on the face.
inline int ambient_floor(){
    int top=ambient();assert(top==9||top==10);
    return near_diameter?(top==9?9917:9979):(top==9?9000:9500);
}
inline void initialize_lifts(){
    classes=0;attached=0;paint.fill(0);
    if(!fold)return;
    // 1 denotes D4, 2,3,4 denote B2,B3,B4.
    if(family!='X'){
        assert(ambient()==9||ambient()==10);
        I floor=fracI(ambient_floor(),10000);
        black_min=(root(pos(floor-fracI(energy_limit,10000)))/2).lo();
    }
    if(fold==7){
        assert(n==7&&family=='E'&&rank_main==7);
        I c=cos_label(7);
        triangle_s=root(fracI(1,4)/(1-square(c))-1);
        classes=1;norm_factor[0][0]=1;
        return;
    }
    assert(fold>=1&&fold<=4);
    classes=fold==1?4:fold==4?2:3;
    if(family=='X'){} // actual example uses its own numbering
    else if(fold==1&&family=='F'&&rank_main==4)paint[2]=1,paint[3]=2;
    else if(fold==1&&family=='B'&&rank_main==3)paint[0]=1,paint[1]=2;
    else if(family=='B'&&rank_main>=4)paint[rank_main-1]=1;
    else throw invalid_argument("unknown lifted face");
    AXIS(i)if(paint[i])attached|=bit(i);
    auto length=[](int k){
        if(!k)return I(1);
        if(k==2&&fold==3)return fracI(1,2);
        return root(fracI(1,2));
    };
    for(int i=0;i<classes;++i)for(int j=0;j<classes;++j){
        norm_factor[i][j]=length(i)*length(j);
        correction[i][j]=0;
        if(i&&j)correction[i][j]=i==j?(i==2&&fold==3?fracI(3,4):fracI(1,2)):
                        (fold==1?fracI(1,4):root(2)/4);
    }
}
#include "fork_contact.hpp"
inline bool may_lift(int a,int b,I delta,I scale){
    if(marked_fork()&&!fork_contact(a,b,delta,scale)){++fg12_pairs;return false;}
    if(!a&&!b)return true;
    return spectrum(delta*norm_factor[a][b]-scale*correction[a][b],scale);
}
inline int choices(const Vec& beta,I z){
    int result=0;
    for(int k=0;k<classes;++k){
        bool ok=true;
        AXIS(i)if(!may_lift(k,paint[i],beta[i],z)){ok=false;break;}
        if(ok)result|=bit(k);
    }
    if(!result)++lifted_walls;
    return result;
}
inline bool compatible_lifts(int p,int q,I a,I scale){
    EACH(i,p)EACH(j,q)if(may_lift(i,j,a,scale))return true;
    ++lifted_pairs;return false;
}

// In a chamber on a D4 face a nontrivially attached side
// corresponds to a D5 face upstairs. It need not be Coxeter.
// Use the independent radius estimate for this case only.
inline int small_faces=0;
inline long long sf_walls=0,sf_pairs=0,sf_supports=0;
inline int attached_floor(){
    if(fold==1)return n==6?3178:3090;
    return fold==2?7150:fold==3?4480:3090;
}
inline int ridge_floor(){return n==7?4480:n==6?3090:2679;}
inline I fibre_radius(int threshold,int price){
    return root(pos(fracI(threshold-price,10000)));
}
inline I fibre_height(int kinds){
    I limit=original_height();
    if(!small_faces||fold<1||fold>4)return 1;
    if(kinds==1)return limit;
    I other=fibre_radius(energy_limit,attached_floor());
    return (kinds&1)?I::exact(max(limit.h,other.h)):other;
}
inline void fibre_linear(Data& d,I r,I s,const Vec& v,I z){
    d.add(v,s-z*r);++sf_walls;
}
inline void fibre_edge(Data& d,I R,I c,I s,const Vec& v,I z,I t,const Vec& u,I w){
    I scale=z*w;
    I H=R*root(pos(1-square(c)));
    d.add(w.lo()*v+(z.lo()*c)*u,w.lo()*s+z.lo()*c*t-scale*H);
    d.add((w.lo()*c)*v+z.lo()*u,w.lo()*c*s+z.lo()*t-scale*H);
    d.add(w.lo()*v+z.lo()*u,w.lo()*s+z.lo()*t-scale*R*root(pos(2-2*c)));
    ++sf_pairs;lifted_rows+=3;
}
inline void colour_facet(Data& d,int kinds,I s,const Vec& v,I z){
    if(small_faces){
        if(!(kinds&1)&&energy_limit<=attached_floor()){d.impossible=true;return;}
        if(kinds!=1)fibre_linear(d,fibre_height(kinds),s,v,z);
        return;
    }
    if((kinds&1)||fold<2||fold>3)return;
    int floor=fold==2?7150:4480;
    if(energy_limit<=floor){d.impossible=true;return;}
    d.add(v,s-z*root(fracI(energy_limit-floor,10000)));
    ++lifted_rows;
}
inline void colour_ridge(Data& d,I s,const Vec& v,I z,I t,const Vec& u,I w,I h){
    if(!small_faces&&fold!=2)return;
    I scale=z*w;
    if(scale.l<=unit/5000||h.l<=(cos_label(3)*scale).h||h.h>=scale.l)return;
    int cost=small_faces?ridge_floor():4480;
    if(energy_limit<=cost){d.impossible=true;return;}
    I c=(h.lo()/scale.hi()).lo(),R=fibre_radius(energy_limit,cost);
    fibre_edge(d,R,c,s,v,z,t,u,w);
}
inline void projected_height(Data& d,int kinds,I s,const Vec& v,I z){
    colour_facet(d,kinds,s,v,z);
    if(kinds==1)d.add(v,s-z*original_height());
    if(!(kinds&1)&&black_min.l>0)d.add(-v,z*black_min-s);
    ++lifted_rows;
}
inline void projected_pair(Data& d,I s,const Vec& v,I z,I t,const Vec& u,I w,I h){
    I product=z*w;
    if(h.l<=0||product.l<=unit/5000||h.h>=product.l)return;
    if(h.h<(cos_label(4)*product).l){
        d.add(w.lo()*v+z.lo()*u,w.lo()*s+z.lo()*t-product*root(fracI(49,80)));
        ++lifted_rows;
    }else if(h.l>(cos_label(3)*product).h){
        I c=(h.lo()/product.hi()).lo();
        I b=root(ambient()==9?fracI(1,5):fracI(3,20));
        I a=b*root(pos(1-square(c)));
        d.add(w.lo()*v+(z.lo()*c)*u,w.lo()*s+z.lo()*c*t-product*a);
        d.add((w.lo()*c)*v+z.lo()*u,w.lo()*c*s+z.lo()*t-product*a);
        d.add(w.lo()*v+z.lo()*u,w.lo()*s+z.lo()*t-product*b*root(pos(2-2*c)));
        lifted_rows+=3;
    }
}
// An old or new perpendicular wall is an unchanged unit normal.
// A projected distance greater than one can correspond to a multiple
// bond in the ambient chamber. Price the unchanged wall in that pair.
// On a pair with a positive Coxeter contact, use the union when
// the box includes both a high finite label and a disjoint distance.
inline I contact_cap(I h,I product){
    I H=original_height().hi();
    if(product.l<=unit/5000||h.l<=(cos_label(3)*product).h)return H;
    i64 best=0;
    if(h.l<=product.h){
        I g=(h.lo()/product.hi()).lo();
        for(int m=4;m<=cutoff+1;++m){
            I u=cos_label(m);
            if(u.h>=g.l){
                if(u.l>g.l)g=u.lo();
                break;
            }
        }
        I cost=ambient()==9?fracI(1,5):fracI(3,20);
        best=root(pos((1-square(g))*cost)).h;
    }
    if(h.h>=product.l&&h.h>0)
        best=max(best,root(pos(1-square(product.lo()/h.hi()))).h);
    return I::exact(min(H.h,best));
}
inline I white_limit(int options,I h,I product){
    I top=original_height().hi();
    if(product.l<=unit/5000||h.h<=0)return top;
    i64 bound=0;
    EACH(b,options){
        I value=h*norm_factor[0][b];
        if(!spectrum(value,product))continue;
        I a=contact_cap(value,product);
        if(a.h>=top.h)return top;
        bound=max(bound,a.h);
    }
    return bound?I::exact(bound):top;
}
inline void lifted_white(Data& d,I s,const Vec& v,I z,int options,I delta,I product){
    I b=white_limit(options,delta,product);
    if(b.h<original_height().h){
        d.add(v,s-z*b);++lifted_rows;
    }
}
// Displacements along the deleted axes are still visible from
// any known closing wall. Use only the projected height variables.
extern int prior;
inline I removed_room(){
    int floor=max(prior,n==5?4480:n==6?7150:8000);
    return root(1-fracI(floor,10000));
}
inline int lift_depth=0,deleted_rank=0,unfold_level=0;
inline long long regained_shadows=0,regained_pairs=0,regained_cuts=0;
struct Hidden{
    Vec shift{},row{},sep{};
    I length,hidden,minimum,maximum;
    I entry[4]{},relative[4]{};
};
inline array<Hidden,4> deleted;
inline I deleted_entry(int j,int k){
    if(fold==7){
        I c=cos_label(7);
        return (j==k?I(1):c)/(1-square(c));
    }
    if(fold==1)return j==3||k==3?I(j==k?4:2):I(j==k?2:1);
    int a=min(j,k)+1,b=max(j,k)+1;
    return b==fold?(a==fold?I(a):a*root(2)):I(2*a);
}
inline int deleted_node(int kind){return kind==1?0:fold==1?kind-1:fold-1;}
inline void prepare_deleted(){
    deleted_rank=0;
    if(!fold||fold==7||!lift_depth||family=='X')return;
    deleted_rank=fold==1?4:fold;
    I remaining=root(pos(fracI(ambient_floor(),10000)-fracI(min(energy_limit,ambient_floor()),10000)));
    I room=removed_room();
    for(int h=0;h<deleted_rank;++h){
        Hidden& a=deleted[h];a=Hidden{};
        I d=deleted_entry(h,h);
        // In D4 with only the first leaf marked, the two unused
        // leaves have identical projected coefficients. Average
        // their hidden heights for the two symmetric inequalities.
        bool spin=fold==1&&countbits(attached)==1&&(h==1||h==2);
        if(spin&&h==2){a.length=0;continue;}
        auto weight=[&](int j){
            return spin?(deleted_entry(1,j)+deleted_entry(2,j))/2:deleted_entry(h,j);
        };
        a.hidden=root(spin?fracI(3,2):d);
        a.maximum=room*a.hidden;
        a.minimum=remaining*a.hidden;
        for(int j=0;j<deleted_rank;++j){
            I v=remaining*weight(j)/root(deleted_entry(j,j));
            if(v.l<a.minimum.l)a.minimum=v;
        }
        for(int t=1;t<classes;++t){
            int r=deleted_node(t);
            I z=2*norm_factor[0][t];
            a.entry[t]=deleted_entry(h,r)/z;
            for(int j=0;j<deleted_rank;++j){
                I f=z*weight(j)/deleted_entry(r,j);
                if(f.h>a.relative[t].h)a.relative[t]=f.hi();
            }
        }
        AXIS(i)a.shift[i]=a.entry[paint[i]];
        a.row=matvec(C,a.shift);
        a.length=root(d+dotI(a.row,a.shift));
        AXIS(i){
            I k=pos(a.row[i]/(roots[i]*a.length)).lo();
            if(k.l>0&&k.l<unit)
                a.sep[i]=released_price(k);
        }
    }
}
inline void deleted_rows(Data& d,int kinds,I s,const Vec& v,I z,int mask){
    for(int h=0;h<deleted_rank;++h){
        const auto& a=deleted[h];
        if(a.length.l<=0)continue;
        I base=dotI(a.shift,v);
        if(!kinds)continue;
        i64 low=INT64_MAX,high=0,coef=0;
        EACH(t,kinds){
            I A=(base+z*a.entry[t])/a.length;
            low=min(low,max(i64(0),A.l));high=max(high,A.h);
            coef=max(coef,a.relative[t].h);
        }
        if(high<=0||s.h<=0)continue;
        I t=1;
        if(s.l<high)t=(s.lo()/I::exact(high)).lo();
        if(low<s.h)t=I::exact(min(t.l,(I::exact(low)/s.hi()).l));
        I threshold=a.length*j_lower(t);
        auto compare=[&](Vec r,I b){
            if(b.l<=0)return;
            d.add(r,b-a.maximum);
            EACH(j,attached){
                Vec c=r;c[j]+=a.relative[paint[j]];
                d.add(c,b);
            }
            if(!(kinds&1)&&z.l>unit/5000){
                I k=I::exact(coef);
                d.add(z*r-k*v,z*b-k*s);
            }
            if(lift_depth>=2)EACH(j,attached){
                for(I w:{fracI(4,5),fracI(12,13)}){
                    I k=a.hidden/root(pos(1-square(w)));
                    d.add(r-(k*w)*U[j],b-k);
                }
            }
        };
        compare(a.row,threshold);++regained_shadows;
        if(high<=s.l){
            EACH(j,mask)if(a.sep[j].l>0){
                compare(a.row+a.length*U[j],a.length*a.sep[j]);++regained_pairs;
            }
        }else if(low>s.h){
            I r=s.hi()/I::exact(low);
            d.add(-a.row,a.minimum-a.length*r);++regained_cuts;
        }
    }
}
// Retain both original wall heights in a pair with an attachment.
// See the support for a linear combination of projected heights.
inline long long ambient_pair_rows=0,ambient_pair_cells=0;
inline I ambient_allowance(I a,I b,I h,I z,int dim){
    I cap=original_height()*(a+b);
    if(h.l<=0||z.l<=0)return cap.hi();
    I g=pos(h/z),best=0;
    if(g.l<=cos_label(3).h){
        I r=root(pos(fracI(49,80)*(square(a)+square(b)-a*b)));
        best=r.hi();
    }
    if(g.l<=unit&&g.h>=cos_label(4).l){
        I u=I::exact(max(g.l,cos_label(4).l));
        I R=root(dim==9?fracI(1,5):fracI(3,20));
        I r=R*root(pos(square(a)+square(b)-2*u*a*b));
        I t=R*(a+b)*root(pos(1-square(u)));
        best=I::exact(max(best.h,min(r.h,t.h)));
    }
    if(g.h>=unit){
        I u=(I(1)/g.hi()).lo();
        I v=I::exact(max({a.h,b.h,((a+b)/(1+u)).h}));
        I r=v*root(pos(1-square(u)));
        best=I::exact(max(best.h,r.h));
    }
    return I::exact(min(cap.h,best.h?best.h:cap.h));
}
inline void ambient_support(Data& d,int pk,I s,const Vec& v,I z,int qk,I t,const Vec& u,I w,I h){
    if(lift_depth<3||!deleted_rank||(pk==1&&qk==1)||h.h<=0)return;
    I scale=z*w;
    if(scale.l<unit/8192)return;
    struct Case{int i,j;I contact;};
    array<Case,16> list;
    int count=0;bool useful=false;
    EACH(i,pk)EACH(j,qk){
        I delta=h*norm_factor[i][j]-scale*correction[i][j];
        if(!spectrum(delta,scale))continue;
        list[count++]={i,j,delta};
        if(delta.l>(cos_label(3)*scale).h&&delta.l<2*scale.h)useful=true;
    }
    if(!useful)return;
    ++ambient_pair_cells;
    I room=removed_room();
    auto price=[&](int x,int y){
        I top=0,slope=0,high=0;
        for(int k=0;k<count;++k){
            const auto& [r,f,delta]=list[k];
            I a=I(x)/norm_factor[0][r],b=I(y)/norm_factor[0][f];
            I cap=ambient_allowance(a,b,delta,scale,ambient());
            I d2=square(a)*correction[r][r]+2*a*b*correction[r][f]+square(b)*correction[f][f];
            I bound=cap+room*root(pos(d2));
            top=I::exact(max(top.h,bound.h));
            slope=I::exact(max(slope.h,(cap+root(pos(d2+1))).h));
            high=I::exact(max(high.h,(cap+root(pos(d2+4))).h));
        }
        Vec r=(x*w.lo())*v+(y*z.lo())*u;
        I a=x*w.lo()*s+y*z.lo()*t;
        d.add(r,a-scale*top);++ambient_pair_rows;
        EACH(j,attached){
            d.add(r-scale*U[j],a-scale*slope);
            d.add(r-(2*scale)*U[j],a-scale*high);
            ambient_pair_rows+=2;
        }
    };
    price(1,1);
    if(pk!=1)price(1,0);
    if(qk!=1)price(0,1);
}
inline void initial_lifts(Data& d){
    if(!fold)return;
    prepare_deleted();
    cout<<"FACE EXTENSION "<<fold<<" ambient "<<ambient()<<" marked "<<attached<<endl;
    AXIS(i){
        Vec u{};u[i]=-1;
        projected_height(d,bit(paint[i]),0,u,1);
        EACH(j,graph[i]&(bit(i)-1)){
            Vec v{};v[j]=-1;
            colour_ridge(d,0,u,1,0,v,1,-G[i][j]);
        }
        if(!paint[i])EACH(j,graph[i]&(bit(i)-1))if(!paint[j]){
            Vec v{};v[j]=-1;
            projected_pair(d,0,u,1,0,v,1,-G[i][j]);
        }
    }
}
inline I triangle_shadow(I time,int h){
    I q=triangle_s*time;
    I a=root(deleted_entry(0,0))/2;
    if(h)a=a*cos_label(7);
    if(a.l<=0||q.l<=0)return 0;
    I t=1;
    if(q.l<a.h)t=(q.lo()/a.hi()).lo();
    if(a.l<q.h)t=I::exact(min(t.l,(a.lo()/q.hi()).l));
    return t;
}
inline long long triangular_individual=0,triangular_supports=0;
inline I visible_cost(I cap){
    I b=deleted_entry(0,0)/4;
    return pos(triangle_s-root(pos(b*(1-cap)))).lo();
}
// A vertical wall has contact lambda*s/z with the fixed triangular
// wall d. Eliminate that same height F(d), using either a lower bound
// on the visible squared energy or a support in any visible direction.
inline void triangular_prices(Data& d,I s,const Vec& v,I z,I entry,
                              const Vec* support=nullptr,I g2=0){
    if(z.l<=unit/2048)return;
    I g=triangle_s*s;
    if(g.l<=0||g.l>2*z.h)return;
    I outside=visible_cost(entry),b=deleted_entry(0,0)/4;
    I limit=fracI(55,100);
    auto price=[&](I a){
        I total=ambient_allowance(1,a,g,z,9);
        I cost=(total-a*outside).hi();
        if(cost.h<limit.h)limit=cost;
        if(!support||cost.l>unit*7/10)return;
        I l=total-a*triangle_s+a*root(pos(b+g2));
        d.add(v-(a*z)*(*support),s-z*l);++triangular_supports;
    };
    price(1);
    if(g.l<z.h&&g.l>(cos_label(3)*z).h)price(cos_label(4));
    if(g.h>z.l)price((z.lo()/g.hi()).lo());
    if(limit.h<0){d.impossible=true;return;}
    if(limit.h<fracI(55,100).h){
        d.add(v,s-z*limit);++triangular_individual;
    }
}
inline void triangle_cap(Data& d,I s,const Vec& v,I z){
    if(fold!=7||z.l<=unit/2048)return;
    if(vertical>=2)triangular_prices(d,s,v,z,fracI(max(8000,prior),10000));
    I g=triangle_s*s;
    I limit=contact_cap(g,z);
    if(limit.h<fracI(55,100).h){d.add(v,s-z*limit);++lifted_rows;}
}

struct Projection{
    Vec v;          // d' = s p - v; v is in old normal coordinates
    I sigma;        // squared Lorentz norm
};
// Linear support of a disjoint opening, with both feet and the cap
// at the same value of y. Price p0 is the multiplier on the old height.
inline long long foot_prices=0,foot_improved=0;
struct DottedPrice{
    int i;
    const Profile& profile;
    I dx,rho,k,end,height;
    Vec base;
    DottedPrice(const Profile& a,I y,I H):
        i(a.anchor),profile(a),dx(C[i][i]),rho(pos(a.rho)),k(pos(1-a.q)),
        end(y.hi()),height(H),base(C[i]+end*a.residual){}
    // Raise b*c+p*f on a subinterval to an upper bound. The two
    // constraints c+u f<=r and f+u c<=r have nonnegative coefficients.
    I support(I b,I p,I u,I r,I new_cap)const{
        I H=I::exact(min(r.h,new_cap.h));
        I other=I::exact(min(r.h,height.h));
        i64 m=(b*H+p*other).h;
        auto cut=[&](I a,I d){
            I g=a+u*d,h=d+u*a;
            I t=(a+d)*r+H*pos(b-g)+other*pos(p-h);
            m=min(m,t.h);
        };
        cut(b,0);cut(0,p);
        if(u.l>unit/32){
            if((b*u).l>=p.h)cut((p/u).lo(),0);
            if((p*u).l>=b.h)cut(0,(b/u).lo());
        }
        // Multipliers (b-up,p-ub)/(1-u^2) cancel both heights.
        if((b-u*p).l>=0&&(p-u*b).l>=0)
            m=min(m,((b+p)*r/(1+u)).h);
        return I::exact(m);
    }
    void add(Data& d,I y,const Vec& minJ,int strength)const{
        if(y.l<0||y.h>unit+16||dx.h>128*unit)return;
        int limit=strength>=4?5:strength>=3?3:1;
        int steps=1+int((i128(y.h-y.l)*20)/unit);
        if(strength>=4)steps=1+2*steps;
        const I price[]={I(0),fracI(1,2),I(1),fracI(1,4),fracI(3,4)};
        i64 best[5];
        fill(best,best+limit,i64(128*unit));
        auto point=[&](int j){return I::exact(y.l+i64(i128(y.h-y.l)*j/steps));};
        for(int j=0;j<steps;++j){
            I a=point(j),b=point(j+1);
            I w=1-a*rho.lo();
            if(w.h<=0||a.l>w.h)continue;
            I u=a/w.hi();
            if(u.l>unit)continue;
            u=u.lo();
            I r=root(pos(1-square(u))).hi();
            I t=root(pos(dx-k*square(b))).lo(),H=height;
            if(fold==7){
                I Y=I::raw(a.l,b.h),g=triangle_s*root(pos(dx-k*square(Y)));
                if(g.h<(cos_label(3)*Y).l||!spectrum(g,Y))continue;
                H=contact_cap(g,Y);
            }
            for(int l=0;l<limit;++l)
                best[l]=min(best[l],(t-support(b,price[l],u,r,H)).l);
        }
        if(best[0]==128*unit){d.impossible=true;return;}
        for(int l=0;l<limit;++l){
            I h=I::exact(best[l]);
            if(h.l<=0)continue;
            if(!l&&profile.q.zero()){
                I lower=(h/roots[i]).lo();
                if(lower.l<=minJ[i].l)continue;
                ++foot_improved;d.add(base,h);
            }else{
                Vec w=base;w[i]-=price[l];
                d.add(w,h);
            }
            ++foot_prices;
        }
    }
};
// The ambient contact and the contact seen on the face have the
// same reciprocal parameter. Include every label in the final ray.
inline long long ambient_windows=0,ambient_axial=0,ambient_empty=0,ambient_pairs=0;
inline bool lift_window(I& y,int& possible,int old,I rho,I diag,I k,bool triangle){
    ++ambient_windows;
    i64 lo=unit,hi=-1;
    int keep=0;
    EACH(r,possible){
        I factor=triangle?I(1):norm_factor[r][old];
        I correction0=triangle?I(0):correction[r][old];
        for(int m=triangle?3:2;m<=cutoff+1;++m){
            if(marked_fork()&&m<=cutoff&&fork_null(r,old,m))continue;
            I c=cos_label(m),q;
            if(triangle){
                I a=square(triangle_s);
                q=root(pos((a*diag)/(square(c)+a*k)));
            }else{
                I u=c+correction0+factor*rho;
                if(u.h<factor.l){
                    if(m<=cutoff)continue;
                    q=1;
                }else if(u.l<=unit/128)q=I::raw(0,unit);
                else q=factor/u;
            }
            if(m>cutoff)q.l=0;
            i64 l=max(q.l,y.l),h=min(q.h,y.h);
            if(l>h)continue;
            lo=min(lo,l);hi=max(hi,h);keep|=bit(r);
        }
    }
    if(!keep){++ambient_empty;return false;}
    if(lo>y.l||hi<y.h)++ambient_axial;
    y=I::raw(lo,hi);possible=keep;
    return true;
}
inline int lifted_parameter(const Profile& p,I& y){
    int opts=0;
    for(int r=0;r<classes;++r){
        bool ok=true;
        AXIS(j)if(j!=p.anchor&&!may_lift(r,paint[j],p.b[j],1)){ok=false;break;}
        if(ok)opts|=bit(r);
    }
    if(side&&(p.mask&~native))opts&=1;
    int i=p.anchor;
    return opts&&lift_window(y,opts,paint[i],p.rho,C[i][i],pos(1-p.q),fold==7)?opts:0;
}
struct Wall{
    const Profile* p;
    I y,z,s2,s;
    Vec beta{},v{},A{},minJ{};
    int mask,anchor,kinds=1;
    bool possible=true;
    Wall(const Profile& site,I param):p(&site),y(param),mask(site.mask),anchor(site.anchor){
        int i=anchor,scope=-1;
        if(site.dotted&&fold&&(lift_depth>=3||fold==7)){
            scope=lifted_parameter(site,y);
            if(!scope){possible=false;return;}
        }
        if(site.dotted){
            z=y;
            beta=z*site.b;beta[i]=pos(1-z*site.rho);
            v=C[i]+z*site.residual;
            s2=C[i][i]-pos(1-site.q)*square(z);
        }else{
            z=1;beta=site.b;v=matvec(C,beta);
            s2=dotI(v,beta)-1;
        }
        if(s2.h<=0){possible=false;return;}
        s2=pos(s2);
        int scale=1;
        while(s2.h>i128(unit)*scale*scale*4)scale*=2;
        if(scale>1){
            z=z/scale;beta=fracI(1,scale)*beta;v=fracI(1,scale)*v;s2=s2/(scale*scale);
        }
        s=root(s2);
        if(fold){
            kinds=choices(beta,z)&scope;
            if(marked_fork())AXIS(j)if(!site.dotted||j!=i)
                kinds=fork_candidates(kinds,bit(paint[j]),site.b[j]);
            // The pure small partner is the original wall, orthogonal
            // to the complete large block before projection.
            if(side&&(mask&~native))kinds&=1;
            if(!kinds){possible=false;return;}
            if(fold==7){
                I l=triangle_s*s;
                if(l.h<(cos_label(3)*z).l||!spectrum(l,z)){possible=false;return;}
            }
        }
        AXIS(j){
            A[j]=v[j]/roots[j];
            if(mask&bit(j)){
                if(A[j].h<=s.l){possible=false;return;}
                I t=s.lo()/A[j].hi();
                I sigma=project(all^bit(j)).sigma;
                if(A[j].l>0&&square(A[j].lo()).l>sigma.h&&sigma.h>=0){
                    I tight=root(pos(1-sigma.hi()/square(A[j].lo())));
                    if(tight.l>t.l)t=tight;
                }
                minJ[j]=j_lower(t);
                if(unit_cap()){
                    // Norm of the spatial part orthogonal to U_j is the
                    // squared contact cost retained on deleting j.
                    I h=(s-z*fracI(height_per_mille,1000)).lo();
                    if(h.l>0){
                        I cost=pos(square(z)-sigma);
                        I total=s2+square(z);
                        I v=(A[j].lo()*h-root(cost*pos(total-square(h))));
                        if(v.l>0&&total.h>0){
                            v=(v.lo()/total.hi()).lo();
                            if(v.l>minJ[j].l)minJ[j]=v;
                        }
                    }
                }
            }else{
                if(A[j].l>=s.h){possible=false;return;}
                minJ[j]=j_lower(A[j].lo()/s.hi());
            }
        }
        if(side){
            int part=mask&native?native:all^native;
            if((dotI(beta,v,part)-square(z)).h<=0){possible=false;return;}
        }
    }
    string str()const{ostringstream o;o<<p->str();if(p->dotted)o<<"@"<<y;return o.str();}
    Projection project(int S)const{
        Vec u=matvec(res[S].C,beta,p->contact&S);
        return {v-u,square(z)-dotI(u,beta,p->contact&S)};
    }
    void clearance(Data& rows,int S)const{
        auto [w,t]=project(S);
        if(t.h<0){
            rows.add(w,s-root(-t));
            if(z.l>0){
                I f=square(z)/(square(z)-t);
                rows.add(v-f*(v-w),s-z*root(pos(1-f)));
            }
        }else if(t.l>0){
            rows.add(w,s.lo()/(1+root(t.hi()/(s2.lo()+t.hi()))));
            if(energy_limit<10000)rows.add(w,s-root(t*fracI(energy_limit,10000)));
            if(unit_simple()&&countbits(S)==1&&p->m[first(S)]==3){
                rows.add(w,s-root(t*fracI(49,80)));
                Vec e{};e[first(S)]=1;
                for(I k:{fracI(1,2),fracI(3,4),I(1),fracI(4,3),I(2)}) {
                    rows.add(v-(z*k)*e,s-z*root(fracI(49,80)*(1+square(k)-k)));
                }
            }
            if((use_face||(vertical&&countbits(S)==1))&&n-countbits(S)-1>=5&&((p->multiple&S)||res[S].heavy)){
                // Called only with every old component meeting this wall.
                rows.add(w,s-root(t*projected_cost(n-countbits(S)-1)));
            }
        }
    }
    void edge_pair(Data& rows,int i,int j)const{
        I K=U[i][j]/roots[j],d=pos(s2-square(A[j])),w=pos(A[i]-K*A[j]);
        I r=pos(square(w)-d*pos(1-square(K)));
        rows.add(d*U[i]+(A[i]*A[j]-K*s2)*U[j],s*w-root(d*r));
    }
    void add(Data& rows,int depth=-1)const{
        CostMeter clocked(CostMeter::wall);
        if(!possible){rows.impossible=true;return;}
        if(depth<0)depth=single_depth;
        AXIS(j)rows.add(U[j],minJ[j]);
        rows.add(-v,-s);
        if(fold){
            projected_height(rows,kinds,s,v,z);
            if(deleted_rank)deleted_rows(rows,kinds,s,v,z,mask);
            if(lift_depth>=3)EACH(j,p->contact){
                Vec a{};a[j]=-1;
                ambient_support(rows,kinds,s,v,z,bit(paint[j]),0,a,1,beta[j]);
            }
            if(small_faces||fold==2)EACH(j,p->contact){
                Vec a{};a[j]=-1;
                colour_ridge(rows,s,v,z,0,a,1,beta[j]);
            }
            if(kinds!=1)AXIS(j)if(!paint[j]&&beta[j].h>z.l){
                Vec a{};a[j]=-1;
                lifted_white(rows,0,a,1,kinds,beta[j],z);
            }
            if(kinds==1){
                EACH(j,p->contact&~attached){
                    Vec a{};a[j]=-1;
                    projected_pair(rows,s,v,z,0,a,1,beta[j]);
                }
                triangle_cap(rows,s,v,z);
                EACH(j,attached)lifted_white(rows,s,v,z,bit(paint[j]),beta[j],z);
            }
        }
        if(edge_exchange>=2&&p->dotted){
            I cap=unit_cap()?fracI(height_per_mille,1000):root(fracI(energy_limit,10000));
            if(fold&&kinds==1&&!paint[anchor])cap=original_height();
            if(small_faces)cap=I::exact(min(cap.h,max(fibre_height(kinds).h,
                                                    fibre_height(bit(paint[anchor])).h)));
            DottedPrice(*p,y,cap).add(rows,y,minJ,edge_exchange);
        }
        if(edge_exchange&&p->dotted&&(p->contact&~bit(anchor))){
            // On traversing this edge the new backward height cannot
            // exceed the old one. The new wall has positive height.
            I k=root(pos(1-p->q));
            rows.add(k*U[anchor]-p->residual,0);++exchange_rows;
        }
        if(unit_cap())rows.add(v,s-z*fracI(height_per_mille,1000));
        if(energy_limit<10000)rows.add(v,s-z*root(fracI(energy_limit,10000)));
        if(angular&&unit_pair()){
            EACH(j,p->multiple)if(p->m[j]>=4){
                Vec normal{};normal[j]=-1;
                two_heights(rows,s,v,z,0,normal,1,p->b[j]);
            }
        }
        if(side){
            int part=mask&native?native:all^native;
            Vec main=v;EACH(j,all^part)main[j]=0;
            I b=dotI(beta,main);
            rows.add(-main,-root(pos(b-square(z))));
        }
        if(depth==0)return;
        split_rows(rows,mask);
        EACH(i,mask)EACH(j,all^mask)edge_pair(rows,i,j);
        if(depth>=2){
            for(int S=0;S<all;++S){
                if(S&&!(S&p->contact))continue;
                bool use=true;
                for(int a:res[S].parts)if(!(a&p->contact)){use=false;break;}
                if(use)clearance(rows,S);
            }
        }
    }
};
// A pair of distinct scaled walls has product -delta. Retain all finite
// labels above cutoff and all dotted products, including their limit.
inline I cosines[256];
inline void init_cosines(){for(int m=2;m<=cutoff+1;++m)cosines[m]=cos_label(m);}
inline bool spectrum(I delta,I product){
    if(delta.h<0)return false;
    if(delta.l<=0)return true;
    if(flag_tail){
        I simple=cosines[3]*product;
        return (delta.l<=simple.h&&delta.h>=simple.l)||delta.h>=product.l;
    }
    if(delta.h>=(cosines[cutoff+1]*product).l)return true;
    for(int m=3;m<=cutoff;++m){
        I a=cosines[m]*product;
        if(delta.h<a.l)return false;
        if(delta.l<=a.h)return true;
    }
    return false;
}
#include "links.hpp"
inline I contact(const Wall& a,const Wall& b){
    // Bilinearity on the unscaled dotted variables avoids dependency loss
    // between the axial weight and retained contacts.
    auto product=[](const Wall& x,const Wall& y){
        if(!x.p->dotted)return dotI(x.beta,y.v,x.p->contact);
        I f=x.v[x.anchor]/C[x.anchor][x.anchor];
        return f*y.v[x.anchor]+x.z*dotI(x.p->residual,y.beta,y.p->contact);
    };
    I q=both(product(a,b),product(b,a));
    I d=a.s*b.s-q;
    // Use the monotonicity at a finite opening label. Holding all other
    // contacts fixed, derivative is b.s * (v_i/s) - b.v_i > 0 since a
    // closes i and b does not. The signs persist on the high-label band.
    auto sharpen=[](const Wall& x,const Wall& y,I d){
        if(x.p->dotted)return d;
        int i=-1;
        EACH(j,x.mask)if(x.p->m[j]>cutoff)i=j;
        if(i<0)return d;
        if(x.s2.l<=0||y.A[i].h>y.s.l)return d;
        auto val=[&](I u){
            Vec beta=x.beta;beta[i]=u;
            Vec v=matvec(C,beta,x.p->contact);
            I h=root(pos(dotI(beta,v,x.p->contact)-square(x.z)));
            return h*y.s-dotI(beta,y.v,x.p->contact);
        };
        return both(d,I::raw(val(x.beta[i].lo()).l,val(x.beta[i].hi()).h));
    };
    if(d.h>=0&&d.l<(a.z*b.z).h){
        d=sharpen(a,b,d);
        d=sharpen(b,a,d);
    }
    return supported_interval(with_label(d,a.z*b.z,a.anchor,b.anchor),a,b);
}
inline bool separate_support(const Wall& a,const Wall& b){
    // A and B are supported on orthogonal old components. Their time
    // coordinates are strictly positive, even if the interval includes zero.
    for(int group:res[all].parts)
        if((a.p->contact&group)&&(b.p->contact&group))return false;
    return true;
}
inline bool pair_allowed(const Wall& a,const Wall& b){
    if(!a.possible||!b.possible||(a.mask&b.mask))return false;
    I g=contact(a,b),z=a.z*b.z;
    if(g.h<(cosines[3]*z).l&&separate_support(a,b))return false;
    return spectrum(g,z)&&(!fold||compatible_lifts(a.kinds,b.kinds,pos(g),z));
}

// In the lift mode retain one attachment for a closing wall in all
// pair tests. A bounded traversal which reaches its limit is inconclusive.
inline long long lift_sets=0,lift_rejected=0;
inline bool lifted_assignment(const vector<Wall>& ws){
    if(!fold||fold==7||ws.size()<3)return true;
    ++lift_sets;
    int n=int(ws.size()),work=256;
    Marks domain{};
    for(int i=0;i<n;++i){
        if(!ws[i].possible)return false;
        domain[i]=ws[i].kinds;
        if(!domain[i])return false;
    }
    auto fill=[&](auto&& self,int unassigned,Marks remaining)->bool{
        if(!unassigned||--work<0)return true;
        int i=first(unassigned);
        EACH(k,unassigned)if(countbits(remaining[k])<countbits(remaining[i]))i=k;
        int later=unassigned^bit(i);
        EACH(a,remaining[i]){
            Marks next=remaining;
            bool ok=true;
            EACH(j,later){
                I delta=pos(contact(ws[i],ws[j])),scale=ws[i].z*ws[j].z;
                EACH(b,next[j])if(!may_lift(a,b,delta,scale))next[j]^=bit(b);
                if(!next[j]){ok=false;break;}
            }
            if(ok&&self(self,later,next))return true;
        }
        return false;
    };
    bool ok=fill(fill,bit(n)-1,domain);
    if(!ok)++lift_rejected;
    return ok;
}

#include "joint.hpp"
#include "rotation.hpp"
#include "angles.hpp"
#include "visible.hpp"
#include "axial.hpp"
#include "sector.hpp"
#include "complement.hpp"
#include "strip_price.hpp"
inline void double_clearance(Data& rows,const Wall& a,const Wall& b,I delta,int S){
    auto [u,t]=a.project(S);
    auto [v,r]=b.project(S);
    I h=pos(delta+dotI(a.beta,b.v-v,a.p->contact&S));
    I D=t*r-square(h);
    if(corners>=3&&countbits(S)==n-2&&(a.mask&(all^S))&&(b.mask&(all^S))){
        int i=first(a.mask&(all^S)),j=first(b.mask&(all^S));
        corner_pair(rows,a,b,i,j,S,t,r,h,D);
        if(radial)radial_pair(rows,a,b,i,j,u,v,t,r,h,D);
    }
    if(strip_price&&D.h<0&&t.l>0&&r.l>0&&countbits(S)==n-2&&
       (a.mask&(all^S))&&(b.mask&(all^S))){
        int i=first(a.mask&(all^S)),j=first(b.mask&(all^S));
        strip_pair(rows,a,b,i,j,t,r,false);
    }
    if(force_pair&&D.h<0&&t.l>0&&r.l>0&&countbits(S)==n-2&&(a.mask&(all^S))&&(b.mask&(all^S))){
        int rem=all^S,i=first(rem),j=first(rem^bit(i));
        rows.add(U[i]+U[j],disjoint_price[i][j]);
        if(corners){
            auto bounds=[&](int k){
                const Wall& w=(a.mask&bit(k))?a:b;
                i64 top=w.A[k].l>w.s.h?(w.s.hi()/w.A[k].lo()).h:unit;
                return I::raw(w.minJ[k].l,max(top,w.minJ[k].l));
            };
            I lower=at_five[i][j];
            if(visible){
                int x=first(a.mask&rem),y=first(b.mask&rem);
                I h=visible_price(a,b,x,y,t,r,bounds(x),bounds(y),5);
                if(h.l>lower.l){lower=h;++visible_cuts;}
            }
            angle_rows(rows,i,j,lower,bounds(i),bounds(j));
        }
    }
    if(t.l>=0&&r.l>=0){
        I l=r*a.s+h*b.s,m=t*b.s+h*a.s;
        I B=l*a.s+m*b.s;
        I rhs=root(pos(absI(D)*B));
        if(D.l>0)rhs=root(pos(D.hi()*(D.hi()+B.hi())))-D.hi();
        rows.add(l.lo()*u+m.lo()*v,l.lo()*a.s+m.lo()*b.s-rhs);
    }
    auto price=[&](const Vec& U,const Vec& V,I s,I p,I b,I c){
        if(c.l<=0)return;
        I l=c.lo(),m=h.lo();
        rows.add(l*U+m*V,l*s+m*p-root(absI(D)*c));
        if(D.h<0&&h.l>0&&b.l>=0&&i128(c.l)<i128(5000)*h.h){
            // Divide before rounding. The two cleared heights are positive.
            I w=(c.lo()/h.hi()).lo();
            I right=root(pos(c.hi()*(1-b.lo()*c.lo()/square(h.hi()).hi())));
            rows.add(w*U+V,w*s+p-right);
        }
    };
    price(u,v,a.s,b.s,t,r);price(v,u,b.s,a.s,r,t);
}
#include "adjacent.hpp"
inline void pair_rows(Data& rows,const Wall& a,const Wall& b,int depth=-1){
    CostMeter clocked(CostMeter::pair);
    bool full=depth<0;
    if(depth<0)depth=pair_depth;
    I delta=contact(a,b);
    if(!spectrum(delta,a.z*b.z)){rows.impossible=true;return;}
    delta=pos(delta);
    if(depth==0)return;
    if(fold){
        if(!compatible_lifts(a.kinds,b.kinds,delta,a.z*b.z)){rows.impossible=true;return;}
        colour_ridge(rows,a.s,a.v,a.z,b.s,b.v,b.z,delta);
        if(lift_depth>=3)ambient_support(rows,a.kinds,a.s,a.v,a.z,b.kinds,b.s,b.v,b.z,delta);
        if(a.kinds==1&&b.kinds==1)
            projected_pair(rows,a.s,a.v,a.z,b.s,b.v,b.z,delta);
        else if(a.kinds==1)lifted_white(rows,a.s,a.v,a.z,b.kinds,delta,a.z*b.z);
        else if(b.kinds==1)lifted_white(rows,b.s,b.v,b.z,a.kinds,delta,a.z*b.z);
    }
    if(joint&&(full||joint>=2))joint_rows(rows,a,b,delta);
    if(rotation&&unit_cap()&&(rotation>=3||full))
        sine_rows(rows,a,b,delta,fracI(height_per_mille,1000));
    if(rotation>=4)edge_sum(rows,a,b,delta,fracI(height_per_mille,1000));
    axial_pair(rows,a,b,delta);
    adjacent_rows(rows,a,b,depth);adjacent_rows(rows,b,a,depth);
    double_clearance(rows,a,b,delta,0);
    if(unit_simple()&&delta.l>0&&delta.h<(cosines[4]*a.z*b.z).l){
        // Here the two unscaled unit normals have product exactly -1/2.
        for(I k:{fracI(1,2),fracI(3,4),I(1),fracI(4,3),I(2)}) {
            I u=b.z.lo(),v=k*a.z.lo();
            rows.add(u*a.v+v*b.v,u*a.s+v*b.s-a.z*b.z*root(fracI(49,80)*(1+square(k)-k)));
        }
    }
    if(unit_pair()&&delta.l>(fracI(1,2)*a.z*b.z).h&&delta.h<(a.z*b.z).l){
        two_heights(rows,a.s,a.v,a.z,b.s,b.v,b.z,delta/(a.z*b.z));
        I k=projected_cost(n-2);
        rows.add(a.v+b.v,a.s+b.s-root(pos(k*(square(a.z)+square(b.z)-2*delta))));
        I t=square(a.z),r=square(b.z),D=pos(t*r-square(delta));
        rows.add(r.lo()*a.v+delta.lo()*b.v,r.lo()*a.s+delta.lo()*b.s-root(k*D*r));
        rows.add(t.lo()*b.v+delta.lo()*a.v,t.lo()*b.s+delta.lo()*a.s-root(k*D*t));
    }
    EACH(i,a.mask)EACH(j,b.mask)double_clearance(rows,a,b,delta,all^bit(i)^bit(j));
    if(depth>=2){
        int contacts=a.p->contact|b.p->contact;
        for(int S=1;S<all;++S){
            if(!(S&contacts))continue;
            if(depth==2&&countbits(S)>3)continue;
            bool use=true;
            for(int part:res[S].parts)if(!(part&contacts)){use=false;break;}
            if(use)double_clearance(rows,a,b,delta,S);
        }
    }
}
