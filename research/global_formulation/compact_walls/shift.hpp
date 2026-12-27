#pragma once
// The same F on every corner supported by the original walls. No assumption
// that a different vertex is farthest. Each comparison remains in xi.
#include <optional>
#include "chord.hpp"
#include "forms.hpp"
#include "secants.hpp"
#include "diameter_walls.hpp"
#include "end_program.hpp"
#include "jump.hpp"
#include "projection_gap.hpp"
#include "opposite_side.hpp"
#include "ray_price.hpp"
// The scale of an actual wall is positive and the height of the
// scaled normal is nonnegative. Apply these signs before expanding
// either term of the affine height.
inline int scale_rows=0;
inline long long sr_limited=0,sr_cached=0,sr_exact=0,sr_joined=0;
inline I priced_scale(I c,I z){
    I w=c.lo()/z;
    if(!scale_rows)return w;
    if(w.h>w.l+1)++sr_limited;
    return w.lo();
}
#include "fibre.hpp"
#include "vertex_ratios.hpp"
#include "vertex_energy.hpp"
using Index=array<int,N>;
inline int sparse_shift=0;
inline long long shifted_full_shadows=0;
inline long long skip_groups=0,known_groups=0,cap_groups=0,early_groups=0,pivots_seen=0;
inline int moved_parts=0,motion=0,show_motion=0,move_level=1;
inline int trees=0, boost=0, angle_steps=0,relaxed_shift=0;
inline long long skipped_thresholds=0;
inline long long shifted_contacts=0;
inline long long boosted=0;
inline long long tree_rows=0;
inline long long moved_tests=0, shifted_vertices=0;
constexpr int XN=2*N+2;
// A normal direction in the removed span. Inverse positivity gives
// nonnegative coefficients in the basis of surviving duals.
inline long long restored_frames=0,restored_rows=0,restored_edges=0;
struct Returned{
    int h;
    Vec shift{},part{};
    I length;
    static I entry(int h,int t){
        if(!t)return 0;
        return deleted_entry(h,deleted_node(t))/(2*norm_factor[0][t]);
    }
    static I range(int h,int set){
        i64 lo=10*unit,hi=0;
        EACH(t,set){
            I a=entry(h,t);
            lo=min(lo,a.l);hi=max(hi,a.h);
        }
        if(lo>hi)throw domain_error("empty hidden direction");
        return I::raw(lo,hi);
    }
    void calculate(int k,const Mat& inverse,const Index& kinds,int active){
        h=k;
        EACH(i,active)shift[i]=range(h,kinds[i]);
        part=matvec(inverse,shift,active);
        EACH(i,active)part[i]=pos(part[i]);
        length=root(deleted_entry(h,h)+dotI(part,shift,active));
    }
    I correlation(const Returned& b,int active)const{
        return pos((deleted_entry(h,b.h)+dotI(part,b.shift,active))/(length*b.length));
    }
    I displacement(const Vec& v,I z,int kinds,int active)const{
        return pos((dotI(shift,v,active)+z*range(h,kinds))/length);
    }
};
// On a set J of old edges, group directions by common closing wall.
// If every simultaneous substitution of one direction per chosen
// group has positive pivots, the known vertices exhaust the face J.
inline int cell_dimension=0;
inline long long cell_proved=0,cell_cut=0,cell_price=0,cell_known=0;
struct ClosedCells{
    array<const Wall*,N> exit{};
    int assigned=0;
    mutable vector<signed char> checked;
    ClosedCells()=default;
    explicit ClosedCells(const vector<Wall>& ws){
        if(!cell_dimension)return;
        for(auto& w:ws){
            if(assigned&w.mask){assigned=0;return;}
            assigned|=w.mask;
            EACH(i,w.mask)exit[i]=&w;
        }
    }
    bool last_corner(int J)const{
        // Coincident choices never need two copies of a normal.
        // All proper simultaneous substitutions have been checked.
        EACH(i,J)if(countbits(exit[i]->mask&J)>1)return true;
        const int S=all^J;
        Mat M{};
        Vec sol[N]{};
        EACH(i,J){
            const Wall& a=*exit[i];
            if(a.z.l<unit/1024)return false;
            int supp=S&a.p->contact;
            EACH(j,S)sol[i][j]=dotI(res[S].C[j],a.beta,supp);
            M[i][i]=square(a.z)-dotI(sol[i],a.beta,supp);
            if(M[i][i].l<=unit/262144)return false;
            EACH(j,J&(bit(i)-1)){
                const Wall& b=*exit[j];
                M[i][j]=M[j][i]=-pos(contact(a,b))-pos(dotI(sol[j],a.beta,supp));
                if(M[i][j].l < -4*unit)return false;
            }
        }
        EACH(i,J){
            if(M[i][i].l<=unit/262144)return false;
            int rest=J&~(bit(i+1)-1);
            EACH(j,rest)EACH(k,rest){
                M[j][k]-=M[j][i]*M[i][k]/M[i][i];
                if(M[j][k].l < -4*unit)return false;
            }
        }
        return true;
    }
    bool closed(int J)const{
        if(!J||(J&~assigned))return false;
        if(countbits(J)==1)return true;
        if(checked.empty())checked.resize(bit(n));
        auto& mark=checked[J];
        if(mark)return mark>0;
        mark=-1;
        EACH(i,J)if(!closed(J^bit(i)))return false;
        if(!last_corner(J))return false;
        mark=1;++cell_proved;
        return true;
    }
    template<class Meeting> bool excludes(int available,int required,Meeting meet)const{
        available&=assigned;
        if(cell_dimension<2||(required&~available)||countbits(required)>cell_dimension)return false;
        // Test the small faces recursively. Optional restrictions on
        // the set of available directions merely skip comparisons.
        auto visit=[&](auto& next,int J,int more)->bool{
            int size=countbits(J);
            if(size>=2&&closed(J)&&meet(all^J)){
                ++cell_cut;return true;
            }
            if(size>=cell_dimension)return false;
            while(more){
                int i=first(more);more^=bit(i);
                if(next(next,J|bit(i),more))return true;
            }
            return false;
        };
        return visit(visit,required,available&~required);
    }
};
inline bool cell_obstruction(const vector<Wall>& ws){
    if(cell_dimension<2||ws.size()<2)return false;
    ClosedCells cells(ws);
    for(const Wall& w:ws)if(!w.p->dotted){
        if(cells.excludes(all^w.mask,0,[&](int S){
            ++cell_known;
            int touched=S&w.p->contact;
            return dotI(w.beta,matvec(res[S].C,w.beta,touched),touched).h<square(w.z).l;
        }))return true;
    }
    return false;
}
struct Star{
    ClosedCells cells;
    int total;
    array<bool,XN> omit{};
    // These references are used only during the evaluation of a star.
    array<const Wall*,XN> source{};
    array<I,XN> z{},s{};
    array<Vec,XN> v{};
    array<array<I,XN>,XN> angles{};
    // The local coordinates may change, but each known normal has a
    // single height. Store one enclosure per wall in the original star.
    array<I,XN> band{};
    Vec axial_band{};
    bool ranged=false;
    void ranges(const Vec& f,const Vec& X,const Plane& plane){
        ranged=true;axial_band=X;
        AXIS(i)band[i]=f[i];
        for(int j=n;j<total;++j){
            band[j]=I::raw(0,unit);
            if(z[j].l<unit/2048||s[j].h>1024*unit)continue;
            I d=dotI(v[j],f);
            I a=0;
            if(source[j]){
                AXIS(i)a+=source[j]->beta[i]*roots[i]*X[i];
                if(a.h>=d.l&&a.l<=d.h)d=both(d,a);
            }
            if(plane.set()){
                I w=dotI(v[j],plane.image);
                I cost=pos(square(s[j])+square(z[j])-square(w));
                I slack=root(cost)*plane.gap;
                I center=w*I::raw(plane.h.l,unit);
                I t=I::raw((center-slack).l,(center+slack).h);
                if(t.h>=d.l&&t.l<=d.h)d=both(d,t);
            }
            I value=(s[j]-d)/z[j];
            if(value.h>=0&&value.l<=unit)band[j]=both(band[j],value);
        }
    }
    explicit Star(const vector<Wall>& list):cells(list),total(n+int(list.size())){
        AXIS(i){
            z[i]=1;v[i][i]=-1;
            AXIS(j)if(i!=j)angles[i][j]=-G[i][j];
        }
        for(int j=n;j<total;++j){
            const Wall& w=list[j-n];
            source[j]=&w;
            z[j]=w.z;s[j]=w.s;v[j]=w.v;
            AXIS(i)angles[i][j]=angles[j][i]=w.beta[i];
            for(int k=n;k<j;++k)angles[k][j]=angles[j][k]=pos(contact(w,list[k-n]));
        }
    }
};
inline I fixed_angle(const Star& r,int i,int j,I approx){
    if(!scale_rows||i==j||(i<n)==(j<n))return approx;
    if(i<n)swap(i,j);
    auto* w=r.source[i];
    if(!w||!w->p)return approx;
    I b=w->p->b[j];
    if(w->p->dotted&&w->anchor==j){
        if(w->y.l<=unit/1024)return approx;
        b=pos(I(1)/w->y-w->p->rho);
    }
    if(b.h<approx.l||b.l>approx.h)return approx;
    if(b.h<approx.h||b.l>approx.l)++sr_exact;
    return both(approx,b);
}
inline I snap(I w){
    if(w.l>unit||w.h<0)return w;
    for(int m=2;m<=cutoff;++m){
        I p=cosines[m];
        if(p.l>w.h)break;
        if(p.h>=w.l){
            if(cosines[m+1].l>w.h)return both(p,w);
            return w;
        }
    }
    return w;
}
#include "vertex_steps.hpp"
struct External{
    ProjectionSteps projected;
    int id;
    Vec b{},v{};
    I s,z;
};
inline int tubes=0;
inline int step_limit=0,step_rounds=2,step_margin=15,step_width=0;
// Common exits of an incident I2(7). A longer hidden motion gives
// a height price without introducing hidden direction variables.
inline int arm_prices=0;
inline long long arm_trials=0,arm_used=0,arm_hits=0,arm_caps=0,arm_rejected=0;
inline I reverse_cap(I,I);
inline long long arm_returns=0,arm_diffs=0,arm_extra=0;
struct HiddenArm{
    I a,b,c,B,A2,limit;
    // a >= b are contact magnitudes. A2 is the smaller squared
    // coefficient against a unit dual of the two hidden axes.
    HiddenArm(I a,I b,I c,I t):a(a),b(b),c(c){
        A2=square(b+c*a)/(1-square(c));
        B=A2+square(a);
        limit=1-square(a)-pos(1-square(t))*A2;
    }
    I difference(I t,I cost)const{
        if(t.l<unit/8||t.l>=unit)return t.lo();
        ++arm_returns;
        // The longer step retains the larger contact a. In its
        // ambient two-wall span the reverse tangent has the
        // indicated projection, even in the presence of cost.
        I m=pos(1-square(a)),k=pos(m-cost);
        I cap=reverse_cap(k,fracI(11,20));
        if(m.l>unit/4096&&a.l>=unit/2){
            I radius=root(a.l>unit/2?fracI(1,5):fracI(49,80));
            cap=I::exact(min(cap.h,reverse_cap(k/m,radius).h));
        }
        I r=root(pos(1-square(t.lo()))),s=1-t.lo();
        I y=root(pos(1-fracI(max(8000,prior),10000)));
        I h=cap*r;
        I b=I::exact(min({r.h,(s+h).h,((s*y+h)/t.lo()).h}));
        I price=root(pos(1-square(b))).lo();
        if(price.l>t.l)++arm_diffs;
        return I::exact(max(price.l,t.l));
    }
    I price(I t,I s,bool pure)const{
        if(!pure||a.l<=cosines[3].h||arm_prices<2||!vertical||fold!=7)return t;
        I radius=root(fracI(1,5));
        I height=radius*root(pos(1-square(a)));
        I coeff=root(A2);
        for(int j:{973,965,955,945,935,925,915,905}){
            I v=fracI(j,1000).lo();
            if(v.l<=t.l)break;
            I l=root(pos(1-square(v)));
            if(height.h>(s*l).l)continue;
            if((height+coeff*radius).h>(s*(l+v*radius)).l)continue;
            ++arm_caps;return v;
        }
        return t;
    }
    template<class Point>
    bool admit(const Point& q,int j,I u,int k,I v,I s)const{
        auto product=[&](const Vec& x){
            I ans=0;
            if(j>=0)ans+=u*x[j];
            if(k>=0)ans+=v*x[k];
            return ans;
        };
        I original=s*q.time-product(q.mult);
        if(original.h<=0)return false;
        I gamma=triangle_s*original,l=fracI(1,2)/(1-square(c));
        auto old=[&](I f,I g){
            I delta=gamma-l*(f+c*g);
            if(delta.l<=-unit&&delta.h>=-unit)return true; // old closing wall itself
            if(!spectrum(delta,1))return false;
            // A different wall cannot close either old hidden axis.
            return square(pos(original)).h>= (B-square(b)).l;
        };
        if(!old(a,b)&&!old(b,a))return false;
        for(auto& w:q.ext){
            I cost=product(w.v);
            I h=s*w.s-cost;
            if(cost.zero()&&h.h<(cosines[3]*w.z).l)return false;
            if(!spectrum(h,w.z))return false;
        }
        return true;
    }
};
template<class Point> inline I hidden_price(const Point& q,I* delta=nullptr){
    I c=cosines[7],target=fracI(973,1000).lo();
    I large=cosines[8];
    if((2*c/(1+c)).l<square(target).h||
       HiddenArm(large,0,c,target).limit.h>=0)return 0;
    I best=target,ordinary=target;
    auto attempt=[&](const HiddenArm& x,int i,I u,int j,I v,I cost){
        if(cost.l>=x.limit.h)return;
        ++arm_trials;
        I s=root(pos(x.B-1+cost));
        I t=(s/root(x.A2)).lo();
        if(t.l>=best.l)return;
        if(!x.admit(q,i,u,j,v,s)){++arm_rejected;return;}
        ++arm_hits;
        I priced=x.price(t,s,i<0);
        if(priced.l<ordinary.l)ordinary=priced;
        if(delta)priced=I::exact(max(priced.l,x.difference(t,cost).l));
        if(priced.l<best.l)best=priced;
    };
    for(int a=3;a<=7;++a)for(int b=2;b<=a;++b){
        HiddenArm x(cosines[a],cosines[b],c,best);
        if(x.limit.h<=0)continue;
        attempt(x,-1,0,-1,0,0);
        if(x.limit.h<=unit/4)continue;
        AXIS(i){
            I diag=q.CC[i][i];
            if((diag/4).l>=x.limit.h)continue;
            for(int label=3;label<=5;++label){
                I u=cosines[label];
                attempt(x,i,u,-1,0,diag*square(u));
            }
            if(x.limit.h<=unit/2)continue;
            for(int j=0;j<i;++j){
                I g=(diag+q.CC[j][j]+2*q.CC[i][j])/4;
                attempt(x,i,fracI(1,2),j,fracI(1,2),g);
            }
        }
    }
    if(delta)*delta=best;
    return ordinary;
}
// Inverse correlations on the three central edges of a D4.
// The isolated correlations are 1/sqrt(2) and increase when
// branches are attached. A shared exit has a separate lower bound.
inline int fork_steps=0;
inline long long d4_alone=0,d4_inside=0,d4_whole=0,d4_release=0;
inline I fork_threshold(I correlation,bool extended){
    I isolated=root(fracI(1,2));
    I k=I::exact(max(correlation.l,isolated.l));
    if(k.l>=unit)k=isolated.lo();
    I t=root(2*k/(1+k)).lo();
    if(extended)return t;
    I a=square(cosines[5]);
    I shared=root((2*a-1)/(a/2)).lo();
    return shared.l<t.l?shared:t;
}
struct Shift;
inline int moving_faces=0,mf_period=1;
inline void moving_face_rows(const Shift&,Data&,const Vec&);
inline int tie_level=0,tie_space=1;
inline long long tie_seen=0;
inline void tie_rows(const Shift&,Data&,const Index&,const Vec&,bool=false);
inline int hidden_lengths=0,hidden_limit=220,hidden_period=1,hidden_returns=0;
inline long long hidden_seen=0;
inline void original_steps(const Shift&,const Index&,const array<Returned,4>&,array<I,4>&,
                           array<int,4>&,array<int,4>&,const Vec*,array<I,4>&);
inline void stair_rows(const Shift&,const Index&,Vec&,const Vec&,Data* = nullptr);
inline void tube_rows(const Shift&,Data&,const Vec&,const Vec*);
inline long long other_incompatible=0,seven_kept=0,seven_rejected=0,transverse_moves=0,transverse_caps=0;
// A finite contact table for one entire component at a vertex.
// Keep the input intervals themselves. The hash only chooses a slot.
inline long long common_tables=0,table_reuse=0,table_cuts=0,table_tests=0,table_giveup=0;
struct ClosingEntry{
    Vec beta;
    I time;
    i64 tangent;
    int forced;
};
struct ClosingTable{
    vector<i64> key;
    vector<ClosingEntry> entries;
    bool complete=false;
};
// Recognize a whole simply laced E8 from the incident Gram matrix.
// Uncertain bonds, including uncertain orthogonality, do not qualify.
inline int e8_component(const Mat& gram,const Mat& inverse){
    if(n<8)return 0;
    AXIS(hub){
        // The determinant ratio at the trivalent node of E8 is 60.
        if(inverse[hub][hub].h<60*unit||inverse[hub][hub].l>60*unit)continue;
        int component=0,pending=bit(hub),degree[N]={};
        int neighbours[N]={};
        bool certain=true;
        while(pending&&certain){
            int i=first(pending);
            pending^=bit(i);
            component|=bit(i);
            AXIS(j)if(j!=i&&!gram[i][j].zero()){
                if(gram[i][j].l!=-unit/2||gram[i][j].h!=-unit/2){certain=false;break;}
                neighbours[i]|=bit(j);
                ++degree[i];
            }
            pending|=neighbours[i]&~component;
        }
        if(!certain||countbits(component)!=8||degree[hub]!=3)continue;
        int lengths=0;
        EACH(start,neighbours[hub]){
            int prev=hub,i=start,length=1;
            while(degree[i]==2&&length<8){
                int next=first(neighbours[i]^bit(prev));
                prev=i;i=next;++length;
            }
            if(degree[i]!=1)break;
            lengths|=bit(length);
        }
        if(lengths==(bit(1)|bit(2)|bit(4)))return component;
    }
    return 0;
}
struct Shift{
    const Star& r;
    Index ids;
    Mat B{},K{},CC{},UU{};
    Vec heights{},mult{},length{};
    I time;
    vector<External> ext;
    bool valid=false,has_angle=false;
    int e8_mask=0;
    int released=-1;
    I rho,tangent,rootK,y;
    EndChord edge;
    EndProgram* auxiliary=nullptr;
    FibreSupport* combined=nullptr;
    VertexRatios tighter;
    Vec R{};
    // A dotted replacement has a fixed normalized contact vector on
    // every retained old node, independent of the unknown distance.
    void exact_chart(){
        if(!boost)return;
        int k=-1;
        AXIS(i)if(ids[i]!=i){if(k!=-1)return;k=i;}
        if(k<0)return;
        auto* a=r.source[ids[k]];
        if(!a||!a->p->dotted||a->mask!=bit(k))return;
        I K=1-a->p->q;
        if(K.l<unit/1000||a->y.l<unit/1024)return;
        rootK=root(K);y=a->y;
        rho=y*rootK/roots[k];
        if(rho.l<unit/4000||rho.h>=unit)return;
        tangent=root(pos(1-square(rho)));
        R=a->p->residual;
        released=k;
        if(chord)edge=EndChord(rho,tangent);
    }
    // Require definite positive pivots. If uncertain omit this corner.
    Shift(const Star& data,Index input):r(data),ids(input){
        exact_chart();
        AXIS(i){
            int a=ids[i];
            if(r.z[a].l<unit/1024)return;
            B[i][i]=1;
            heights[i]=r.s[a]/r.z[a];
            for(int j=0;j<i;++j){
                int b=ids[j];
                I w=fixed_angle(r,a,b,snap(r.angles[a][b]/(r.z[a]*r.z[b])));
                if(i==released)w=r.source[a]->p->b[j];
                if(j==released)w=r.source[b]->p->b[i];
                if(w.h>=unit||w.h-w.l>unit/60)return;
                B[j][i]=B[i][j]=-w;
                has_angle|=w.l>=cosines[5].l;
            }
            Vec t=-matvec(CC,B[i],bit(i)-1);
            I p=1+dotI(t,B[i],bit(i)-1);
            if(p.l<unit/500)return;
            t[i]=1;
            I d=I(1)/p;
            for(int j=0;j<=i;++j)for(int k=0;k<=i;++k)
                CC[j][k]+=t[j]*t[k]*d;
        }
        if(tubes)e8_mask=e8_component(B,CC);
        mult=matvec(CC,heights);
        AXIS(i)if(mult[i].h>1500*unit||CC[i][i].h>300*unit)return;
        time=root(1+dotI(mult,heights));
        if(released>=0)time=both(time,I(1)/rho);
        if(time.h>200*unit)return;
        VertexRatios::Grid grid;
        if(normalized_vertex){
            Vec f{};
            if(r.ranged)AXIS(i)f[i]=r.band[ids[i]];
            tighter.init(grid,heights,CC,mult,time,r.ranged?&f:nullptr);
        }
        AXIS(i){
            length[i]=root(CC[i][i]);
            UU[i]=(I(1)/length[i])*CC[i];
        }
        AXIS(i)AXIS(j)K[i][j]=UU[i][j]/length[j];
        for(int j=0;j<r.total;++j){
            if(r.omit[j])continue;
            if(find(ids.begin(),ids.begin()+n,j)!=ids.begin()+n)continue;
            External w;w.id=j;w.z=r.z[j];
            AXIS(i)w.b[i]=r.angles[j][ids[i]]/r.z[ids[i]];
            if(scale_rows&&w.z.l>=unit/1024)AXIS(i){
                int a=ids[i];
                if(a<n)continue;
                I b=w.b[i];
                if(b.h>64*unit)continue;
                I z=fixed_angle(r,a,j,snap(b/w.z));
                if(z.h>64*unit)continue;
                I tight=w.z*z;
                if(tight.h<b.l||tight.l>b.h)continue;
                if(tight.l>b.l||tight.h<b.h)++sr_cached;
                w.b[i]=both(b,tight);
            }
            if(released>=0&&j==released){
                auto* a=r.source[ids[released]];
                w.b[released]=both(w.b[released],I(1)/y-a->p->rho);
            }
            w.v=matvec(CC,w.b);
            w.s=(r.s[j]+dotI(mult,w.b))/time;
            if(tighter.ok)w.s=grid.range(r.s[j],w.b,w.s);
            if(released>=0){
                I slope= j==released ? -I(1)/roots[released] : r.v[j][released]/roots[released];
                I alt=pos((r.s[j]-tangent*slope)/rho);
                if(w.s.l>alt.h||alt.l>w.s.h){
                    // A speculative contact list can already be inconsistent.
                    // Drop the optional corner without excluding the list.
                    return;
                }
                w.s=both(w.s,alt);
            }
            int scale=1;
            while(max(w.s.h,w.z.h)>i128(scale)*unit)scale*=2;
            AXIS(i)while(w.v[i].h>i128(24)*scale*unit||w.b[i].h>i128(2)*scale*unit)scale*=2;
            if(scale>1){
                w.s=w.s/scale;w.z=w.z/scale;
                w.b=fracI(1,scale)*w.b;w.v=fracI(1,scale)*w.v;
            }
            if(projected_steps)w.projected.enclose(CC,length,w,&r,&ids);
            ext.push_back(w);
        }
        valid=true;++shifted_vertices;
    }
    void endpoint_basis(I h,const Vec& u,I r0,const Vec& penalty)const{
        // The height of an incident replacement is its affine form
        // in the reverse coordinate of the *same* original edge.
        if(!auxiliary||!auxiliary->used||paths<8||absI(h).h>64*unit||absI(r0).h>4096*unit)return;
        array<EndProgram::Term,4> terms{};
        int size=0;
        Form rhs{r0-h,penalty};
        AXIS(i){
            I b=(h*mult[i]-u[i]).lo();
            if(absI(b).h>64*unit)return;
            int id=ids[i];
            if(id<n){rhs.v[id]+=b;continue;}
            auto* a=r.source[id];
            if(!a||r.z[id].l<unit/1024)return;
            auto value=auxiliary->height(*a);
            if(absI(value.rest.h).h>8192*unit)return;
            AXIS(j)if(absI(value.rest.v[j]).h>8192*unit)return;
            rhs=rhs-b*value.rest;
            if(value.scale.h>0){
                if(size==4)return;
                terms[size++]={value.j,b*value.scale};
            }
        }
        if(!size)return;
        auxiliary->add(rhs,terms[0],terms[1],terms[2],terms[3]);
        ++ep_recovered;
    }
    // b F(q) - sum U_j F(m_j) <= r0, incident m_j of unit length.
    void add(Data& rows,I b,const Vec& U,I r0,Vec penalty={})const{
        I h=b/time;
        endpoint_basis(h,U,r0,penalty);
        Vec w{};
        bool refined=tighter.ok&&b.l>=0;
        I rhs=(refined?b*tighter.offset:h)-r0;
        AXIS(i){
            int id=ids[i];
            I price=refined?b*tighter.slopes[i]:h*mult[i];
            if(sparse_shift&&id<n){
                w[id]-=(price-U[i]).lo();
            }else{
                I c=priced_scale(price-U[i],r.z[id]);
                rhs+=c*r.s[id];w=w+c*r.v[id];
            }
        }
        rows.add(w-penalty,rhs);
        if(released>=0){
            int i=released;
            Vec u=U;u[i]=0;
            u=u-penalty;
            // rho F(q)=1-t X_i, rho F(a)=rootK(t-X_i)-rho R.xi.
            I v=U[i].hi();
            Vec rest=u-v*R;
            if(chord)edge.add(rows,i,b,v*rootK,r0,rest);
            if(auxiliary)auxiliary->at_edge(i,b,v*rootK,r0,rest);
            rows.add((b*tangent-v*rootK)*::U[i]+rho*rest,
                     b-rho*r0-v*rootK*tangent);
            if(boost>=2){
                // Divide by rho only after taking the common signed
                // coefficient of the nonnegative gap t-X_i.
                I c=(b*tangent/rootK).lo()-v;
                I l=c*roots[i]/(c.l>=0?y.hi():y.lo());
                rows.add(l*::U[i]+rest,b*rho+l*tangent-r0);
            }
            if(boost>=3&&v.l>=0&&b.l>=0&&rho.h<unit-unit/10000){
                I a=I::exact((rho.l+rho.h)/2);
                I r=root(1-square(a));
                I t0=b/r;
                rows.add((t0-v*rootK)*::U[i]+rho*(rest-(t0*a)*::U[i]),
                         b-v*rootK/r+rho*(v*rootK*a/r-r0));
            }
            if(boost>=4){
                // Y=(t-X)/rho satisfies R.xi/rootK <= Y <= X,
                // H=rho+tY. H^2-Y^2 = 1-X^2.
                auto bound=[&](I c){
                    c=c.lo();
                    return c.l>=0?(c/rootK)*R:c*::U[i];
                };
                I c=b*tangent-v*rootK;
                rows.add(rest-bound(c),b*rho-r0);
                if(b.l>0){
                    I l=j_lower(tangent.lo()).lo(),h=tangent.hi();
                    I r=root(pos(1-square(l))),r2=root(pos(1-square(h)));
                    // Chord under sqrt(1-X^2) between l and h.
                    if((r+r2).l>unit/5000&&l.l<h.l){
                        I slope=(l+h)/(r+r2);
                        I u=I::exact(clamp((v*rootK/b).l,i64(0),unit));
                        I f=b*root(pos(1-square(u)));
                        rows.add(rest+(f*slope)*::U[i]-bound(b*u-v*rootK),
                                 f*(r2+h*slope)-r0);
                    }
                }
            }
            ++boosted;
        }
    }
    void axis(Data& d,int i,I t)const{
        I s=t.lo();
        if(s.l>0&&s.h<=unit)add(d,1,s*UU[i],root(pos(1-square(s))));
    }
    void distinct(Data& d,int i,int j)const{
        I k=K[i][j].lo();
        if(k.l<=0||k.l>=unit)return;
        I t=root(2*k/(1+k)).lo();
        add(d,1,released_slope(k,t)*(UU[i]+UU[j]),root(pos(1-square(t))));
    }
    void report(Vec xi)const{
        Vec f{};
        AXIS(i){
            int a=ids[i];
            f[i]=(r.s[a]-dotI(r.v[a],xi))/r.z[a];
        }
        cout<<" complete Q";
        AXIS(i)if(ids[i]!=i)cout<<" "<<i+1<<"<-"<<ids[i]+1;
        cout<<" C="<<time<<" H="<<(1+dotI(mult,f))/time<<" F="<<f
            <<" Y="<<matvec(UU,f)<<endl;
    }
    // A shadow at q supplies a lower edge length even when the shadowing
    // wall has no vertex adjacent to q. A strict cut fixes the opposite.
    // Project the shadow on a missed axis onto the wall closing
    // another one. Midpoints only decide which extra rows to try.
    void project_shadow(Data& d,const Vec* proposed)const{
        if(!boost||ext.empty())return;
        double h=1,y[N]{};
        if(proposed){
            double x[N]{};
            AXIS(i){
                int a=ids[i];
                double t=r.s[a].mid();
                AXIS(j)t-=r.v[a][j].mid()*(*proposed)[j].mid();
                x[i]=t/r.z[a].mid();
                h+=mult[i].mid()*x[i];
            }
            h/=time.mid();
            AXIS(i)AXIS(j)y[i]+=UU[i][j].mid()*x[j];
        }
        for(auto& w:ext){
            if(w.s.l<=0||w.s.h>2*unit)continue;
            Vec x{};int hit=0,miss=0;
            AXIS(i){
                x[i]=pos(w.v[i]/length[i]);
                if(x[i].l>w.s.h)hit|=bit(i);
                if(x[i].h<w.s.l)miss|=bit(i);
            }
            EACH(i,hit)EACH(j,miss){
                if(x[i].h>8*unit||x[j].h<=0)continue;
                I c=pos(K[i][j]);
                if(c.h>=unit)continue;
                if(proposed){
                    double a=x[i].mid(),b=x[j].mid(),t=w.s.mid(),k=c.mid();
                    double D=t*t-b*b,W=a-k*b,L=a*b-k*t*t;
                    double T=sqrt(max(0.,D*(W*W-D*(1-k*k))));
                    if(t*W*(h+.002)<y[i]*D+y[j]*L+T)continue;
                }
                I D=pos(square(w.s)-square(x[j])),W=pos(x[i]-c*x[j]);
                I L=pos(x[i]*x[j]-c*square(w.s)),B=w.s*W;
                if(B.l<unit/32768)continue;
                I t=root(pos(D*pos(square(W)-D*pos(1-square(c)))));
                I u=D/B,v=L/B;
                if(u.h>2*unit||v.h>2*unit||t.h>=B.l)continue;
                add(d,1,u*UU[i]+v*UU[j],t/B);
                ++shifted_full_shadows;
            }
        }
    }
    void shadow(Data& d,Index& fixed,Vec& lower,const Vec* proposed=nullptr)const{
        CostMeter watch(CostMeter::shadow);
        if(proposed||family=='X')project_shadow(d,proposed);
        fixed.fill(-1);
        if(flag_tail){
            AXIS(i){
                if(CC[i][i].l>unit)lower[i]=root(pos(1-I(1)/CC[i][i].lo())).lo();
                for(int j=0;j<i;++j)if(K[i][j].l>0)distinct(d,i,j);
            }
        }
        for(auto& w:ext){
            AXIS(i){
                I a=w.v[i]/length[i];
                if(a.l>w.s.h)fixed[i]=w.id;
                if(w.projected.valid&bit(i)){
                    const auto& ps=w.projected;
                    if(ps.step[i].l>lower[i].l){lower[i]=ps.step[i].lo();++ps_lower;}
                    if(projected_steps>=2&&a.l>0&&ps.pivot[i].l>0&&fixed[i]!=w.id){
                        fixed[i]=w.id;++ps_fixed;
                    }
                }
                if(schur_gaps>=2&&a.h>0&&w.z.l>0){
                    ++discrete_tests;
                    I delta=square(w.s)-square(a),size=square(w.z);
                    bool meet=delta.h<(size/64).l,miss=delta.l>-(size/256).l;
                    if(meet&&(fixed[i]!=w.id||miss)&&separated_band(i,w.b,w.z,B)){
                        if(miss||(fixed[i]>=0&&fixed[i]!=w.id)){
                            ++discrete_fail;d.impossible=true;return;
                        }
                        ++discrete_force;fixed[i]=w.id;
                    }
                }
                if(w.s.h<=0||a.h<=0)continue;
                I t=1;
                if(w.s.l<a.h)t=(w.s.lo()/a.hi()).lo();
                if(a.l<w.s.h)t=I::exact(min(t.l,(a.lo()/w.s.hi()).l));
                if(t.l>lower[i].l)lower[i]=t.lo();
            }
        }
        if(opposite_side)AXIS(j)if(fixed[j]<0){
            SideGap gap(*this,j);
            lower[j]=gap.improve(lower[j]);
        }
        if(jump_steps)AXIS(i)if(fixed[i]<0){
            for(int pass=0;pass<jump_steps;++pass){
                i64 old=lower[i].l;
                for(auto& w:ext)
                    lower[i]=length_jump(lower[i],i,CC,length[i],w.v,w.s,w.z);
                if(old==lower[i].l)break;
            }
        }
        if(step_limit&&proposed&&!d.impossible)stair_rows(*this,fixed,lower,*proposed,&d);
        if(tubes&&(has_angle||e8_mask))tube_rows(*this,d,lower,proposed);
        AXIS(i){
            axis(d,i,lower[i]);
            if(flag_tail||fixed[i]<0)continue;
            AXIS(j)if(i!=j&&K[i][j].l>0){
                bool diff=fixed[j]!=-1&&fixed[j]!=fixed[i];
                for(auto& w:ext)if(w.id==fixed[i]&&(w.v[j]/length[j]).h<w.s.l)diff=true;
                if(diff&&(!sparse_shift||fixed[j]<0||i<j))distinct(d,i,j);
            }
        }
    }
    // Every possible contact vector on a new edge, including ties with
    // known walls. Entries at retained sites are finite and hit each
    // connected component at most once. Off that set the dotted half-line
    // is bounded by a quadratic inequality for each existing wall.
    // For a dotted edge, intersect the upper endpoint with the next
    // allowed contact on each exterior wall. Only a lower bound for the
    // contact at the current upper endpoint is required.
    i64 closer(int i,const Vec& R,I k,i64 upper)const{
        for(int it=0;it<angle_steps&&upper>0;++it){
            i64 old=upper;
            for(auto& w:ext){
                I P=w.v[i],L=dotI(R,w.b),U=I::exact(upper);
                I time=root(pos(CC[i][i]-k*square(U)));
                I numerator=time*w.s-P-U*L;
                if(numerator.h<0&&(!P.zero()||!L.zero()))continue;
                I denom=U*w.z;
                if(!denom.h)continue;
                // g>=0, so dropping a negative numerator is valid.
                I need=pos(numerator).lo();
                int m=P.zero()&&L.zero()?3:2;
                int last=flag_tail?4:cutoff+1;
                while(m<last&&need.l>(cosines[m]*denom).h)++m;
                if(m==2)continue;
                I g=flag_tail&&m==4?I(1):cosines[m];
                if((denom*g).l<=need.l)continue;
                I T=CC[i][i]*square(w.s)-square(P);
                if(T.h<=0)return 0;
                I W=L+g*w.z;
                upper=min(upper,positive_root(square(w.s)*k+square(W),P*W,T,true));
                if(!upper)break;
            }
            if(old==upper)break;
            ++shifted_contacts;
        }
        return upper;
    }
    // At another vertex of the projected chamber local wall coordinates
    // change, but neither a wall's attachment nor its ambient angles do.
    int allowed_lifts(int id)const{
        if(id<n)return bit(paint[id]);
        return r.source[id]?r.source[id]->kinds:bit(classes)-1;
    }
    int sources(const Vec& u,I z,I s)const{
        if(!fold)return 1;
        if(fold==7){
            I a=triangle_s*(s*time-dotI(mult,u));
            if(a.h<(cos_label(3)*z).l||!spectrum(a,z))return 0;
            return 1;
        }
        int domain=bit(classes)-1;
        auto retain=[&](int id,I h,I scale){
            int options=allowed_lifts(id);
            EACH(i,domain){
                bool ok=false;
                EACH(j,options)if(may_lift(i,j,h,scale)){ok=true;break;}
                if(!ok)domain^=bit(i);
            }
            return domain!=0;
        };
        AXIS(i)if(!retain(ids[i],u[i],z))return 0;
        for(auto& w:ext)if(!retain(w.id,s*w.s-dotI(w.v,u),z*w.z))return 0;
        return domain;
    }
    // The Gram intervals determine all unconditioned common opposites.
    // Only after retrieving these alternatives test the actual exterior.
    void common_table(int axis,int group,I& common,const Index& fixed)const{
        static array<ClosingTable,1024> pool;
        vector<i64> key;
        key.reserve(16+3*n+n*(n+1));
        key.insert(key.end(),{n,axis,group,cutoff,schur_gaps,common.l,common.h});
        AXIS(i){
            int edges=0;
            AXIS(j)if(B[i][j].h<0)edges|=bit(j);
            key.insert(key.end(),{edges,length[i].l,length[i].h});
            AXIS(j){key.push_back(CC[i][j].l);key.push_back(CC[i][j].h);}
        }
        uint64_t slot=41;
        for(i64 x:key)slot=(slot^uint64_t(x))*0x9e3779b97f4a7c15ull;
        slot^=slot>>33;slot*=0xbf58476d1ce4e5b9ull;
        ClosingTable& item=pool[slot>>54];
        if(item.key!=key){
            ++common_tables;
            item.entries.clear();
            item.key=std::move(key);
            item.complete=true;
            Vec tie{};I target=common;
            threshold(axis,0,tie,fixed,group,&target,-1,&item);
            sort(item.entries.begin(),item.entries.end(),[](const auto& a,const auto& b){
                return a.tangent<b.tangent;
            });
        }else ++table_reuse;
        if(!item.complete){common=0;++table_giveup;return;}
        int taken=0;
        AXIS(j)if(fixed[j]>=0)taken|=bit(j);
        for(const auto& row:item.entries){
            if(row.tangent>=common.l)return;
            ++table_tests;
            bool ok=!(row.forced&taken);
            if(ok)for(auto& w:ext){
                I cost=dotI(row.beta,w.v);
                I h=row.time*w.s-cost;
                if((cost.zero()&&h.h<(cosines[3]*w.z).l)||!spectrum(h,w.z)){ok=false;break;}
            }
            if(ok&&fold&&!sources(row.beta,1,row.time)){ok=false;++other_incompatible;}
            if(ok){common=I::exact(row.tangent);return;}
            ++table_cuts;
        }
    }
    I threshold(int i,I floor,Vec& tie,const Index& fixed,int group=0,I* common=nullptr,
                i64 skip=-1,ClosingTable* record=nullptr)const{
        CostMeter watch(CostMeter::pivot);
        I best=1;
        bool pairs=move_level>=3||group;
        tie.fill(I(2));
        if(!pairs&&fixed[i]>=0)return floor;
        if(pairs)skip=-1;
        i64 end=max(skip,floor.l);
        auto test_common=[&](const Vec& v,I s){
            if(!group)return;
            I lower=0;
            EACH(j,group){
                I a=v[j]/length[j];
                if(a.h<=s.l)return;
                I t=(s.lo()/a.hi()).lo();
                if(t.l>lower.l)lower=t;
            }
            if(lower.l<common->l)*common=lower;
        };
        auto offer=[&](int j,I t){if(t.l<tie[j].l)tie[j]=t.lo();};
        if(!record)for(auto& w:ext){
            I A=w.v[i]/length[i];
            if(A.h>w.s.l){
                test_common(w.v,w.s);
                I t=(w.s.lo()/A.hi()).lo();
                if(t.l<best.l)best=t;
                AXIS(j)if((w.v[j]/length[j]).h>w.s.l)offer(j,t);
            }
        }
        if(fixed[i]>=0||(!pairs&&best.l<=end))return floor;
        extern int memo;
        if(!record&&memo>=5&&group&&sparse_shift){
            common_table(i,group,*common,fixed);
            return floor;
        }
        Mat M{};
        int S=all^bit(i);
        EACH(j,S)EACH(k,S)M[j][k]=pos(CC[j][k]-CC[j][i]*CC[i][k]/CC[i][i]);
        vector<int> parts;
        int pending=S;
        while(pending){
            int reached=0,todo=bit(first(pending));
            while(todo){
                int j=first(todo);
                reached|=bit(j);todo^=bit(j);
                EACH(k,pending&~reached)if(B[j][k].h<0)todo|=bit(k);
            }
            parts.push_back(reached);pending&=~reached;
        }
        Vec beta{};
        int work=0;
        auto inspect=[&](int touched,I q){
            if(q.l>=unit)return;
            Vec R=matvec(M,beta,touched);
            I rho=dotI(CC[i],beta,touched)/CC[i][i];
            I k=pos(1-q);
            if(!spherical_band(k,touched,beta))return;
            for(int label=2;label<=cutoff+1;++label){
                I mu=label>cutoff?I::raw(cosines[label].l,unit):cosines[label];
                I a=mu+rho;
                if(a.h<=0)continue;
                I l=length[i]*a;
                I s2=square(l)-k;
                if(!finite_band(s2))continue;
                I s=root(pos(s2)),t=(s.lo()/l.hi()).lo();
                if(!pairs&&t.l>=best.l)continue;
                if(group&&sparse_shift){
                    // A tie on the entire group must lower its current
                    // upper threshold. Once the ratio is too large, it
                    // cannot improve by increasing this axial contact.
                    bool raises=false;
                    EACH(j,group){
                        I A=(a*CC[i][j]+R[j])/length[j];
                        if(s.l>=(A.hi()*common->hi()).h){raises=true;break;}
                    }
                    if(raises){++early_groups;break;}
                }
                if(record){
                    Vec u=beta;u[i]=mu;
                    Vec v=a*CC[i]+R;
                    int forced=0;
                    bool keep=true;
                    i64 bound=0;
                    AXIS(j){
                        I A=v[j]/length[j];
                        if(A.l>=s.h)forced|=bit(j);
                        if(group&bit(j)){
                            if(A.h<=s.l){keep=false;break;}
                            bound=max(bound,(s.lo()/A.hi()).l);
                        }
                    }
                    if(keep&&bound<common->l){
                        if(record->entries.size()>=1536){record->complete=false;return;}
                        record->entries.push_back({u,s,bound,forced});
                    }
                    continue;
                }
                bool ok=true;
                for(auto& w:ext){
                    I h=a*w.v[i]+dotI(R,w.b);
                    I d=s*w.s-h;
                    if(h.zero()&&d.h<(cosines[3]*w.z).l){ok=false;break;}
                    if(!spectrum(d,w.z)){ok=false;break;}
                }
                if(!ok)continue;
                AXIS(j)if(fixed[j]>=0&&((a*CC[i][j]+R[j])/length[j]).l>=s.h)ok=false;
                if(!ok)continue;
                if(fold){
                    Vec u=beta;u[i]=mu;
                    if(!sources(u,1,s)){++other_incompatible;continue;}
                }
                if(group)test_common(a*CC[i]+R,s);
                if(group&&sparse_shift)continue;
                if(t.l<best.l)best=t;
                if(pairs)AXIS(j)if(fixed[j]<0&&((a*CC[i][j]+R[j])/length[j]).h>s.l)offer(j,t);
                if(!pairs&&best.l<=end)return;
            }
            if(group&&(sparse_shift||moved_parts==1))return;
            i64 upper=(I(1)/(1+rho)).h;
            for(auto& w:ext){
                I P=w.v[i],L=dotI(R,w.b),T=CC[i][i]*square(w.s)-square(P);
                if(T.h<=0){upper=0;break;}
                upper=min(upper,positive_root(square(w.s)*k+square(L),P*L,T,true));
                if(!upper)break;
            }
            if(upper>0&&fold==7){
                I P=mult[i]*triangle_s/time,W=(dotI(R,heights)*triangle_s+cosines[3])/time;
                I T=square(triangle_s)*CC[i][i]-square(P);
                if(T.h<=0)upper=0;
                else if(P.h<100*unit&&W.h<25*unit)
                    upper=min(upper,positive_root(square(triangle_s)*k+square(W),P*W,T,true));
            }
            if(upper>0&&angle_steps)upper=closer(i,R,k,upper);
            if(upper>0){
                I t=root(pos(1-k*square(I::exact(upper))/CC[i][i]));
                if(t.l<best.l)best=t.lo();
            }
        };
        auto visit=[&](auto&& self,size_t h,int touched,I cost)->void{
            if(cost.l>=unit||(!pairs&&best.l<=end))return;
            if(++work>5000){best=floor;tie.fill(I(0));if(common)*common=0;
                if(record)record->complete=false;
                return;
            }
            if(h==parts.size()){
                inspect(touched,dotI(beta,matvec(M,beta,touched),touched));
                return;
            }
            self(self,h+1,touched,cost);
            EACH(j,parts[h]){
                for(int m=3;m<=cutoff+1;++m){
                    I u=m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
                    I v=cost+M[j][j]*square(u);
                    if(v.l>=unit)break;
                    beta[j]=u;self(self,h+1,touched|bit(j),v);
                }
                beta[j]=0;
            }
        };
        visit(visit,0,0,0);
        if(best.l<=skip){++skipped_thresholds;return floor;}
        return I::exact(max(best.l,floor.l));
    }
    // At least one edge in a spanning tree has distinct opposites unless
    // the whole component has the same closing wall. Bound the maximum
    // displacement in either case; no farthest hypothesis at q.
    // If there is a displacement of tangent t in the span of the
    // indicated duals, bound its F coefficient by F(Z). Z lies in the
    // span of q and all complementary normals. The nearest direction in
    // this Lorentz cone is proposed at a real hint; only the dyadic
    // vector and its outward norm bound are used for a proof.
    void timelike(Data& d,int subset,I t,const Vec& xi,bool whole=false)const{
        if(!t.l||subset==all)return;
        int rest=all^subset;
        array<double,N> h{},a{};
        double H=1.;
        AXIS(i){
            int k=ids[i];
            h[i]=r.s[k].mid();
            AXIS(j)h[i]-=r.v[k][j].mid()*xi[j].mid();
            h[i]/=r.z[k].mid();
            H+=h[i]*mult[i].mid();
        }
        H/=time.mid();
        if(!(H>0))return;
        I rhs=root(pos(1-square(t)));
        if(trees<3&&H<=rhs.mid())return;
        // Solve B_rest a = h/H by the same bordering recursion.
        double M[N][N]{};
        EACH(i,rest){
            int prev=rest&(bit(i)-1);
            array<double,N> y{};
            y[i]=1;
            EACH(j,prev)EACH(k,prev)y[j]-=M[j][k]*B[i][k].mid();
            double pivot=1;
            EACH(j,prev)pivot+=y[j]*B[i][j].mid();
            if(pivot<1.e-6)return;
            int range=prev|bit(i);
            EACH(j,range)EACH(k,range)M[j][k]+=y[j]*y[k]/pivot;
        }
        double sq=0;
        EACH(i,rest){
            EACH(j,rest)a[i]+=M[i][j]*h[j]/H;
            if(!isfinite(a[i])||abs(a[i])>500)return;
            sq+=a[i]*h[i]/H;
        }
        if(!(sq>0))return;
        double gap=whole?0.:1.-energy_limit/10000.;
        if(trees<3&&sq<1&&H+0.005<rhs.mid()+t.mid()*sqrt(max(0.,H*H*(1-sq)-gap)))return;
        double bound=sq<.99999?1.:sqrt(.99999/sq);
        Vec v{};
        EACH(i,rest)v[i]=I::exact(i64(unit*bound*a[i]));
        I norm=dotI(v,matvec(B,v,rest),rest);
        I val=1-norm;
        if(val.l<unit/1000000)return;
        I b=t.lo()/root(val).lo();
        // H <= rhs + b (H - v.f); the second factor is positive.
        b=b.hi();
        add(d,1-b,(-b)*v,rhs);
        if(!whole&&energy_limit<10000){
            // Retain the positive timelike norm of the centre. A tangent
            // to sqrt(u^2-d) on u>=sqrt(d) is a global upper bound.
            I d0=root(fracI(10000-energy_limit,10000)).lo();
            double target=sqrt(gap)/(H*sqrt(max(1.e-9,1-sq)));
            if(isfinite(target)&&target>.001){
                I a=I::exact(i64(unit*min(.9999,target)));
                I beta=t.lo()/root(1-square(a));
                I w=(beta/root(val)).hi();
                add(d,1-w,(-w)*v,rhs-beta*a*d0);
                ++tree_rows;
            }
        }
        ++tree_rows;
    }
    // Every trivalent node of a spherical diagram is the centre
    // of an induced D4, including when the chamber is projected.
    void four_directions(Data& d,const Vec& proposed)const{
        AXIS(i){
            int group=bit(i);
            I k=1;
            AXIS(j)if(i!=j&&B[i][j].h<0){
                group|=bit(j);
                if(K[i][j].l<k.l)k=K[i][j].lo();
            }
            if(countbits(group)!=4)continue;
            bool extended=false;
            EACH(j,group)EACH(h,all^group)if(B[j][h].h<0)extended=true;
            I t=fork_threshold(k,extended);
            if(extended)++d4_inside;else ++d4_alone;
            timelike(d,group,t,proposed);
        }
    }
    // At an ambient vertex, take the four restored directions or
    // join directions until five are connected. All unchanged visible
    // unit normals outside the selected span are available for the
    // timelike comparison. Do not use the visible energy deficit.
    void restored_tree(Data& d,const Vec& proposed,const Index& kinds,
                       const array<Returned,4>& axes)const{
        int coloured=0,certain=0;
        AXIS(i){
            if(kinds[i]!=1)coloured|=bit(i);
            if(!(kinds[i]&1))certain|=bit(i);
        }
        if(coloured==all)return;
        if(fold==1){
            I k=1;
            for(int j=0;j<3;++j){
                I g=axes[3].correlation(axes[j],all);
                if(g.l<k.l)k=g.lo();
            }
            I t=fork_threshold(k,certain);
            ++d4_whole;
            timelike(d,coloured,t,proposed,true);
        }
        if(fork_steps<2||!coloured)return;
        int D=n+deleted_rank;
        Index sets;
        vector<pair<i64,int>> edges;
        for(int i=0;i<D;++i){
            sets[i]=bit(i);
            for(int j=0;j<i;++j){
                I k=i<n?K[i][j]:j<n?
                    axes[i-n].part[j]/(axes[i-n].length*length[j]):
                    axes[i-n].correlation(axes[j-n],all);
                if(k.l>unit/3&&k.l<unit)edges.push_back({k.l,bit(i)|bit(j)});
            }
        }
        sort(edges.rbegin(),edges.rend());
        int previous=-1;
        for(auto [weight,edge]:edges){
            int i=first(edge),j=first(edge^bit(i));
            if(sets[i]==sets[j])continue;
            int group=sets[i]|sets[j];
            EACH(l,group)sets[l]=group;
            if(countbits(group)<5||!(group&~all))continue;
            int subset=(group&all)|coloured;
            if(subset==previous||subset==all)continue;
            previous=subset;
            I k=I::exact(weight),t=root(2*k/(1+k)).lo();
            ++d4_release;
            timelike(d,subset,t,proposed,true);
        }
    }
    // Join axes in order of decreasing dual correlation. Five axes
    // cannot all be closed by one opposite, by the Lanner bound.
    void forest(Data& d,const Index& fixed,const Vec& xi)const{
        CostMeter watch(CostMeter::tree);
        vector<pair<i64,int>> edges;
        AXIS(i)for(int j=0;j<i;++j)if(K[i][j].l>0&&K[i][j].l<unit)
            edges.push_back({K[i][j].l,bit(i)|bit(j)});
        sort(edges.rbegin(),edges.rend());
        Index part;
        AXIS(i)part[i]=bit(i);
        for(auto [weight,bits]:edges){
            int i=first(bits),j=first(bits^bit(i));
            if(part[i]==part[j])continue;
            int group=part[i]|part[j];
            EACH(k,group)part[k]=group;
            bool required=flag_tail||countbits(group)>=5;
            if(!required&&trees>=2){
                int f=-1;
                EACH(k,group)if(fixed[k]>=0){
                    if(f>=0&&fixed[k]!=f)required=true;
                    f=fixed[k];
                }
                if(f>=0)for(auto& w:ext)if(w.id==f)
                    EACH(k,group)if((w.v[k]/length[k]).h<w.s.l)required=true;
            }
            if(!required)continue;
            I k=I::exact(weight);
            I t=root(2*k/(1+k)).lo();
            timelike(d,group,t,xi);
        }
    }
    bool low_priority(int group,I t,const Vec& xi)const{
        // No decisions about feasibility use this number. It estimates
        // whether an optional displacement could raise the current price.
        double H=1,local[N]{};
        AXIS(i){
            int k=ids[i];
            local[i]=k<n?xi[k].mid():(r.s[k]-dotI(r.v[k],xi)).mid()/r.z[k].mid();
            H+=local[i]*mult[i].mid();
        }
        H/=time.mid();
        double rem=H*H-(1.-energy_limit/10000.);
        EACH(i,all^group)EACH(j,all^group)rem-=local[i]*CC[i][j].mid()*local[j];
        double a=t.mid();
        double rhs=sqrt(max(0.,1-a*a))+a*sqrt(max(0.,rem));
        return H+(sparse_shift==2?.015:.001)<min(1.,rhs);
    }
    void components(Data& d,const Index& fixed,const Vec* hint,const Vec* proposed,
                    const Vec& lower)const{
        int missing=0;
        AXIS(i)if(ids[i]!=i)missing|=bit(i);
        int pending=all;
        while(pending){
            int group=0,todo=bit(first(pending));
            while(todo){
                int j=first(todo);todo^=bit(j);group|=bit(j);
                EACH(i,pending&~group)if(B[i][j].l<0)todo|=bit(i);
            }
            pending&=~group;
            if(countbits(group)<2||group==all)continue;
            int seen=bit(first(group));
            I k=1;
            while(seen!=group){
                int next=-1;i64 cost=-1;
                EACH(i,seen)EACH(j,group&~seen)if(K[i][j].l>cost){
                    cost=K[i][j].l;next=j;
                }
                if(next<0||cost<=0){k=0;break;}
                if(cost<k.l)k=I::exact(cost);
                seen|=bit(next);
            }
            if(k.l<=0||k.l>=unit)continue;
            I t=root(2*k/(1+k)).lo();
            I common=sparse_shift?t:I(1);
            i64 available=0;
            if(sparse_shift)EACH(j,group)available=max(available,lower[j].l);
            if(available>=t.l){
                ++known_groups;
            }else if(countbits(group)<5){
                int pivot=first(group);
                EACH(j,group)if(fixed[j]>=0)pivot=j;
                if(sparse_shift>=2&&fixed[pivot]<0&&proposed&&low_priority(group,t,*proposed)){
                    ++skip_groups;
                    continue;
                }
                ++pivots_seen;
                Vec tie{};
                threshold(pivot,0,tie,fixed,group,&common);
                if(common.l<t.l)t=common;
            }
            if(available>t.l){++cap_groups;t=I::exact(available);}
            if(t.l<=0)continue;
            I intercept=root(pos(1-square(t))).hi();
            Vec x{};
            EACH(j,group)x[j]=t*length[j];
            add(d,1,x,intercept);
            if(proposed)timelike(d,group,t,*proposed);
            if(hint)cout<<" group "<<group<<" K "<<k<<" common "<<common<<" required "<<t<<endl;
            if(!(missing&group)){
                EACH(j,missing){
                    I h=j_lower(root(pos(1-I(1)/square(time.lo()))));
                    for(I a:{h,fracI(7,10),fracI(85,100),fracI(19,20),fracI(49,50)}){
                        if(a.l<unit/10||a.h>=unit)continue;
                        I v=t/root(1-square(a));
                        add(d,1,{},intercept+v,(v*a)*U[j]);
                    }
                }
            }
            if(moved_parts>=2)EACH(j,all^group){
                for(I a:{fracI(3,5),fracI(4,5),fracI(19,20)}){
                    I v=t/root(1-square(a));
                    add(d,1-v,(-v*a)*UU[j],intercept);
                }
            }
        }
    }
    // Through an I2(7) face every incident projected wall is unchanged.
    // At q an exceptionally short common closing wall must have a single
    // simple contact with the pair and at most one with this whole vertex.
    I seven_step()const{
        I c=cos_label(7),b=fracI(1,4)/(1-square(c));
        I base=root(pos((b-fracI(1,2))/(b*square(c)))).lo();
        i64 result=base.l;
        for(int j=-1;j<n;++j){
            I g=j<0?I(0):CC[j][j]/4;
            if(g.l>=unit/2)continue;
            I s=root(pos(b-1+g));
            bool ok=true;
            for(auto& w:ext){
                I h=s*w.s-(j<0?I(0):w.v[j]/2);
                if(!spectrum(h,w.z)){ok=false;break;}
            }
            if(!ok){++seven_rejected;continue;}
            I h=triangle_s*(s*time-(j<0?I(0):mult[j]/2));
            I a=h-b,d=h-b*c;
            // The old triangular wall is a possible identical wall.
            if(!(a.l<=-unit&&a.h>=-unit)&&!spectrum(a,1)&&!spectrum(d,1)){
                ++seven_rejected;continue;
            }
            result=min(result,(s/(root(b)*c)).l);
            ++seven_kept;
        }
        return I::exact(result);
    }
    // At a vertex of a D4 face all of whose lifts are unchanged, the
    // hidden D4 is an entire connected component of the ambient vertex.
    void transverse_step(Data& d,const Vec* proposed)const{
        if(fold!=1&&fold!=7)return;
        I t,delta=0;
        if(fold==1){
            AXIS(i){
                int h=ids[i];
                if(h<n?paint[h]!=0:(!r.source[h]||r.source[h]->kinds!=1))return;
            }
            t=fork_steps?fork_threshold(0,false):root(pos(2/(1+root(3)))).lo();
        }else{
            t=seven_step();
            if(arm_prices){
                I v=hidden_price(*this,arm_prices>=3?&delta:nullptr);
                if(v.l>t.l){++arm_used;t=v;}
            }
            if(unfold_level||arm_prices){
                for(int h=0;h<2;++h){
                    I v=triangle_shadow(time,h);
                    if(v.l>t.l)t=v;
                }
            }
        }
        if(t.l<=0||t.h>=unit)return;
        I s=root(pos(1-square(t))).hi();
        if(fold==7){
            add(d,1,Vec{},s+t*root(fracI(1,5)));
            if(delta.l>t.l){
                I room=root(pos(1-fracI(max(8000,prior),10000)));
                add(d,1,Vec{},root(pos(1-square(delta)))+room);
                ++arm_extra;
            }
        }else{
            EACH(i,attached){
                Vec a{};a[i]=-2*t;
                add(d,1,Vec{},s,a);
            }
        }
        ++transverse_moves;
        if(!proposed)return;
        Vec v=matvec(C,*proposed);
        I cost=dotI(v,*proposed);
        if(cost.l<=0||cost.h>=unit*999/1000)return;
        I weight=t/root(1-cost);
        add(d,1,Vec{},s+weight,weight*v);
        if(fold==7&&delta.l>t.l){
            I a=I(1)/root(1-cost);
            add(d,1,Vec{},root(pos(1-square(delta)))+a,a*v);
        }
        ++transverse_caps;
    }
    // Restore the removed directions at this vertex too. Each exterior
    // wall supplies a shadow on every one of them. A wall closing just
    // one of a pair certifies distinct opposites in the ambient chamber.
    void restore(Data& d,const Vec* proposed)const{
        if(!deleted_rank||lift_depth<3||ext.empty())return;
        if(lift_depth==3&&!proposed)return;
        Index kinds{};array<Returned,4> axes;
        AXIS(i)if(!(kinds[i]=allowed_lifts(ids[i])))return;
        for(int h=0;h<deleted_rank;++h){
            axes[h].calculate(h,CC,kinds,all);
            if(axes[h].length.h>100*unit)return;
        }
        ++restored_frames;
        Vec candidate{};
        I cost;
        if(proposed){
            candidate=matvec(C,*proposed);
            cost=dotI(candidate,*proposed);
            if(cost.l<0||cost.h>unit*999/1000)cost=0;
        }
        auto step=[&](I t,int h,int k,int i,I scale){
            if(t.l<=0||t.l>=unit)return;
            I intercept=root(pos(1-square(t)));
            array<I,4> lambda{};
            lambda[h]=scale/axes[h].length;
            Vec u=lambda[h]*axes[h].part;
            if(k>=0){
                lambda[k]=scale/axes[k].length;
                u=u+lambda[k]*axes[k].part;
            }
            if(i>=0)u=u+scale*UU[i];
            if(combined)combined->step(*this,h,k,lambda,u,intercept);
            // Norm of the COMBINATION in the removed space.
            I norm2=0;
            for(int a:{h,k})if(a>=0)for(int b:{h,k})if(b>=0)
                norm2+=lambda[a]*lambda[b]*deleted_entry(a,b);
            I norm=root(pos(norm2));
            I headroom=removed_room();
            add(d,1,u,intercept+norm*headroom);
            if(cost.l>0){
                I m=norm/root(1-cost);
                add(d,1,u,intercept+m,m*candidate);
            }
            EACH(j,attached){
                int r=deleted_node(paint[j]);
                I ratio;
                for(int b=0;b<deleted_rank;++b){
                    I y=0;
                    for(int a:{h,k})if(a>=0)y+=lambda[a]*deleted_entry(a,b);
                    y=y/deleted_entry(r,b);
                    if(y.h>ratio.h)ratio=y.hi();
                }
                Vec penalty{};penalty[j]=-2*norm_factor[0][paint[j]]*ratio;
                add(d,1,u,intercept,penalty);
            }
            ++restored_rows;
        };
        array<I,4> lower{},returns{};
        array<int,4> diff{},other{};
        for(const auto& w:ext){
            int allowed=allowed_lifts(w.id);
            if(!allowed||w.s.h<=0)continue;
            int close=0,miss=0,hit=0,out=0;
            AXIS(i){
                I x=w.v[i]/length[i];
                if(x.l>w.s.h)close|=bit(i);
                if(x.h<w.s.l)miss|=bit(i);
            }
            for(int h=0;h<deleted_rank;++h){
                I a=axes[h].displacement(w.v,w.z,allowed,all);
                if(a.l>w.s.h){hit|=bit(h);diff[h]|=miss;}
                if(a.h<w.s.l){out|=bit(h);diff[h]|=close;}
                if(a.h<=0||w.s.l<=0)continue;
                i64 y=unit;
                if(w.s.l<a.h)y=(w.s.lo()/a.hi()).l;
                if(a.l<w.s.h)y=min(y,(a.lo()/w.s.hi()).l);
                if(y>lower[h].l)lower[h]=I::exact(y);
            }
            EACH(h,hit)other[h]|=out;
            EACH(h,out)other[h]|=hit;
        }
        if(fork_steps&&proposed)restored_tree(d,*proposed,kinds,axes);
        if(hidden_lengths)original_steps(*this,kinds,axes,lower,diff,other,proposed,returns);
        auto two=[&](int h,int k,int i,I a){
            if(a.l<unit/4||a.l>=unit)return;
            I c=a.lo(),t=root(pos(2*c/(1+c))).lo();
            step(t,h,k,i,released_slope(c,t));
            ++restored_edges;
        };
        for(int h=0;h<deleted_rank;++h){
            if(lower[h].l>unit/3)step(lower[h],h,-1,-1,lower[h]);
            if(returns[h].l>lower[h].l)step(returns[h],h,-1,-1,1);
            EACH(i,diff[h])two(h,-1,i,axes[h].part[i]/(axes[h].length*length[i]));
            EACH(k,other[h]&(bit(h)-1))two(h,k,-1,axes[h].correlation(axes[k],all));
        }
    }
    void prior_energy(Data& d)const{
        if(!prior||secants<2||time.l<unit/2||time.h>96*unit)return;
        Vec t{};
        AXIS(i){
            I top=1;
            for(const auto& w:ext)if(w.v[i].l>0){
                if((w.projected.valid&bit(i))&&w.projected.pivot[i].l>0&&
                   w.projected.step[i].h<top.h){
                    top=w.projected.step[i].hi();++ps_caps;
                }
                I rhs=w.s*length[i];
                if(rhs.h<w.v[i].l)top=I::exact(min(top.h,(rhs.hi()/w.v[i].lo()).h));
            }
            t[i]=top*length[i];
        }
        // F(q) lies in [1/time,1]. Chord under H-(1-b)/H.
        int level=prior;
        if(use_diameter()){
            DiameterFloor rule(fracI(height_per_mille,1000));
            rule.bound(time,1);
            for(auto& w:ext)rule.wall(w.s,w.z);
            level=max(level,rule.floor());
            if(level>prior)++dmt_local;
        }
        I delta=fracI(10000-level,10000),c=I::exact(max(unit,time.h));
        add(d,1+delta*c,t,delta*(1+c));++secant_other;
    }
    void rays_at(Data& d,const Index& fixed,const Vec& at,bool audit=false)const{
        if(!audit&&(!ray_shift||d.impossible||++ry_next%ray_period))return;
        int used=0;
        AXIS(i)if(fixed[i]>=0)used|=bit(i);
        if(!used)return;
        int flexible=0;
        Vec floor{};
        AXIS(i)if(fixed[i]<0){
            for(auto& e:ext){
                I u=pos(e.v[i]/length[i]);
                if(u.l<unit/1024||e.s.l<unit/1024||u.h>256*unit||e.s.h>256*unit)continue;
                // If it closes, its slope is the reciprocal of the
                // tangent. Otherwise the slope itself is a lower bound.
                I a=(e.s.lo()/u.hi()).lo(),b=(u.lo()/e.s.hi()).lo();
                floor[i]=I::exact(max(floor[i].l,min(a.l,b.l)));
            }
            if(floor[i].l>unit/2&&floor[i].l<=unit)flexible|=bit(i);
        }
        used|=flexible;
        if(countbits(used)<2)return;
        Vec f{};
        AXIS(i){
            int j=ids[i];
            if(r.z[j].l<=unit/1024)return;
            f[i]=(r.s[j]-dotI(r.v[j],at))/r.z[j];
        }
        RayPrice a;
        a.height=((1+dotI(mult,f))/time).mid();
        if(!audit&&a.height<.62)return;
        for(auto& e:ext){
            int group=0;Vec u{};
            EACH(i,used)if(fixed[i]==e.id)group|=bit(i);
            if(!group)continue;
            EACH(i,used)u[i]=pos(e.v[i]/length[i]);
            a.witness(group,e.s,u);a.remember(group,e.s,u);
            EACH(i,group&e.projected.valid)if(e.projected.pivot[i].l>0&&
                e.projected.step[i].h<a.ceiling[i].h)a.ceiling[i]=e.projected.step[i].hi();
        }
        EACH(i,used){
            a.Y[i]=dotI(UU[i],f).mid();
            EACH(j,used)a.metric[i][j]=i==j?I(1):pos(K[i][j]);
        }
        a.mask|=flexible;a.unfixed=flexible;
        EACH(i,flexible)a.ceiling[i]=(I(1)/floor[i]).hi();
        a.init();a.propose(audit?4:ray_shift,audit);
        a.certify(d,UU,[&](I L,const Vec& y,I z){add(d,L,y,z);});
    }
    // Iterate over pairs of directions with assigned actual closing
    // walls. The common time and the two cosine coordinates suffice
    // for each projected normal, also after a change of scale.
    void strips_at(Data& d,const Index& fixed,const Vec& at,bool audit=false)const{
        if(d.impossible||d.size()>=24000)return;
        int mask=0;
        AXIS(i)if(fixed[i]>=0)mask|=bit(i);
        if(countbits(mask)<2)return;
        ++st_candidates;
        Vec f{};
        AXIS(i){
            int w=ids[i];
            f[i]=(r.s[w]-dotI(r.v[w],at))/r.z[w];
        }
        double H=((1+dotI(mult,f))/time).mid();
        if(!audit&&(!isfinite(H)||H<.59))return;
        struct Cut{
            const External* e=nullptr;
            Vec axis{};
        };
        array<Cut,N> tab{};
        EACH(i,mask)for(auto& a:ext)if(fixed[i]==a.id){
            tab[i].e=&a;
            EACH(j,mask)tab[i].axis[j]=pos(a.v[j]/length[j]);
        }
        EACH(i,mask)EACH(j,mask&(bit(i)-1)){
            if(fixed[i]==fixed[j]||!tab[i].e||!tab[j].e)continue;
            auto& a=*tab[i].e;auto& b=*tab[j].e;
            if(a.s.l<=0||b.s.l<=0)continue;
            I k=pos(K[i][j]);
            if(k.h>=unit-unit/256)continue;
            I v=root(1-square(k));
            I ai=tab[i].axis[i],aj=tab[i].axis[j];
            I bi=tab[j].axis[i],bj=tab[j].axis[j];
            if(min(ai.l,bj.l)<=unit/1024)continue;
            // Dotted first, then the more general disjoint projected
            // product. Omit the pair if intervals do not decide.
            I ta=pos(ai-k*aj)/v,tb=pos(bi-k*bj)/v;
            I A=pos(square(ta)+square(aj)-square(a.s));
            I B=pos(square(tb)+square(bj)-square(b.s));
            A.h=min(A.h,square(a.z).h);B.h=min(B.h,square(b.z).h);
            if(!A.h||!B.h||A.l>A.h||B.l>B.h)continue;
            if(r.angles[a.id][b.id].l<=(r.z[a.id]*r.z[b.id]).h){
                I contact=a.s*b.s-ta*tb-aj*bj;
                if(contact.l<=0||square(contact).l<=(A*B).h)continue;
            }
            ++st_fixed;
            auto direct=[&](int i,int j,I s,I aj,I time,I bj,I tb,I B){
                I c=I::exact(max(k.l,(aj.lo()/s.hi()).l));
                if(c.l>=unit-unit/4096)return;
                I y=(root(B)+tb).lo()/(bj+time).hi();
                I t=strip_bound(y*root((1+c)/(1-c)),false);
                if(!t.l)return;
                I low=pos(time.lo()/bj.hi()).lo();
                I high=bj.l>time.h?(time.hi()/bj.lo()).hi():I(1);
                if(high.h>unit)high=1;
                for(int pass=0;pass<(moved_strips>=2?2:1);++pass){
                    BasePlane p(c,low,high,pass);
                    if(!p.valid)continue;
                    ++st_passes;
                    Vec u=t*UU[i]+(v*p.b-k*t)*UU[j];
                    I a=v*p.a,b=v*(p.d+root(pos(1-square(t))));
                    if(!audit&&(a.mid()*H-dotI(u,f).mid()<b.mid()-.022))continue;
                    add(d,a,u,b);++st_issued;
                }
            };
            direct(i,j,a.s,aj,b.s,bj,tb,B);
            direct(j,i,b.s,bi,a.s,ai,pos(aj-k*ai)/v,A);
        }
    }
    void rows(Data& d,const Vec* hint=nullptr,const Vec* proposed=nullptr)const{
        if(!valid)return;
        CostMeter watch(CostMeter::move);
        prior_energy(d);
        if(moving_faces&&proposed)moving_face_rows(*this,d,*proposed);
        if(fold){transverse_step(d,proposed);restore(d,proposed);}
        Vec lower{};
        Index fixed;
        shadow(d,fixed,lower,proposed);
        if(moved_strips&&proposed)strips_at(d,fixed,*proposed);
        if(ray_shift&&proposed)rays_at(d,fixed,*proposed);
        if(fork_steps&&proposed)four_directions(d,*proposed);
        if(proposed)forest(d,fixed,*proposed);
        if(tie_level&&proposed&&!d.impossible)tie_rows(*this,d,fixed,*proposed);
        if(moved_parts&&!flag_tail)components(d,fixed,hint,proposed,lower);
        if(move_level>=2&&moved_parts!=1){
            Mat tie;
            Vec raised{};bool gain=false;
            // A trial height may only OMIT work. When it causes a
            // short circuit, keep the already proved shadow floor.
            Vec f{};
            double H=1;
            bool quick=relaxed_shift&&proposed&&move_level<3;
            if(quick){
                AXIS(i){
                    int a=ids[i];
                    f[i]=(r.s[a]-dotI(r.v[a],*proposed))/r.z[a];
                }
                H=((1+dotI(mult,f))/time).mid();
            }
            AXIS(i){
                i64 skip=-1;
                if(quick){
                    double y=dotI(UU[i],f).mid();
                    double t=(H*y+sqrt(max(0.,1+y*y-H*H)))/(1+y*y);
                    if(isfinite(t))skip=i64(unit*clamp(t-relaxed_shift*.002,0.,1.));
                }
                I t=threshold(i,lower[i],tie[i],fixed,0,nullptr,skip);
                if(t.l>lower[i].l){axis(d,i,t);raised[i]=t.lo();gain=true;}
                lower[i]=t;
            }
            if(gain&&tubes&&(has_angle||e8_mask))tube_rows(*this,d,raised,proposed);
            if(move_level>=3)AXIS(i)for(int j=0;j<i;++j){
                I k=K[i][j].lo();
                if(k.l<=0||k.l>=unit)continue;
                if(tie[i][j].l>unit||tie[j][i].l>unit){
                    distinct(d,i,j);continue;
                }
                I a=I::exact(max(tie[i][j].l,lower[i].l));
                I b=I::exact(max(tie[j][i].l,lower[j].l));
                if(!(a+b).l)continue;
                I t=root(2*k/(1+k)).lo();
                I slope=released_slope(k,t);
                I intercept=root(pos(1-square(t))).hi();
                I shared=(b*root(pos(1-square(a)))+a*root(pos(1-square(b))))/(a+b);
                I m=a*b/(a+b);
                if(shared.h>intercept.h)intercept=shared.hi();
                if(m.h>slope.h)slope=m.hi();
                add(d,1,slope*(UU[i]+UU[j]),intercept);
            }
        }
        if(moved_energy&&prior&&proposed)
            energy_at(*this,d,*proposed,lower,fracI(prior,10000));
        if(hint){report(*hint);cout<<" complete thresholds "<<lower<<endl;}
    }
};
#include "moving_faces.hpp"
#include "steps.hpp"
#include "original_steps.hpp"
#include "unions.hpp"
#include "tube.hpp"
#include "vertex_order.hpp"
// Before the unassigned opposites are even selected, any simultaneous
// exchange with a positive definite Gram matrix gives a real vertex.
// The pairwise prefilter only skips optional work. Require the full
// bordered inverse before using either the height or the outgoing rays.
inline int bundles=0,bundle_rays=0;
inline long long bundle_attempts=0,bundle_valid=0,bundle_rows=0,bundle_radiating=0;
template<class Impose> inline void simultaneous_corners(const Star& r,Index& ids,Impose impose){
    if(bundles<2||r.total<n+2)return;
    // Good pairs are separated enough to use the narrow-corner code.
    array<int,N> good{};
    int possible=0;
    for(int a=n;a<r.total;++a)if(r.z[a].l>=unit/1024){
        possible|=bit(a-n);
        for(int b=n;b<a;++b)if(possible&bit(b-n)){
            I m=r.z[a]*r.z[b];
            if(m.l>0&&r.angles[a][b].h<m.l){
                good[a-n]|=bit(b-n);
                good[b-n]|=bit(a-n);
            }
        }
    }
    auto add=[&](auto& next,int avail,int depth)->void{
        while(avail){
            int a=first(avail);
            avail^=bit(a);
            EACH(i,r.source[n+a]->mask){
                if(ids[i]!=i)continue;
                ids[i]=n+a;
                if(depth>=2&&(depth>2||motion<2))impose(depth);
                if(depth<bundles)next(next,avail&good[a],depth+1);
                ids[i]=i;
            }
        }
    };
    add(add,possible,1);
}
// Closing axes may change when another incident wall is replaced.
// Follow only the already assigned walls. The change of slot merely
// proposes a set; the full Gram inverse is checked from the start.
inline int changed_axes=0;
inline long long ca_tests=0,ca_slots=0,ca_valid=0;
struct ChangedAxes{
    struct Item{ Index ids;int depth,removed,added; };
    vector<Item> pending;
    void propose(const Shift& q){
        if(!q.valid||!changed_axes||pending.size()>=24)return;
        int D=0,J=0;
        bool crossed=false;
        AXIS(i)if(q.ids[i]!=i){
            int j=q.ids[i];
            if(j<n||!q.r.source[j])return;
            D|=bit(i);J|=bit(j-n);
            crossed|=!(q.r.source[j]->mask&bit(i));
        }
        int depth=countbits(D)+1;
        if(depth>changed_axes||depth<2)return;
        for(const auto& w:q.ext){
            if(w.id<n||!q.r.source[w.id])continue;
            const auto& a=*q.r.source[w.id];
            if(!crossed&&a.p&&a.p->dotted)continue;
            if(a.p&&a.p->dotted&&D&bit(a.anchor))continue;
            int available=all^D;
            if(!crossed)available&=~a.mask;
            if(a.p&&a.p->dotted)available&=bit(a.anchor);
            EACH(i,available){
                ++ca_tests;
                if((w.v[i]/q.length[i]).h<=w.s.l)continue;
                if((w.projected.valid&bit(i))&&w.projected.pivot[i].h<=0)continue;
                int S=D|bit(i),T=J|bit(w.id-n);
                bool seen=false;
                for(auto& v:pending)if(v.removed==S&&v.added==T){seen=true;break;}
                if(seen)continue;
                auto ids=q.ids;
                ids[i]=w.id;
                pending.push_back({ids,depth,S,T});++ca_slots;
                if(pending.size()>=24)return;
            }
        }
    }
};
// Exercise every face spanned by one or two assigned opposites at p.
inline void move_rows(Data& d,const vector<Wall>& ws,const Vec* hint=nullptr){
    CostMeter clocked(CostMeter::shift);
    Vec proposed{};
    Vec height{},normals{};
    Plane cap;
    bool link=paths&&int(ws.size())>=path_stage;
    bool ranged=exit_ranges&&trees;
    if((trees||chord>=2||link)&&d.exclude(&proposed,nullptr,chord>=2||link||ranged?&height:nullptr,
       nullptr,ranged?&normals:nullptr,nullptr,ranged?&cap:nullptr)){
        d.impossible=true;return;
    }
    optional<EndProgram> state;
    if(link)state.emplace(ws,proposed,&height,path_control);
    Star star(ws);
    if(ranged)star.ranges(normals,height,cap);
    optional<FibreSupport> shared;
    if(fibre_rows&&deleted_rank&&trees&&++fs_calls%fibre_period==0){
        I minimum=root(pos(fracI(ambient_floor()-energy_limit,10000))).lo();
        shared.emplace(deleted_rank,proposed,minimum,removed_room());
        if(fibre_rows>=4)shared->bond(star);
        if(chord>=2||link||ranged){
            Vec top{};
            AXIS(i)top[i]=roots[i]*height[i].hi();
            shared->lower_shell(top,fracI(ambient_floor(),10000));
        }
        EACH(i,attached){
            Vec v{};v[i]=-1;
            int c=paint[i];assert(c>0);
            shared->attachment(deleted_node(c),Form{0,v},norm_factor[0][c],original_height());
        }
        for(auto& w:ws)if(countbits(w.kinds)==1&&w.kinds!=1&&w.z.l>unit/1024){
            int c=first(w.kinds);assert(c>0);
            shared->attachment(deleted_node(c),(I(1)/w.z)*Form{w.s,w.v},
                               norm_factor[0][c],original_height());
        }
    }

    Index ids{};AXIS(i)ids[i]=i;
    VertexOrder marks;
    if(hidden_lengths>=2&&fold>=1&&fold<=4){
        Shift here(star,ids);
        if(shared)here.combined=&*shared;
        if(here.valid)here.restore(d,&proposed);
    }
    ChangedAxes crossed;bool added=false;
    auto impose=[&](int depth=0){
        if(depth){
            if(d.impossible||d.size()>29000)return;
            ++bundle_attempts;
        }
        ++moved_tests;
        Shift q(star,ids);
        if(changed_axes&&q.valid){
            if(added)++ca_valid;
            crossed.propose(q);
        }
        if(state)q.auxiliary=&*state;
        if(shared)q.combined=&*shared;
        if(q.valid&&q.released>=0&&chord>=2)
            q.edge=EndChord(q.rho,q.tangent,height[q.released]);
        int prev=d.size();
        if(depth&&q.valid){
            ++bundle_valid;
            q.add(d,1,{},1);
            if(bundle_rays&&depth>=bundle_rays){
                ++bundle_radiating;
                q.rows(d,hint,trees?&proposed:nullptr);
            }
            bundle_rows+=d.size()-prev;
        }else q.rows(d,hint,trees?&proposed:nullptr);
        marks.track(q,prev,d.size());
    };
    for(int a=0;a<int(ws.size());++a){
        EACH(i,ws[a].mask){
            ids[i]=n+a;
            impose();
            if(motion>=2){
                for(int b=0;b<a;++b)EACH(j,ws[b].mask){
                    ids[j]=n+b;impose();ids[j]=j;
                }
            }
            ids[i]=i;
        }
    }
    simultaneous_corners(star,ids,impose);
    added=true;
    for(size_t i=0;i<crossed.pending.size()&&!d.impossible;++i){
        ids=crossed.pending[i].ids;
        int depth=crossed.pending[i].depth;
        impose(depth);
    }
    if(shared&&!d.impossible)shared->compare(d,fibre_rows);
    if(state){state->price(d);if(path_control&&path_actual&&path_xi)state->check(*path_xi,*path_actual);}
    if(favorites&&marks.check(d))d.impossible=true;
}
