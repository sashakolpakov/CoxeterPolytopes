#pragma once
// One unknown opposite at a vertex reached from p. Keep the very
// same variable in the contact LP and in all rows at its far end.
// No further diagram is assumed and an unfinished split proves nothing.
#include "reverse_contact.hpp"
#include "restored_turns.hpp"
inline long long ct_tried=0,ct_nodes=0,ct_rows=0,ct_programs=0,ct_hits=0,ct_closed=0;
inline long long ct_stop=0,ct_visits=0,ct_rejected=0;
inline vector<string> ct_trials;
inline long long ct_lateral=0,ct_leave=0;
inline long long ct_chords=0,ct_parents=0,ct_added=0,ct_prior=0,ct_recent=0;
inline long long ct_win[N][N]{};
inline long long rp14_pairs=0,rp14_axis=0,rp14_main=0,rp14_tail=0;
inline long long af15_tested=0,af15_removed=0,af15_prices=0,af15_disjoint=0;
inline int ct_from=-1,ct_axis=-1;
inline void remember_turn(int a,int b){
    ++ct_win[a][b];ct_from=a;ct_axis=b;
}
// Each child LP may select more rows of the SAME parent for later
// children. Only the unchanged rows indexed in that parent are saved.
struct TurnCore{
    const Data& parent;
    Data core;
    int probes=0;
    TurnCore(const Data& p,const Vec& hint):parent(p),core(p.shortlist(hint)){}
    void retain(const vector<i64>& weights){
        if(weights.size()<size_t(parent.size()))return;
        for(int i=0;i<parent.size()&&core.size()<60;++i)if(weights[i]){
            auto a=parent.rows.begin()+i*(n+1);
            bool old=false;
            for(int j=0;j<core.size();++j)
                if(equal(a,a+n+1,core.rows.begin()+j*(n+1))){old=true;break;}
            if(old)continue;
            core.rows.insert(core.rows.end(),a,a+n+1);
            ++ct_added;
        }
    }
    bool check(Data& allrows,Vec& point){
        ++ct_parents;
        vector<i64> weights;
        if(!allrows.exclude(&point,nullptr,nullptr,nullptr,nullptr,&weights))return false;
        retain(weights);
        return true;
    }
};
struct TurnPrice {
    const Shift& q;
    int i,kept;
    Mat D{};
    I mark_floor;
    explicit TurnPrice(const Shift& q,int i,int keep=-1,I bound=0)
        :q(q),i(i),kept(keep),mark_floor(bound){
        assert(kept<0||(kept<n&&q.ids[kept]==kept&&(kept!=i||mark_floor.l>0)));
        AXIS(j)if(j!=i)AXIS(k)if(k!=i){
            D[j][k]=pos(q.CC[j][k]-q.CC[j][i]*q.CC[i][k]/q.CC[i][i]);
            if(j==k&&D[j][j].h>=unit)D[j][j].l=max(unit,D[j][j].l);
        }
    }
    // Treat each certain bond at its least possible order. If the
    // resulting graph is not spherical, increasing edge weights and
    // adding edges cannot yield a positive definite vertex Gram.
    bool spherical(const Vec& beta)const{
        if((fold&&!marked_fork())||n>10||cutoff<6)return true;
        if(marked_fork()){
            int domain=bit(classes)-1;
            AXIS(j)if(j!=i)domain=fork_candidates(domain,q.allowed_lifts(q.ids[j]),beta[j]);
            ++fg12_checked;
            if(!domain){++fg12_dropped;return false;}
        }
        ++ct_forests;
        array<int,N> adj{};
        int heavy=0,a=-1,b=-1,strong=0;
        AXIS(j)for(int k=0;k<j;++k){
            I c=(j==i?beta[k]:k==i?beta[j]:-q.B[j][k]);
            if(c.l<=0)continue;
            adj[j]|=bit(k);adj[k]|=bit(j);
        }
        if(!positive_forest(adj))return false;
        int S=bit(i),old=0;
        while(S!=old){
            old=S;EACH(j,old)S|=adj[j];
        }
        EACH(j,S)EACH(k,adj[j]&(bit(j)-1)){
            I c=(j==i?beta[k]:k==i?beta[j]:-q.B[j][k]);
            if(c.l<=cosines[3].h)continue;
            ++heavy;a=j;b=k;
            strong=c.l>cosines[5].h?6:c.l>cosines[4].h?5:4;
        }
        if(!heavy||countbits(S)==2)return true;
        if(heavy>1||strong>=6)return false;
        EACH(j,S)if(countbits(adj[j])>2)return false;
        bool end=countbits(adj[a])==1||countbits(adj[b])==1;
        int size=countbits(S);
        return strong==5?end&&size<=4:end||size==4;
    }
    // A form c H + a.f at q. The current incident unit heights f
    // are nonnegative. Transport only after taking the linear combination.
    struct Form {
        I c{};
        Vec a{};
        friend Form operator*(I w,Form u){return {w*u.c,w*u.a};}
        friend Form operator-(Form u,Form v){return {u.c-v.c,u.a-v.a};}
        friend Form operator+(Form u,Form v){return {u.c+v.c,u.a+v.a};}
    };
    void upper(Data& d,Form value,I limit)const{
        // H=(1+mult.f)/time, f_j=(s_j-v_j.xi)/z_j.
        I a=value.c/q.time;
        Vec v{};
        I rhs=a.lo()-limit.hi();
        AXIS(j){
            int k=q.ids[j];
            I b=((a*q.mult[j]+value.a[j])/q.r.z[k]).lo();
            v=v+b*q.r.v[k];rhs+=b*q.r.s[k];
        }
        d.add(v,rhs);++ct_rows;
        // Sharp lower chord in the one changing edge coordinate.
        // All other incident heights here are original xi coordinates.
        int j=q.released;
        if(j>=0&&q.edge.valid&&kept<0&&!fold&&q.rho.l>=unit/128&&
           absI(value.c).h<=32*unit&&absI(value.a[j]).h<=32*unit&&absI(limit).h<256*unit){
            I u=(-value.a[j]).hi();
            Vec rest=-value.a;rest[j]=0;rest=rest-u*q.R;
            q.edge.add(d,j,value.c,u*q.rootK,limit,rest);
            ++ct_chords;
        }
    }
    // A positive marked floor b permits F'(point) <= f_m/b off the facet.
    void global_cap(Data& d,Form value,I limit)const{
        if(kept<0){upper(d,value,limit);return;}
        if(mark_floor.l<=0)return;
        value.a[kept]-=limit/mark_floor;
        upper(d,value,0);
    }
    void end_cap(Data& d,Form value,I limit)const{
        if(i==kept)global_cap(d,value,limit);
        else upper(d,value,limit);
    }
    // Take the larger support over all meeting and disjoint
    // realizations of one contact interval. The extreme values for
    // a disjoint pair occur at the largest possible negative product.
    void contact_support(Data& d,const Form& W,I z,const Form& A,I a,I g)const{
        if(kept>=0||flag_tail||g.l<=0||g.h>48*unit||cutoff<7||
           z.l<unit/2048||a.l<unit/2048)return;
        bool direct=n==9&&!fold&&family!='X',section=marked_fork()&&family!='X';
        if(!direct&&!section&&family!='X')return;
        I r=z*a;
        // The threshold one is absent in a compact chamber.
        bool finite=g.l<r.h,apart=g.h>r.l;
        if(!finite&&!apart){d.impossible=true;return;}
        I single=0,both=0,mixed=0,c=0;
        if(finite){
            int m=3;
            while(m<=cutoff&&g.l>(cosines[m]*r).h)++m;
            c=I::exact(max(cosines[m].l,(g.lo()/r.hi()).l));
            I B=1;
            if(direct)B=m==3?root(fracI(49,80)):root(pos(1-radius_floor(n-2)));
            if(section)B=m>=5?root(fracI(1,5)):root(fracI(energy_limit,10000));
            single=mixed=B*root(pos(1-square(c)));
            both=B*root(pos(2-2*c));
        }
        if(apart){
            ++af15_disjoint;
            I u=r.lo()/g.hi(),one=root(pos(1-square(u)));
            I v=root(pos((1-u)/(1+u)));
            single=I::exact(max(single.h,one.h));
            both=I::exact(max(both.h,2*v.h));
            mixed=I::exact(max({mixed.h,one.h,((1+c)*v).h}));
        }
        I h=z.hi(),b=a.hi();
        I cap=direct&&unit_cap()?fracI(height_per_mille,1000):I(1);
        if(single.h<cap.h){
            upper(d,W,h*single);upper(d,A,b*single);af15_prices+=2;
        }
        if(both.h<2*cap.h){
            upper(d,b*W+h*A,h*b*both);++af15_prices;
        }
        if(c.l>0&&mixed.h<((1+c)*cap).h){
            upper(d,b*W+(h*c)*A,h*b*mixed);
            upper(d,(b*c)*W+h*A,h*b*mixed);
            af15_prices+=2;
        }
    }
    // With A another known normal in scale a, g=-zw.A.
    // Use the global comparison for all pair prices.
    void pair_price(Data& d,const Form& W,I z,const Form& A,I a,I g)const{
        if((kept>=0&&mark_floor.l<=0)||z.l<unit/2048||a.l<unit/2048||g.l<=0||g.h>48*unit)return;
        I r=z*a;
        if(g.l>r.h){
            // Both perpendicular feet are chamber points by acuteness.
            I gap=root(pos(square(g)-square(r)));
            global_cap(d,g*W+square(z)*A,z*gap);
            global_cap(d,square(a)*W+g*A,a*gap);
            return;
        }
        // Support of the height functional on a spherical pair.
        // Keep both possibilities when the box straddles one.
        I c=(g.lo()/r.hi()).lo();
        if(c.l>=unit)return;
        I B=marked_fork()?root(fracI(energy_limit,10000)):I(1);
        if(n>=9&&n<=10&&!fold&&family!='X'){
            if(c.l>cosines[3].h)B=root(pos(1-radius_floor(n-2)));
            else if(g.h<(r*cosines[4]).l)B=root(fracI(49,80));
        }
        I cost=B*root(pos(2-2*c));
        if(g.h>=r.l){
            I other=root(pos(2*(g.hi()/r.lo()-1)));
            if(other.h>cost.h)cost=other.hi();
        }
        if(cost.h<2*unit)global_cap(d,a*W+z*A,r*cost);
        if(g.h<r.l&&B.h<unit){
            I h=r*B*root(pos(1-square(c)));
            global_cap(d,a*W+(z*c)*A,h);
            global_cap(d,(a*c)*W+z*A,h);
        }
    }
    // Use a height estimate on the ambient normals underlying this
    // complete set of projected contacts, including the exterior ones.
    bool lifted_rows_at(const Vec& beta,I mu,I z,I s,const Form& wall,
                        const Vec& products,Data& d)const{
        ++fo11_test;
        Vec b=z*beta;
        b[i]=mu;
        int allowed=q.sources(b,z,s);
        AXIS(j)if(j!=i)allowed=fork_candidates(allowed,q.allowed_lifts(q.ids[j]),beta[j]);
        if(!allowed){++fo11_block;return false;}
        I top=allowed==1?original_height():fibre_height(allowed);
        if(!(allowed&1)&&black_min.l>0)
            upper(d,I(-1)*wall,-z*black_min);
        if(z.l>=unit/192){
            I room=removed_room();
            auto combined=[&](int id,I a,I h,const Form& old)->bool{
                if(h.h<=0||a.l<unit/192)return true;
                RestoredPrice price;
                if(!price.test(allowed,q.allowed_lifts(id),h,z*a,room))return false;
                if(!price.pair)return true;
                ++fo11_pair;
                if(price.cap.h<top.h)top=price.cap;
                I other=fibre_height(q.allowed_lifts(id));
                if(price.single.h<other.l)upper(d,old,a*price.single);
                if(price.both.h<(top+other).h){
                    upper(d,a*wall+z*old,a*z*price.both);++fo11_rows;
                }
                return true;
            };
            AXIS(j)if(b[j].h>0){
                Vec e{};e[j]=1;
                if(!combined(q.ids[j],1,b[j],{0,e}))return false;
            }
            int count=0;
            for(auto& w:q.ext)
                if(!combined(w.id,w.z,products[count++],{w.s,-w.v}))return false;
        }
        upper(d,wall,z*top);
        return !d.impossible;
    }
    // Retained contacts are actual unit cosines even if the length
    // interval is broad or meets zero. Never divide two enclosures
    // containing the same factor z to recover such a cosine.
    void retained_price(Data& d,const Form& W,I z,I t,const Vec& beta,I k)const{
        if(kept>=0||flag_tail)return;
        bool direct=n==9&&!fold&&family!='X';
        bool section=marked_fork();
        if(!direct&&!section&&family!='X')return;
        AXIS(j)if(j!=i&&beta[j].l>0&&beta[j].l<unit){
            I c=beta[j].lo();
            bool main=c.l>cosines[3].h;
            I B=1;
            if(direct){
                if(main)B=root(pos(1-radius_floor(n-2)));
                else if(beta[j].h<cosines[4].l)B=root(fracI(49,80));
            }else if(section&&family!='X'){
                B=root(fracI(energy_limit,10000));
                // A bond of order at least five on this D4 section
                // is between two perpendicular lifts.
                if(c.l>cosines[4].h)B=root(fracI(1,5));
            }
            ++rp14_pairs;
            if(main)++rp14_main;
            I sine=pos(1-square(c)),r=B*root(sine);
            Vec e{};e[j]=1;
            Form A{0,e};
            // A and the true height W/z are both nonnegative.
            upper(d,A,r);
            if(z.h>0){
                I h=z.hi();
                upper(d,W+(h*c)*A,h*r);
                upper(d,c*W+h*A,h*r);
                upper(d,W+h*A,h*B*root(pos(2-2*c)));
            }
            if(B.h>=unit&&family!='X')continue;
            bool isolated=c.l>cosines[5].h;
            if(!isolated){
                isolated=true;
                AXIS(l)if(l!=i&&l!=j&&(!beta[l].zero()||!q.B[j][l].zero()))isolated=false;
            }
            Form Y{t,-q.UU[i]};
            if(isolated){
                ++rp14_axis;
                if(beta[j].h>=unit)++rp14_tail;
                upper(d,Y,z*B);
                upper(d,Y+z.lo()*A,z*B*root(I(2)));
            }else if(sine.l>unit/65536&&k.l>0){
                // The squared projection of the reverse tangent onto
                // this pair is k/(1-c^2) at the true contact.
                I bound=reverse_cap(k.lo()/sine.hi(),B);
                if(bound.h<unit)upper(d,Y,z*bound);
            }
        }
    }
    // An uncertain contact is treated as an unspecified bond.
    // It can neither certify a missing edge nor supply a prescribed
    // label in an induced affine obstruction.
    static int certain(I g,I scale){
        if(g.h<=0||g.h<(cosines[3]*scale).l)return 2;
        if(g.l>0&&g.h<(cosines[4]*scale).l)return 3;
        if(g.l>(cosines[3]*scale).h&&g.h<(cosines[5]*scale).l)return 4;
        if(g.l>(cosines[5]*scale).h&&g.h<(cosines[7]*scale).l)return 6;
        return 7;
    }
    // q plus the proposed wall and optionally a known exterior.
    // For a trial on the released wall only q and the proposal enter.
    bool absent(const Vec& beta,const External* other,int old,int label)const{
        if(n+2>N||cutoff<7||flag_tail||kept>=0||label>6||label==5)return false;
        Forbidden t;
        t.full=bit(n+(other?2:1))-1;
        AXIS(j){
            for(int l=0;l<j;++l)t.bond(j,l,certain(-q.B[j][l],I(1)));
            t.bond(n,j,j==i?(other?old:label):certain(beta[j],I(1)));
            if(other)t.bond(n+1,j,certain(other->b[j],other->z));
        }
        if(other)t.bond(n,n+1,label);
        ++af15_tested;
        if(!t.bad(label))return false;
        ++af15_removed;
        return true;
    }
    // Intersect the allowed length with every original spectrum.
    // A finite upper contact gives a lower bound on sech, too.
    bool narrow(const Vec& beta,I& z)const{
        Vec V=matvec(D,beta);
        I k=pos(1-dotI(V,beta));
        if(!k.h)return false;
        if(k.l<unit/512)return true;
        I R=root(k),rho=pos(dotI(q.CC[i],beta)/q.CC[i][i]);
        auto first_last=[&](I value,I product,int begin,int& a,int& b){
            if(value.h<0)return false;
            a=begin;b=cutoff+1;
            while(a<=cutoff&&value.l>(cosines[a]*product).h)++a;
            while(b>=begin&&value.h<(cosines[b]*product).l)--b;
            return a<=b;
        };
        for(int pass=0;pass<3;++pass){
            auto old=z;
            I u=R/q.length[i];
            int a,b;
            if(!first_last(u-z*rho,z,2,a,b))return false;
            if(!pass&&(b<=cutoff||z.l>=unit/512)){
                while(a<=b&&absent(beta,nullptr,7,a))++a;
                while(b>a&&absent(beta,nullptr,7,b))--b;
                if(a>b)return false;
            }
            if((rho+cosines[a]).l>unit/512)
                z.h=min(z.h,(u/(rho+cosines[a])).h);
            if(b<=cutoff){
                I den=rho+cosines[b];
                if(den.h<u.l)return false;
                if(den.h>unit/512)z.l=max(z.l,(u.lo()/den.hi()).l);
            }
            if(z.h<z.l||!z.h)return false;
            for(auto& w:q.ext){
                I A=pos(w.v[i]/q.length[i]),s=pos(w.s),L=pos(dotI(V,w.b));
                if(max({A.h,s.h,L.h,w.z.h})>24*unit)continue;
                I g=R*(s*root(pos(1-square(z)))-A)-z*L;
                int begin=A.zero()&&L.zero()?3:2;
                if(!first_last(g,z*w.z,begin,a,b))return false;
                if(!pass&&(b<=cutoff||z.l>=unit/512)){
                    int old=certain(u-z*rho,z);
                    while(a<=b&&absent(beta,&w,old,a))++a;
                    while(b>a&&absent(beta,&w,old,b))--b;
                    if(a>b)return false;
                }
                I T=k*(square(s)-square(A));
                if(T.h<=0)return false;
                auto edge=[&](int m,bool top){
                    I P=pos(L+w.z*cosines[m]);
                    return positive_root(k*square(s)+square(P),R*A*P,T,top);
                };
                z.h=min(z.h,edge(a,true));
                if(b<=cutoff)z.l=max(z.l,edge(b,false));
                if(z.h<z.l||!z.h)return false;
            }
            if(old.l==z.l&&old.h==z.h)break;
        }
        return true;
    }
    // New wall is distinct from every exterior wall in q.ext. Its
    // closing direction can force steps on several other edges too.
    bool lateral(Data& d,const Vec& V,I R,I z,I t)const{
        I s=R*t;if(s.h<=0)return false;
        int closes=0,other=0;
        ++ct_lateral;
        Vec lo{},hi{};
        AXIS(j){
            I A=(R*q.UU[i][j]+z*V[j])/q.length[j];
            if(A.h<=0)continue;
            if(A.l>s.h){closes|=bit(j);hi[j]=(s.hi()/A.lo()).hi();}
            else if(A.h<s.l)other|=bit(j);
            I w=s.l>=A.h?I(1):pos(s.lo()/A.hi()).lo();
            if(A.l<s.h)w=I::exact(min(w.l,(pos(A).lo()/s.hi()).l));
            if(w.l>unit)return false;
            lo[j]=w;
        }
        AXIS(j)if(closes&bit(j)){
            for(auto& e:q.ext)
                if((e.v[j]/q.length[j]).l>e.s.h)return false;
        }
        EACH(j,all&~bit(i)){
            if(j==kept)continue;
            I r=lo[j];
            if(r.l>0)upper(d,{1,-r*q.UU[j]},root(pos(1-square(r))));
            if(closes&bit(j))upper(d,{-hi[j],q.UU[j]},0);
        }
        EACH(a,closes)if(a!=kept)EACH(b,other)if(b!=kept){
            I c=pos(q.K[a][b]).lo();
            if(c.l<=0||c.h>=unit)continue;
            I u=root(2*c/(1+c)).lo();
            upper(d,{1,-released_slope(c,u)*(q.UU[a]+q.UU[b])},root(pos(1-square(u))));
        }
        return true;
    }
    // z=sech(length), t=tanh(length). The proposed new unit wall
    // multiplied by z has time R*t and spatial part R*U_i+z*V.
    bool impose(const Vec& beta,I z,Data& d,bool ceiling)const{
        Vec V=matvec(D,beta);
        I k=1-dotI(V,beta);
        if(k.h<=0)return false;
        k=pos(k);
        I R=root(k),rho=dotI(q.CC[i],beta)/q.CC[i][i];
        I mu=R/q.length[i]-z*rho;
        if(!spectrum(mu,z))return false;
        mu=pos(mu);
        I t=root(pos(1-square(z)));
        Vec contact{};
        if(q.ext.size()>N)return true;
        int count=0;
        for(auto& w:q.ext){
            I A=w.v[i]/q.length[i];
            I g=R*(w.s*t-A)-z*dotI(V,w.b);
            if(!spectrum(g,z*w.z))return false;
            contact[count++]=pos(g);
        }
        if(!lateral(d,V,R,z,t))return false;
        if(i==kept){
            ++ct_leave;
            if(mark_floor.l>=fracI(354,1000).h)upper(d,{t,-I(2)*q.UU[i]},0);
        }
        Form wall{R*t,-(R*q.UU[i]+z*V)};
        retained_price(d,wall,z,t,beta,k);
        if(marked_fork()&&kept<0&&!lifted_rows_at(beta,mu,z,R*t,wall,contact,d))return false;
        Form position{1,-t*q.UU[i]};
        end_cap(d,position,z);
        // The shorter subsegment is feasible for every true length.
        // Use its matched tangent and sech in the very same row.
        if(z.h<unit&&z.l<z.h)
            end_cap(d,{1,-root(pos(1-square(z.hi())))*q.UU[i]},z.hi());
        upper(d,I(-1)*wall,0);
        if(kept>=0){
            Vec mark{};mark[kept]=z;
            upper(d,wall-Form{0,mark},0);
        }else if(ceiling)upper(d,wall,z*fracI(height_per_mille,1000));
        if(kept<0||mark_floor.l>0){
            AXIS(j){
                I h=j==i?mu:z*beta[j];
                if(h.l<=0)continue;
                Vec e{};e[j]=1;
                pair_price(d,wall,z,{0,e},1,h);
                if(j==i)contact_support(d,wall,z,{0,e},1,h);
            }
            int a=0;
            for(auto& w:q.ext){
                I g=contact[a++];
                pair_price(d,wall,z,{w.s,-w.v},w.z,g);
                contact_support(d,wall,z,{w.s,-w.v},w.z,g);
            }
        }
        // No division by a box touching zero k. Keep all applicable
        // contact and endpoint rows and omit the new inverse in that case.
        if(k.l<unit/512)return true;
        I inv=I(1)/k;
        Mat B=D;
        V[i]=1;
        Vec lengths{};
        AXIS(j){
            AXIS(h)B[j][h]+=V[j]*V[h]*inv;
            if(B[j][j].l<unit/2||B[j][j].h>128*unit)return true;
            lengths[j]=root(B[j][j]);
        }
        Vec floors{},caps{};
        array<int,N> closes{};closes.fill(-1);caps.fill(I(1));
        // Exterior products and times at the new end all have
        // the common extra factor z. Determine only strict closures.
        auto shadow=[&](int id,I time,const Vec& b){
            if(time.h<0)return false;
            if(!time.h)return true;
            AXIS(j){
                I a=pos(dotI(B[j],b)/lengths[j]);
                if(!a.h)continue;
                I w=time.l>=a.h?I(1):pos(time.lo()/a.hi()).lo();
                if(a.l<time.h)w=I::exact(min(w.l,(a.lo()/time.hi()).l));
                if(w.l>floors[j].l)floors[j]=w;
                if(a.l>time.h){
                    if(closes[j]>=0&&closes[j]!=id)return false;
                    closes[j]=id;caps[j]=(time.hi()/a.lo()).hi();
                }
            }
            return true;
        };
        Vec b{};
        AXIS(j)if(j!=i)b[j]=z*pos(-q.B[i][j]);
        b[i]=mu;
        if(!shadow(0,t/q.length[i],b))return false;
        count=0;
        for(auto& w:q.ext){
            b=z*w.b;b[i]=contact[count++];
            if(!shadow(count,w.s-t*w.v[i]/q.length[i],b))return false;
        }
        array<Form,N> dual{};
        AXIS(j){
            if(j==kept)continue;
            Vec u=(I(1)/lengths[j])*B[j];
            I v=u[i];u[i]=0;
            // The height of the new wall is already multiplied by z.
            dual[j]=v*wall+Form{0,z*u};
            I a=floors[j];
            if(a.l>unit)return false;
            if(a.l>0)end_cap(d,position-a*dual[j],z*root(pos(1-square(a))));
            if(closes[j]>=0)upper(d,dual[j]-caps[j]*position,0);
            if(closes[j]>=0)for(int h=0;h<j;++h)
                if(h!=kept&&closes[h]>=0&&closes[h]!=closes[j]){
                    I corr=(B[j][h]/(lengths[j]*lengths[h])).lo();
                    if(corr.l<=0||corr.h>=unit)continue;
                    I step=root(2*corr/(1+corr)).lo();
                    I coeff=released_slope(corr,step);
                    end_cap(d,position-coeff*(dual[j]+dual[h]),z*root(pos(1-square(step))));
                }
        }
        return true;
    }
    // Express z w in the original basis p, n(p).  Every input
    // normal stays in its original scale, even when a particular
    // external row of Shift was divided by an additional power of two.
    void transport(const Vec& beta,I z,Star& child)const{
        int a=child.total++;
        assert(a<XN);
        Vec V=matvec(D,beta);
        I R=root(pos(1-dotI(beta,V)));
        I t=root(pos(1-square(z)));
        I c=R*t/q.time;
        Vec coeff=c*q.mult-(R*q.UU[i]+z*V);
        Vec v{};
        I s=c;
        AXIS(j){
            int k=q.ids[j];
            coeff[j]=coeff[j]/q.r.z[k];
            v=v+coeff[j]*q.r.v[k];
            s+=coeff[j]*q.r.s[k];
        }
        child.s[a]=s;child.v[a]=v;child.z[a]=z;
        for(int k=0;k<a;++k){
            I g=c*q.r.s[k];
            AXIS(j)g+=coeff[j]*q.r.angles[k][q.ids[j]];
            child.angles[a][k]=child.angles[k][a]=pos(g);
        }
        AXIS(j){
            int k=q.ids[j];
            I contact=(j==i?R/q.length[i]-z*dotI(q.CC[i],beta)/q.CC[i][i]:z*beta[j]);
            child.angles[a][k]=child.angles[k][a]=pos(contact*q.r.z[k]);
        }
    }
    // An unresolved closed interval may itself have no continuation.
    // Test the same necessary-data LP after a change of origin. The
    // time and work ceilings can only cause it to keep the alternative.
    bool onward(const Vec& beta,I z,const Data& rows,const Vec& point,int remaining)const{
        if(i==kept||!remaining||stop_now()||z.l<unit/64||q.r.total>=XN||
           q.r.ranged||q.ext.size()>=N||ct_nodes>=ct_stop)return false;
        AXIS(j)if(q.r.z[q.ids[j]].l<unit/256)return false;
        Star child=q.r;
        int a=child.total;
        transport(beta,z,child);
        if(child.s[a].h<0)return true;
        if(child.s[a].h>64*unit)return false;
        child.s[a]=pos(child.s[a]);
        for(int j=0;j<a;++j)if(!spectrum(child.angles[a][j],z*child.z[j]))return true;
        Index ids=q.ids;ids[i]=a;
        Shift r(child,ids);
        if(!r.valid)return false;
        ++ct_visits;
        Vec f{};
        AXIS(j){
            int l=r.ids[j];
            f[j]=(child.s[l]-dotI(child.v[l],point))/child.z[l];
        }
        double H=((1+dotI(r.mult,f))/r.time).mid();
        vector<pair<double,int>> axes;
        AXIS(j){
            if(j==kept||j==i)continue;
            double t=0;
            bool occupied=false;
            for(const auto& w:r.ext){
                I u=w.v[j]/r.length[j];
                if(u.h>=w.s.l||w.s.l<=0){occupied=true;break;}
                t=max(t,u.mid()/w.s.mid());
            }
            if(occupied)continue;
            double score=H-t*dotI(r.UU[j],f).mid()-sqrt(max(0.,1.-t*t));
            if(isfinite(score))axes.emplace_back(-score,j);
        }
        sort(axes.begin(),axes.end());
        for(auto [cost,j]:axes){
            if(stop_now()||ct_nodes>=ct_stop)break;
            if(TurnPrice(r,j,kept).blocks(rows,point,remaining-1)){
                ++ct_rejected;
                return true;
            }
        }
        return false;
    }
    // All retained contacts in one spherical replacement. The axis
    // contact, including disjoint distances, is priced by its spectrum
    // on the entire closed range 0<=sech<=1.
    bool blocks(const Data& parent,const Vec& hint,int remaining=1)const{
        if(!q.valid||q.ext.size()>N)return false;
        I maximum=1;
        for(auto& w:q.ext){
            I a=w.v[i]/q.length[i];
            // An axis already filled by a known wall is not tested here.
            if(a.h>=w.s.l||w.s.l<=0)return false;
            I t=pos(a.lo()/w.s.hi()).lo();
            maximum=I::exact(min(maximum.h,root(pos(1-square(t))).h));
        }
        ++ct_tried;
        StepList catalog;
        catalog.build(q.CC,q.B,i,n);
        if(!catalog.complete)return false;
        TurnCore essential(parent,hint);
        int budget=1500;
        for(const auto& p:catalog.patterns){
            Vec beta{};
            for(int j=0;j<p.count;++j)beta[p.id[j]]=p.b[j];
            if(!spherical(beta)){++ct_lost;continue;}
            auto walk=[&](auto&& self,I z,int depth)->bool{
                if(--budget<0||stop_now()||ct_nodes>=ct_stop)return false;
                ++ct_nodes;
                if(!narrow(beta,z))return true;
                Data d=essential.core;
                if(!impose(beta,z,d,unit_cap()))return true;
                ++ct_programs;
                if(d.exclude())return true;
                if(kept<0&&!fold&&q.r.total<XN&&q.time.h<=12*unit&&z.l>=unit/96&&
                   ((depth>=2&&q.released>=0)||(n==9&&q.released<0&&z.h-z.l<=unit/128))){
                    Star trial=q.r;
                    transport(beta,z,trial);
                    int before=d.size();
                    if(!ReverseContact(trial,trial.total-1).apply(d))return true;
                    if(d.size()>before&&d.exclude())return true;
                }
                bool leaf=depth>=10||z.h<=z.l+1||(!remaining&&z.h-z.l<=unit/65536);
                if(!leaf&&remaining&&kept<0&&(marked_fork()||(n==9&&!fold))&&z.l>=unit/64&&
                   (depth==0||depth==3||depth==6||depth==8)&&z.h-z.l<unit/24){
                    Vec candidate{};
                    if(d.exclude(&candidate))return true;
                    // Bound speculative work. A failed attempt only keeps
                    // the band and the original split is still available.
                    auto saved=ct_stop;
                    ct_stop=min(saved,ct_nodes+220);
                    bool ends=onward(beta,z,d,candidate,remaining);
                    ct_stop=saved;
                    if(ends){++fg12_saved;return true;}
                }
                // A failed short LP is inconclusive. Periodically test the
                // full parent before bisecting, then remember its active rows.
                if(leaf||((depth==4||depth==7)&&essential.probes<5&&essential.core.size()<52)){
                    if(parent.size()+d.size()>49000)return false;
                    Data allrows=parent;
                    allrows.append(d);
                    Vec point{};
                    ++essential.probes;
                    if(essential.check(allrows,point))return true;
                    if(leaf){
                    if(onward(beta,z,allrows,point,remaining))return true;
                    if(remaining&&ct_trials.size()<25){
                        ostringstream info;
                        info<<setprecision(7)<<"Turn trial";
                        AXIS(j)if(q.ids[j]!=j)info<<" from "<<j+1;
                        info<<" axis "<<i+1<<" sech "<<z<<" retained";
                        AXIS(j)if(beta[j].h)info<<" "<<j+1<<"="<<beta[j];
                        Vec f{};
                        AXIS(j){
                            int id=q.ids[j];
                            f[j]=(q.r.s[id]-dotI(q.r.v[id],point))/q.r.z[id];
                        }
                        I H=(1+dotI(q.mult,f))/q.time;
                        I t=root(pos(1-square(z))),X=dotI(q.UU[i],f);
                        Vec V=matvec(D,beta);
                        I R=root(pos(1-dotI(V,beta)));
                        info<<" H "<<H<<" X "<<X<<" zF "<<R*(t*H-X)-z*dotI(V,f);
                        info<<" zH "<<H-t*X;
                        ct_trials.push_back(info.str());
                    }
                    return false;
                    }
                }
                i64 v=(z.l+z.h)/2;
                return self(self,I::raw(z.l,v),depth+1)&&self(self,I::raw(v,z.h),depth+1);
            };
            if(!walk(walk,I::raw(0,maximum.h),0))return false;
        }
        ++ct_hits;
        return true;
    }
};
// Recheck the last productive directed edge on a difficult assignment.
inline bool repeat_turn(const Data& d,const vector<Wall>& ws,int depth){
    if((!marked_fork()&&(n<9||n>10||fold))||flag_tail||!ray_clip||cutoff<6||!guided||ws.size()>N||
       depth<5)return false;
    bool recent=ct_from>=0&&ct_axis>=0&&ct_axis!=ct_from;
    if(!recent&&(last_i<0||last_j<0||last_i==last_j||depth<10))return false;
    int a=recent?ct_from:last_i,i=recent?ct_axis:last_j;
    for(int j=0;j<int(ws.size());++j)if(ws[j].mask&bit(a)){
        Vec point{};
        if(d.exclude(&point))return true;
        Star star(ws);
        Index ids{};AXIS(k)ids[k]=k;
        ids[a]=n+j;
        Shift q(star,ids);
        if(!q.valid)return false;
        bool next=recent&&((marked_fork()&&ct_recent*2<=ct_prior)||
                  (n==9&&!fold&&depth>=5&&ct_recent*6<ct_prior&&
                   (boxes%17==0||(family=='E'&&ct_win[a][i]>3&&ct_rejected>30))));
        ct_stop=ct_nodes+(next?1250:recent?175:320);
        if(recent)++ct_prior;
        if(!TurnPrice(q,i).blocks(d,point,next?1:0))return false;
        if(recent)++ct_recent;
        remember_turn(a,i);++ct_closed;
        return true;
    }
    return false;
}
inline bool test_next_turn(const Data& d,const vector<Wall>& ws,const Vec& hint,int kept=-1,int effort=0){
    if((!marked_fork()&&(n<9||n>10||fold))||flag_tail||cutoff<6||ws.size()>N)return false;
    Star star(ws);
    ct_trials.clear();
    Index ids{};AXIS(j)ids[j]=j;
    struct Trial {double score;int item,axis,from;};
    vector<Trial> requests;
    // Every original edge is eligible. The scores order tests only.
    for(int j=0;j<int(ws.size());++j)EACH(a,ws[j].mask){
        if(a==kept)continue;
        ids[a]=n+j;
        Shift q(star,ids);
        ids[a]=a;
        if(!q.valid)continue;
        Vec f{};
        AXIS(l){
            int h=q.ids[l];
            f[l]=(star.s[h]-dotI(star.v[h],hint))/star.z[h];
        }
        double H=((1+dotI(q.mult,f))/q.time).mid();
        AXIS(i){
            if(i==kept)continue;
            double bound=0;
            bool known=false;
            for(auto& w:q.ext){
                I b=w.v[i]/q.length[i];
                if(b.h>=w.s.l||w.s.l<=0){known=true;break;}
                bound=max(bound,b.mid()/w.s.mid());
            }
            if(known)continue;
            double X=dotI(q.UU[i],f).mid();
            double score=H-X*bound-sqrt(max(0.,1.-bound*bound));
            if(kept<0){
                if(a==ct_from&&i==ct_axis)score+=4.;
                if(ct_win[a][i])score+=min(.35,.04*log1p(double(ct_win[a][i])));
            }
            if(isfinite(score))requests.push_back({score,j,i,a});
        }
    }
    sort(requests.begin(),requests.end(),[](auto& a,auto& b){return a.score>b.score;});
    int tries=0;
    for(const auto& test:requests){
        if(++tries>(effort?10:25)||stop_now())break;
        ct_stop=ct_nodes+(effort?abs(effort):marked_fork()?1800:12000);
        ids[test.from]=n+test.item;
        Shift q(star,ids);
        ids[test.from]=test.from;
        if(q.valid&&TurnPrice(q,test.axis,kept).blocks(d,hint,effort>0?0:1)){
            if(kept<0)remember_turn(test.from,test.axis);
            ++ct_closed;return true;
        }
    }
    return false;
}
