#pragma once
// A moving vertex gives observations of the SAME removed normal heights
// eta. Keep a few observations l(xi) <= a.eta. Given any nonnegative
// coefficients, sum them and apply Cauchy just once in the removed span.
// Floating coordinate ascent chooses the coefficients only.
inline int fibre_rows=0,fibre_period=1;
inline long long fs_calls=0,fs_seen=0,fs_retained=0,fs_mixed=0,fs_height=0,fs_paid=0;
struct FibreSupport{
    using Coef=array<I,4>;
    struct Entry{
        Coef a{};
        Form l{};
        double value=-1e90,scale=0;
        int id=-1;
    };
    int rank;
    I floor,room;
    const Vec& at;
    array<Coef,4> gram{};
    array<Entry,48> slots{};
    bool all_rows=false;
    static I g(int r,int h,int j){
        if(h==j)return 1;
        if(fold==1)return h==3||j==3?-fracI(1,2):I(0);
        if(abs(h-j)!=1)return 0;
        return max(h,j)==r-1?-root(2)/2:-fracI(1,2);
    }
    I square_cost(const Coef& a)const{
        I b=0;
        for(int i=0;i<rank;++i){
            b+=square(a[i]);
            for(int j=0;j<i;++j)b+=2*gram[i][j]*a[i]*a[j];
        }
        return pos(b);
    }
    static bool safe(const Form& f){
        if(absI(f.h).h>1024*unit)return false;
        AXIS(i)if(absI(f.v[i]).h>1024*unit)return false;
        return true;
    }
    // Both xi and eta are nonnegative. A coefficient interval may
    // depend on all wall lengths. Weakening each row in this direction
    // first preserves the joint witness for the whole box.
    void record(int slot,Form l,Coef a){
        if(!safe(l))return;
        for(int i=0;i<rank;++i){
            if(absI(a[i]).h>64*unit)return;
            a[i]=a[i].hi();
        }
        l.h=l.h.lo();AXIS(i)l.v[i]=l.v[i].hi();
        I q=square_cost(a);
        if(q.h<=unit/65536)return;
        double s=1/sqrt(q.mid());
        if(!isfinite(s)||s>1024)return;
        double x=l.eval(at).mid()*s;
        if(!isfinite(x))return;
        ++fs_seen;
        if(x<=slots[slot].value)return;
        slots[slot]={a,l,x,s,slot};++fs_retained;
    }
    FibreSupport(int r,const Vec& point,I minimum,I allowance,bool audit=false):
        rank(r),floor(minimum),room(allowance),at(point),all_rows(audit){
        assert(2<=r&&r<=4&&((fold==1&&r==4)||(fold>=2&&fold<=4&&r==fold)));
        Coef v{};
        for(int h=0;h<rank;++h)for(int j=0;j<rank;++j)gram[h][j]=g(rank,h,j);
        for(int h=0;h<rank;++h){
            Coef e{};e[h]=1;record(16+h,{},e);
            v[h]=root(deleted_entry(h,h));
        }
        if(floor.l>0){
            record(28,{floor,{}},v);
            for(int i=0;i<rank;++i){
                Coef a{};I w=4;
                for(int h=0;h<rank;++h){
                    a[h]=deleted_entry(i,h);
                    w=I::exact(min(w.l,(a[h]/v[h]).l));
                }
                record(i*4+i,{w*floor,{}},a);
            }
        }
    }
    // For a known attachment the unit ambient normal is
    // sigma w - one half of the corresponding removed dual.
    void attachment(int node,const Form& wall,I sigma,I cap){
        assert(node>=0&&node<rank);
        Coef negative{},positive{};
        for(int j=0;j<rank;++j){
            positive[j]=deleted_entry(node,j);
            negative[j]=-positive[j];
        }
        record(20+node,(-2*sigma)*wall,negative);
        record(24+node,(2*sigma)*wall-Form{2*cap,{}},positive);
    }
    // Compare two actual ambient walls whose attachments are known.
    // Scale by projection lengths before summing their heights.
    void pair(int p,int q,const Form& lhs,I cap){
        if(!p&&!q)return;
        Coef a{};
        int i=p?deleted_node(p):deleted_node(q),j=q?deleted_node(q):i;
        for(int c:{p,q})if(c)for(int h=0;h<rank;++h)
            a[h]+=deleted_entry(deleted_node(c),h)/(2*norm_factor[0][c]);
        record(32+4*min(i,j)+max(i,j),lhs-Form{cap,{}},a);
        ++fs_height;
    }
    template<class Point>
    void bond(const Point& r){
        for(int i=0;i<r.total;++i){
            int a=i<n?bit(paint[i]):r.source[i]->kinds;
            if(countbits(a)!=1||r.z[i].l<=unit/128||r.s[i].h>64*unit)continue;
            int p=first(a);
            Form l=priced_scale(1,r.z[i])*Form{r.s[i],r.v[i]};
            for(int j=0;j<i;++j){
                int b=j<n?bit(paint[j]):r.source[j]->kinds;
                if(countbits(b)!=1||r.z[j].l<=unit/128||r.s[j].h>64*unit)continue;
                int q=first(b);
                if(!p&&!q)continue;
                I z=r.z[i]*r.z[j];
                I h=r.angles[i][j]*norm_factor[p][q]-z*correction[p][q];
                if(h.l<=0||z.l<=unit/4096||h.l>3*z.h||h.h>1024*unit)continue;
                Form v=priced_scale(1,r.z[j])*Form{r.s[j],r.v[j]};
                I u=I(1)/norm_factor[0][p],w=I(1)/norm_factor[0][q];
                pair(p,q,l+v,ambient_allowance(u,w,h,z,ambient()));
                if(h.l>(z*cosines[3]).h){
                    if(p)pair(p,0,l,ambient_allowance(u,0,h,z,ambient()));
                    if(q)pair(q,0,v,ambient_allowance(w,0,h,z,ambient()));
                }
            }
        }
    }
    void observe(int h,int k,const Coef& lambda,const Form& lower){
        Coef a{};
        for(int j=0;j<rank;++j)for(int i:{h,k})if(i>=0)
            a[j]+=lambda[i]*deleted_entry(i,j);
        int i=k<0?h:k;
        record(min(h,i)*4+max(h,i),lower,a);
    }
    // Convert H - u.F(m) - intercept to a lower affine form.
    template<class Point>
    void step(const Point& q,int h,int k,const Coef& lambda,const Vec& u,I intercept){
        if(q.time.l<unit/2||q.time.h>100*unit)return;
        I c=I(1)/q.time;
        bool refined=scale_rows&&q.tighter.ok;
        Form l{(refined?q.tighter.offset:c)-intercept,{}};
        AXIS(i){
            int j=q.ids[i];
            if(q.r.z[j].l<unit/1024||q.r.s[j].h>128*unit)return;
            I a=priced_scale((refined?q.tighter.slopes[i]:c*q.mult[i])-u[i],q.r.z[j]);
            if(absI(a).h>512*unit)return;
            l.h+=a*q.r.s[j];l.v=l.v+a*q.r.v[j];
        }
        observe(h,k,lambda,l);
        if(q.released>=0&&q.edge.valid){
            int i=q.released;
            I v=u[i].hi(),a=(v*q.rootK).hi();
            I left=q.edge.x.lo(),right=q.edge.x.hi(),width=right-left;
            if(absI(a).h>64*unit||width.l<unit/65536)return;
            I l0=q.edge.at(left,1,a),l1=q.edge.at(right,1,a);
            I m=(l0-l1)/width;
            Vec rest=u;rest[i]=0;
            rest=rest-v*q.R;
            if(absI(m).h>1024*unit)return;
            observe(h,k,lambda,{l0+m*left-intercept,rest+m*::U[i]});
        }
    }
    // Given an upper affine estimate on visible energy, keep its
    // value when bounding the removed energy from below. A chord in
    // the norm of the removed part uses the same two radius endpoints.
    void lower_shell(const Vec& v,I ambient_energy){
        if((room+floor).l<unit/512)return;
        Form linear=(I(1)/(room+floor))*Form{ambient_energy+floor*room,v};
        Coef a{};
        for(int i=0;i<rank;++i)a[i]=root(deleted_entry(i,i));
        record(28,linear,a);
        for(int j=0;j<rank;++j){
            Coef u{};I best=4;
            for(int i=0;i<rank;++i){
                u[i]=deleted_entry(i,j);
                best=I::exact(min(best.l,(u[i]/a[i]).l));
            }
            record(4*j+j,best*linear,u);
        }
    }
    bool impose(Data& d,const Vec& direction,I length,int sweeps)const{
        array<const Entry*,48> row{};
        int s=0;
        for(auto& v:slots)if(v.id>=0)row[s++]=&v;
        if(s<=rank)return false;
        double x[48]{},b[4]{},columns[48][4]{},products[48][4]{};
        for(int j=0;j<s;++j){
            auto& c=*row[j];
            for(int k=0;k<rank;++k)columns[j][k]=c.a[k].mid()*c.scale;
            for(int k=0;k<rank;++k)
                for(int i=0;i<rank;++i)products[j][k]+=gram[k][i].mid()*columns[j][i];
        }
        // Minimize one half of the squared norm of the sum minus
        // its affine lower bound at the proposed visible vector.
        for(int t=0;t<sweeps;++t)for(int j=0;j<s;++j){
            double improve=row[j]->value;
            for(int k=0;k<rank;++k)improve-=b[k]*products[j][k];
            double y=clamp(x[j]+improve,0.,1024.);
            for(int k=0;k<rank;++k)b[k]+=(y-x[j])*columns[j][k];
            x[j]=y;
        }
        double total=0,left=0,right=0;
        for(int i=0;i<s;++i){total+=x[i]*row[i]->scale;left+=x[i]*row[i]->value;}
        for(int h=0;h<rank;++h)for(int j=0;j<rank;++j)
            right+=b[h]*b[j]*gram[h][j].mid();
        if(!isfinite(total)||total<1e-9)return false;
        double cap=length.l>0&&length.h<unit?
            min(room.mid(),sqrt(max(0.,1.-length.mid()))):room.mid();
        if(!all_rows&&left+.004*total<cap*sqrt(max(0.,right)))return false;
        Form l{};Coef a{};
        int nonzero=0;
        for(int j=0;j<s;++j){
            if(x[j]<=0)continue;
            const Entry& r=*row[j];
            I weight=I::exact(i64(clamp(x[j]*r.scale/total,0.,1.)*unit));
            if(!weight.l)continue;
            l=l+weight*r.l;
            for(int k=0;k<rank;++k)a[k]+=weight*r.a[k];
            ++nonzero;
        }
        if(!nonzero)return false;
        fs_mixed+=nonzero>=2;
        int before=d.size();
        I radius=root(square_cost(a));
        l.at_most(d,radius*room);
        if(length.l>0&&length.h<unit*999/1000){
            I m=radius/root(1-length);
            d.add(l.v-m*direction,l.h-m);
        }
        // If every coefficient is nonpositive, a lower bound on
        // the removed norm improves the right side even further.
        I lower=128;
        for(int j=0;j<rank;++j){
            I v=-a[j]/root(deleted_entry(j,j));
            lower=I::exact(min(lower.l,v.l));
        }
        if(lower.l>=0)l.at_most(d,-lower*floor);
        if(before!=d.size())++fs_paid;
        return before!=d.size();
    }
    void compare(Data& d,int passes)const{
        Vec direction=matvec(C,at);
        I length=dotI(at,direction);
        impose(d,direction,length,passes);
    }
};
