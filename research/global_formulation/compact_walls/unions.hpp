#pragma once
// Common exits of a set with at least two directions are finite
// at every incident wall. Keep all tie sets, including uncertain ones.
inline long long ue_vertices=0,ue_levels=0,ue_known=0,ue_distinct=0,ue_shared=0,ue_group=0;
inline long long tie_reverse=0,tie_height_rows=0,tie_height_gains=0;
inline I fixture_limit=1;
inline I simultaneous_cap(const Shift& q,int i,I t,I k,I z,
                         const Vec& contact,int domain){
    ExitHeight price{q,i,family=='X'?fixture_limit:original_height()};
    price.band.set(q,i);
    if(!price.unfolded())domain=1;
    I high=0;
    EACH(a,domain){
        I norm=pos(square(price.scale(a))*k).lo();
        I bound=reverse_cap(norm,price.limit);
        AXIS(j)if(contact[j].l>0){
            bound=price.via(a,j,contact[j],z,norm,bound,j!=i);
            if(exit_ranges){
                I h=price.outside(a,q.ids[j],contact[j],z,price.limit);
                if(h.h<price.limit.h)
                    bound=I::exact(min(bound.h,reverse_cap(norm,h).h));
            }
        }
        if(bound.h>high.h)high=bound.hi();
    }
    if(high.l<=0)high=1;
    I tag=price.band.price(t,high);
    if(tag.l>t.l)++tie_height_gains;
    ++tie_reverse;
    return root(pos(1-square(tag.lo()))).hi();
}
struct Tie{
    int mask=0;
    Vec low{},gap{};
};
struct Ties{
    const Shift& q;
    vector<Tie> list;
    bool complete=false;
    Ties(const Shift& q,int i,int work):q(q){
        const auto& data=steps_for(q.CC,q.B,i);
        if(!data.complete)return;
        auto add=[&](const Vec& v,I s,const Vec& contact,I z,int id){
            s=pos(s);
            if(!s.h||(s*q.length[i]).l>=v[i].h)return;
            Tie a;
            AXIS(j){
                if((s*q.length[j]).l>=v[j].h)continue;
                a.mask|=bit(j);
                a.low[j]=(s.lo()/(v[j]/q.length[j]).hi()).lo();
            }
            if(countbits(a.mask)<2)return;
            if(return_caps>=4){
                int domain=1;
                if(fold>=1&&fold<=4)
                    domain=id>=0?q.allowed_lifts(id):q.sources(contact,z,s);
                EACH(j,a.mask){
                    I k=0;
                    if(z.l>unit/512)k=pos(square(v[j]/q.length[j])-square(s))/square(z);
                    a.gap[j]=simultaneous_cap(q,j,a.low[j],k,z,contact,domain);
                }
            }
            list.push_back(a);
        };
        for(const auto& w:q.ext)add(w.v,w.s,w.b,w.z,w.id);
        ue_known+=list.size();
        // The slot holds actual intervals and is keyed by the whole
        // inverse. This cache is cleared on every new table build.
        if(!data.same_built){
            for(int j=0;j<int(data.levels.size());++j){
                const auto& e=data.levels[j];
                if(e.dotted)continue;
                const auto& p=data.patterns[e.shape];
                AXIS(l)if(l!=i&&
                    (e.mu*q.CC[i][l]+p.product(q.CC[l])).h>(e.s*q.length[l]).l){
                    data.same.push_back(j);break;
                }
            }
            data.same_built=true;
        }
        if(int(data.same.size())>work)return;
        Occupied edges(q,i);
        for(int j:data.same){
            ++ue_levels;
            const auto& e=data.levels[j];
            const auto& p=data.patterns[e.shape];
            bool possible=true;
            for(const auto& w:q.ext){
                I b=e.mu*w.v[i]+p.product(w.v),g=e.s*w.s-b;
                if((b.zero()&&g.h<(cosines[3]*w.z).l)||!spectrum(g,w.z)){
                    possible=false;break;
                }
            }
            if(!possible||!edges.finite(p,e.mu,e.s))continue;
            Vec v{};
            AXIS(j)v[j]=pos(e.mu*q.CC[i][j]+p.product(q.CC[j]));
            Vec beta{};beta[i]=e.mu;
            for(int u=0;u<p.count;++u)beta[p.id[u]]=p.b[u];
            add(v,e.s,beta,1,-1);
        }
        complete=true;
    }
    I common(int group)const{
        if(!complete)return 0;
        i64 best=unit;
        for(const auto& w:list)if(!(group&~w.mask)){
            i64 longest=0;
            EACH(j,group)longest=max(longest,w.low[j].l);
            best=min(best,longest);
        }
        return I::exact(best);
    }
    bool pair(Data& d,int i,int j,const Vec& f,double H,bool force)const{
        I k=q.K[i][j].lo();
        if(!complete||k.l<=0||k.l>=unit)return false;
        I step=root(2*k/(1+k)).lo();
        I c=root(pos(1-square(step))).hi(),m=released_slope(k,step);
        I gap=c;
        bool some=false;
        for(const auto& w:list)if((w.mask&bit(j))&&(w.mask&bit(i))){
            // Combine the two step rows using opposite weights.
            I a=w.low[i],b=w.low[j];
            if(a.l<=0||b.l<=0||a.l>=unit||b.l>=unit)return false;
            I intercept=(a*root(pos(1-square(b)))+b*root(pos(1-square(a))))/(a+b);
            I price=a*b/(a+b);
            if(intercept.h>c.h)c=intercept.hi();
            if(price.h>m.h)m=price.hi();
            if(return_caps>=4){
                I f=w.gap[i],g=w.gap[j],slack=(1-k)/2;
                I tight=I::exact(min({((f+g)/2).h,(f+slack).h,(g+slack).h,intercept.h}));
                if(tight.h>gap.h)gap=tight;
            }
            some=true;
        }
        if(return_caps>=4&&some&&gap.h<c.h){
            q.add(d,1,fracI(1,2)*(q.UU[i]+q.UU[j]),gap);
            ++tie_height_rows;
        }
        Vec u=m*(q.UU[i]+q.UU[j]);
        if(!force&&H+.008<c.mid()+dotI(u,f).mid())return false;
        if(some)++ue_shared;else ++ue_distinct;
        q.add(d,1,u,c);
        return true;
    }
};
inline void tie_rows(const Shift& q,Data& d,const Index& fixed,const Vec& trial,bool control){
    if(!control&&(!tie_level||++tie_seen%tie_space))return;
    if(!q.valid||q.time.h>48*unit)return;
    Vec f{};
    AXIS(i){
        int w=q.ids[i];
        f[i]=(q.r.s[w]-dotI(q.r.v[w],trial))/q.r.z[w];
    }
    double h=((1+dotI(q.mult,f))/q.time).mid();
    if(!control&&!(h>.45))return;
    ++ue_vertices;
    array<optional<Ties>,N> axes;
    auto obtain=[&](int i)->const Ties&{
        auto& a=axes[i];if(!a)a.emplace(q,i,control?3000:128);
        return *a;
    };
    vector<pair<i64,int>> edges;
    AXIS(i)for(int j=0;j<i;++j){
        I k=q.K[i][j].lo();
        if(k.l<=0||k.l>=unit)continue;
        int group=bit(i)|bit(j);
        if(tie_level>=2)edges.emplace_back(k.l,group);
        if(!control){
            if(fixed[i]>=0&&fixed[j]>=0)continue;
            if(k.l<unit/5)continue;
            double l=k.mid(),s=sqrt(2*l/(1+l));
            double intercept=sqrt((1-l)/(1+l));
            double y=dotI(q.UU[i]+q.UU[j],f).mid();
            if(h+.014<intercept+.48*s*y)continue;
        }
        obtain(i).pair(d,i,j,f,h,control);
    }
    if(tie_level<2)return;
    sort(edges.rbegin(),edges.rend());
    Index sets;AXIS(i)sets[i]=bit(i);
    for(auto [weight,edge]:edges){
        int i=first(edge),j=first(edge^bit(i));
        if(sets[i]==sets[j])continue;
        int group=sets[i]|sets[j];
        EACH(l,group)sets[l]=group;
        if(countbits(group)>4||group==all)continue;
        I k=I::exact(weight);
        I t=root(2*k/(1+k)).lo();
        if(!control&&q.low_priority(group,t,trial))continue;
        int root=first(group);
        EACH(l,group)if(axes[l])root=l;
        I limit=obtain(root).common(group);
        if(limit.l<t.l)t=limit.lo();
        if(t.l<=unit/3)continue;
        ++ue_group;q.timelike(d,group,t,trial);
    }
}
