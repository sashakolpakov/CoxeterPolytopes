#pragma once
// A uniform displacement perpendicular to a common face. It is
// available at every point of the face, including edge shadows.
inline long long tube_one=0,tube_two=0,tube_steps=0,tube_directions=0,tube_selected=0;
struct TubeGroup{
    int mask;
    I k;
};
struct TubeLength{
    I a=0,b=0,slack=1;
    TubeLength(I x,I y=0,int prefer=0){
        if(x.l<=unit)return;
        I u=pos(1-I(1)/x.lo()).lo(),v=0;
        if(y.l>unit){
            I sum=pos(1-I(1)/(x.lo()+y.lo())).lo();
            v=pos(1-I(1)/y.lo()).lo();
            if(!prefer){
                i64 upper=max(sum.l/2,sum.l-v.l);
                u=I::exact(min(u.l,upper));
            }
            if(prefer<0){
                v=I::exact(min(v.l,sum.l));
                u=I::exact(min(u.l,sum.l-v.l));
            }else{
                u=I::exact(min(u.l,sum.l));
                v=I::exact(min(v.l,sum.l-u.l));
            }
        }
        a=root(u).lo();b=root(v).lo();
        slack=root(pos(1-square(a)-square(b))).hi();
    }
};
// If at most one wall can shorten the desired simultaneous step,
// choose the other endpoint of each dihedral to avoid that wall.
// a,b are step lengths, x,y coefficients on the sums of unit duals.
struct TurnAside{
    I a=0,b=0,h=1,x=0,y=0;
    TurnAside(I c,I d=0){
        if(c.l<cosines[7].l||c.h>fracI(98,100).l)return;
        bool two=!d.zero();
        if(two&&(d.l<cosines[7].l||d.h>fracI(98,100).l))return;
        I f=I(1)/(4*(1-square(c))),g=two?I(1)/(4*(1-square(d))):I(0);
        I k=f+g,j=two?I::exact(min(f.l,g.l)):f.lo();
        I same=(f*c+g*d)/k;
        I across=f*square(c)+g*square(d);
        i64 hi=min({(1-I(1)/(k+j)).l,((1-I(1)/k+same)/2).l,((k-1)/across).l});
        if(hi<=0||hi>=unit)return;
        if(two){
            i64 u=(1-I(1)/f).l,v=(1-I(1)/g).l;
            if(min(u,v)<=0)return;
            hi=min(hi,u+v);
            if(hi<=(1-I(1)/k).h)return;
            i64 r=clamp(hi/2,max(i64(0),hi-v),min(hi,u));
            a=root(I::exact(r)).lo();b=root(I::exact(hi-r)).lo();
            y=(b/(1+d)).hi();
        }else a=root(I::exact(hi)).lo();
        x=(a/(1+c)).hi();
        h=root(pos(1-square(a)-square(b))).hi();
    }
};
inline long long turned_one=0,turned_two=0,turned_pairs=0,turned_group=0;
// A wall orthogonal to the first end has its foot at that end. Its
// contact with the opposite end determines the exact length.
inline I perpendicular_edge_parameter(I cost,I contact){
    return root(pos((cost-1)/(cost-1+square(contact))));
}
// If both ends of the one-dimensional face are perpendicular walls,
// a timelike projection on its line has a nonzero contact at some end.
inline I perpendicular_edge_floor(const Shift& q,int axis){
    AXIS(i)if(i!=axis&&!q.B[i][axis].zero())return 1;
    for(const auto& w:q.ext){
        I slope=w.v[axis]/q.length[axis];
        if(w.s.l<=0||w.s.h>=slope.l)continue;
        bool pure=true;
        AXIS(i)if(i!=axis&&w.b[i].h>=(w.z/2).l)pure=false;
        if(!pure)continue;
        I t=(w.s/slope).hi();
        if(t.h>=unit)continue;
        // Enlarge very small tangents before reciprocating.
        I t2=square(I::exact(max(t.h,unit/16)));
        return (1+(1-t2)/(4*t2)).lo();
    }
    return 1;
}
inline void tube_rows(const Shift& q,Data& d,const Vec& lower,const Vec* proposed){
    if(!q.valid||(!q.has_angle&&!q.e8_mask)||!tubes||d.size()>32000)return;
    vector<TubeGroup> groups;
    int pending=all;
    while(pending){
        int active=0,todo=bit(first(pending));
        while(todo){
            int i=first(todo);active|=bit(i);
            todo^=bit(i);
            EACH(j,pending&~active)if(q.B[i][j].l<0)todo|=bit(j);
        }
        pending^=active;
        if(countbits(active)<2)continue;
        i64 k=200*unit;
        EACH(i,active)k=min(k,q.CC[i][i].l);
        if(active==q.e8_mask){
            I floor=(4*square(cosines[5])).lo();
            int rest=all^active;
            if(countbits(rest)==1){
                I edge_floor=perpendicular_edge_floor(q,first(rest));
                floor=I::exact(max(floor.l,edge_floor.l));
            }
            groups.push_back({active,floor});
        }
        else if(k>4*unit)groups.push_back({active,I::exact(k/4)});
        else if(countbits(active)==2){
            int i=first(active),j=first(active^bit(i));
            I c=-q.B[i][j];
            if(c.l>=cosines[6].l&&c.h<=cosines[6].h)groups.push_back({active,2});
        }
    }
    if(groups.empty())return;
    Vec scores{};
    double H=0;
    if(proposed){
        Vec f{};
        AXIS(i){
            int at=q.ids[i];
            f[i]=(q.r.s[at]-dotI(q.r.v[at],*proposed))/q.r.z[at];
        }
        scores=matvec(q.UU,f);
        H=((1+dotI(q.mult,f))/q.time).mid();
    }
    auto best=[&](int mask){
        if(!proposed||tubes>2)return mask;
        int i=first(mask);
        EACH(j,mask)if(scores[j].mid()<scores[i].mid())i=j;
        return bit(i);
    };
    auto emit=[&](const TubeLength& t,int mask,int i,int j){
        if(d.size()>35000)return;
        ++tube_directions;
        Vec v=t.a*q.UU[i];
        double val=t.slack.mid()+t.a.mid()*scores[i].mid();
        if(j>=0){
            v=v+t.b*q.UU[j];val+=t.b.mid()*scores[j].mid();
        }
        if(proposed&&tubes==1&&val>1.01)return;
        ++tube_selected;
        if(!proposed||tubes>1||H+.04>=val)q.add(d,1,v,t.slack);
        EACH(k,all^mask)if(lower[k].l>0&&lower[k].l<unit){
            I tau=lower[k].lo(),h=root(pos(1-square(tau))).hi();
            if(proposed&&tubes==1&&H+.04<tau.mid()*scores[k].mid()+h.mid()*val)continue;
            q.add(d,1,tau*q.UU[k]+h*v,h*t.slack);
            ++tube_steps;
        }
    };
    auto turn=[&](int r,int s){
        int a=groups[r].mask,b=s<0?0:groups[s].mask;
        if(countbits(a)!=2||(b&&countbits(b)!=2))return;
        int i=first(a),j=first(a^bit(i));
        int k=b?first(b):i,l=b?first(b^bit(k)):j;
        TurnAside t(-q.B[i][j],b?-q.B[k][l]:I(0));
        if(!t.a.l)return;
        if(b)++turned_two;else ++turned_one;
        Vec v=t.x*(q.UU[i]+q.UU[j])+t.y*(q.UU[k]+q.UU[l]);
        I cost=t.h+t.x*(scores[i]+scores[j])+t.y*(scores[k]+scores[l]);
        if(proposed&&tubes==1&&cost.l>unit+unit/50)return;
        q.add(d,1,v,t.h);
        EACH(p,all^(a|b))if(lower[p].l>0&&lower[p].l<unit){
            I tau=lower[p].lo(),h=root(pos(1-square(tau))).hi();
            if(proposed&&tubes==1&&H+.05<tau.mid()*scores[p].mid()+h.mid()*cost.mid())continue;
            q.add(d,1,tau*q.UU[p]+h*v,h*t.h);
        }
    };
    for(int k=0;k<int(groups.size());++k){
        turn(k,-1);
        auto& a=groups[k];
        ++tube_one;
        TubeLength len(a.k);
        if(countbits(a.mask)<3) {
            EACH(i,best(a.mask))emit(len,a.mask,i,-1);
        }else EACH(i,a.mask){
            // Orthogonal projection within the fixed block. An exterior
            // contact at j leaves at least u after removing direction i.
            I step=1;
            EACH(j,a.mask){
                // At least one contact on E8 is multiple or disjoint.
                I weight=a.mask==q.e8_mask?fracI(1,2):fracI(1,4);
                I cost=(weight*q.CC[j][j]).lo();
                if(a.mask==q.e8_mask)cost=I::exact(max(cost.l,a.k.l));
                if(cost.l<=unit){step=0;break;}
                I u=i==j?I(0):pos(weight*(q.CC[j][j]-square(q.CC[j][i])/q.CC[i][i])).lo();
                if(u.l>=unit)continue;
                I t=root(pos((cost-1)/(cost-u))).lo();
                if(t.l<step.l)step=t.lo();
            }
            TubeLength chosen=len;
            if(step.l>len.a.l&&step.l<unit){
                chosen.a=step;
                chosen.slack=root(pos(1-square(step))).hi();
                ++turned_group;
            }
            emit(chosen,a.mask,i,-1);
        }
        for(int h=0;h<k;++h){
            auto& b=groups[h];
            turn(k,h);
            ++tube_two;
            int width=tubes>=3;
            for(int mode=-width;mode<=width;++mode){
                TubeLength z(a.k,b.k,mode);
                EACH(i,best(a.mask))EACH(j,best(b.mask))emit(z,a.mask|b.mask,i,j);
            }
        }
    }
}
