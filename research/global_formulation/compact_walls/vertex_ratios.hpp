#pragma once
// At a vertex obtained by replacing several walls the time denominator
// is common. Bound each ratio at the corners of the same box of heights.
inline int normalized_vertex=0;
inline long long nv_boxes=0,nv_edges=0,nv_intercepts=0,nv_lower=0,nv_upper=0;
struct VertexRatios{
    Vec weights{};
    I intercept{};
    bool ok=false;
    struct Grid{
        int count=0;
        Vec column[8];
        I base[8];
        I range(I s,const Vec& b,I initial)const{
            if(!count||absI(s).h>128*unit)return initial;
            AXIS(i)if(absI(b[i]).h>128*unit)return initial;
            I cost;
            for(int t=0;t<count;++t){
                I a=base[t]*s+dotI(column[t],b);
                cost=t?either(cost,a):a;
            }
            ++nv_edges;
            if(initial.h<cost.l||initial.l>cost.h)return initial;
            nv_lower+=cost.l>initial.l;nv_upper+=cost.h<initial.h;
            return both(cost,initial);
        }
    };
    // Raise the coefficients one at a time. At every vertex of
    // the box keep the remaining slack after allowing the full
    // width of every height interval. Leave the enclosures of
    // individual coefficients unchanged.
    Vec slopes{};
    I offset{};
    void improve(const Grid& g,const Vec* bands,bool force){
        offset=intercept;
        AXIS(i)slopes[i]=weights[i].lo();
        if(!force&&!scale_rows)return;
        Vec low{},width{};
        AXIS(i){
            I w=bands?(*bands)[i]:I::raw(0,unit);
            if(w.h<0||w.h>2*unit||w.l>w.h)return;
            low[i]=pos(w).lo();width[i]=w.hi()-low[i];
        }
        I credit[8];
        for(int t=0;t<g.count;++t){
            I free=g.base[t].lo()-intercept;
            AXIS(i)free+=(g.column[t][i].lo()-slopes[i])*low[i];
            if(free.l<0)return;
            credit[t]=free.lo();
        }
        AXIS(i){
            if(width[i].l<unit/4096)continue;
            I b=weights[i].hi();
            for(int t=0;t<g.count;++t){
                I x=g.column[t][i].lo();
                if(x.l>=b.l)continue;
                if(((b-x)*width[i]).h<=credit[t].l)continue;
                b=I::exact(min(b.l,(x+credit[t]/width[i]).l));
            }
            if(b.l<=slopes[i].l)continue;
            for(int t=0;t<g.count;++t){
                I spent=pos(b-g.column[t][i].lo())*width[i];
                if(spent.h>credit[t].l)return;
                credit[t]-=spent.hi();
            }
            offset=(offset-(b-slopes[i])*low[i]).lo();
            slopes[i]=b;++sr_joined;
        }
    }
    void init(Grid& g,const Vec& height,const Mat& C,const Vec& old,I time,
              const Vec* floors,bool force=false){
        if(!force&&!normalized_vertex)return;
        int changed=0,positive=0;
        Vec mid{};
        AXIS(i){
            I z=height[i];
            if(z.l<0||z.h>192*unit)return;
            if(z.l!=z.h)changed|=bit(i);
            if(z.h)positive|=bit(i);
            mid[i]=I::exact((z.l+z.h)/2);
        }
        if(!positive||countbits(changed)>3||(!changed&&!force))return;
        if(!force&&countbits(positive)==1&&normalized_vertex==1)return;
        if(time.l<unit||time.h>200*unit)return;
        I central=root(1+pos(dotI(mid,matvec(C,mid))));
        if(central.h>201*unit)return;
        int count=0;
        Vec box{};
        for(int mask=changed;;mask=(mask-1)&changed){
            Vec point{};
            AXIS(i)point[i]=mask&bit(i)?height[i].hi():height[i].lo();
            Vec y=matvec(C,point);
            AXIS(i)y[i]=pos(y[i]);
            I den=root(1+pos(dotI(y,point)));
            I tangent=(1+pos(dotI(y,mid)))/central;
            if(tangent.l<=unit/256||den.h>201*unit)return;
            I a=I(1)/den.hi(),b=I(1)/tangent.lo();
            if(a.l>b.h)return;
            g.base[count]=I::raw(a.l,b.h);
            AXIS(i){
                I v=g.base[count]*y[i];
                if(v.h>4096*unit)return;
                g.column[count][i]=v;
                box[i]=count?either(box[i],v):v;
            }
            ++count;
            if(!mask)break;
        }
        // Keep the corner minimum for the affine lower bound. Its
        // coefficient must work at the other corners as well.
        AXIS(i){
            I base=old[i]/time;
            if(base.l>box[i].h||base.h<box[i].l)return;
            weights[i]=box[i];
        }
        intercept=(I(1)/time).lo();
        if(floors){
            I bound=2;
            for(int t=0;t<count;++t){
                I lhs=g.base[t].lo();
                AXIS(i)lhs+=pos(g.column[t][i].lo()-weights[i].lo())*pos((*floors)[i]).lo();
                bound=I::exact(min(bound.l,lhs.l));
            }
            if(bound.l>intercept.l){intercept=bound;++nv_intercepts;}
        }
        AXIS(i)weights[i].h=min(weights[i].h,(old[i]/time).h);
        ok=true;g.count=count;++nv_boxes;
        improve(g,floors,force);
    }
};
