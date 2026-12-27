#pragma once
// Displacements into a D8 component along its edge, accounting for
// the old end wall which is not perpendicular to the component.
inline bool retained_fork(int scope){
    int tips=0,hubs=0,short_tips=0;
    if(countbits(scope)<7||res[scope].parts.size()!=1)return false;
    EACH(i,scope){
        int adj=graph[i]&scope,degree=countbits(adj);
        EACH(j,adj)if(old_labels[i][j]!=3)return false;
        if(degree==1){
            ++tips;
            if(countbits(graph[first(adj)]&scope)==3)++short_tips;
        }else if(degree==3)++hubs;
        else if(degree!=2)return false;
    }
    return tips==3&&hubs==1&&short_tips==2;
}

inline bool fork_excluded_width(I y){
    return y.l>=7*unit/8&&(y.h<=fracI(19,20).l||y.l>=fracI(99,100).h||
        (y.l>=fracI(971,1000).h&&y.h<=fracI(98,100).l));
}
inline long long fork_gap_nodes=0;
inline bool fork_gap(const List& chosen,const List& pool,int rem){
    if(!tubes||n!=9||family!='D'||side||rank_main!=9)return false;
    // An actual wall is either already chosen or in the entire pool
    // for that axis. Each surviving choice must satisfy the premise.
    for(int axis:{0,1}){
        bool seen=false;
        const List& candidates=(rem&bit(axis))?pool:chosen;
        for(const auto& w:candidates)if(w.mask&bit(axis)){
            seen=true;
            if(axis==0){
                if(!w.p->dotted||w.mask!=bit(0)||w.p->contact!=bit(0)||
                   !fork_excluded_width(w.y))return false;
            }else if(w.p->dotted||(w.p->contact&bit(0)))return false;
        }
        if(!seen)return false;
    }
    ++fork_gap_nodes;return true;
}

inline int fork_edge_rows(Data& d,const List& ws,bool fixture=false){
    if(!tubes)return 0;
    if(fixture){if(n!=8||family!='X')return 0;}
    else if(n!=9||family!='D'||side||rank_main!=9)return 0;
    int rows_before=d.size();
    for(const auto& closer:ws){
        if(countbits(closer.p->contact)!=1)continue;
        int axis=first(closer.p->contact),scope=all^bit(axis);
        // A finite wall can close several axes, including an axis
        // earlier than its sole contact in the original ordering.
        if(!(closer.mask&bit(axis)))continue;
        if(!fixture&&(axis!=0||!closer.p->dotted||closer.mask!=bit(0)||closer.y.l<7*unit/8))continue;
        if(!retained_fork(scope))continue;
        int attaching=graph[axis]&scope;
        if(countbits(attaching)!=1||old_labels[axis][first(attaching)]!=3)continue;

        const Mat& inverse=res[scope].C;
        I cost_floor=((fixture?2:4)*square(cosines[5])).lo();
        I opening_parameter=closer.y;
        // Check every already assigned exterior wall against this floor.
        for(const auto& w:ws){
            if(&w==&closer||!(w.p->contact&scope))continue;
            I cost=dotI(w.beta,matvec(inverse,w.beta,scope),scope);
            if(cost.h<(cost_floor*square(w.z)).l){d.impossible=true;return d.size()-rows_before;}
            if(!fixture&&(w.mask&bit(1))&&!w.p->dotted&&!(w.p->contact&bit(0))){
                // A finite second wall perpendicular to the old first wall
                // must also be perpendicular to the new first wall.
                int remaining=scope^bit(1),attachment=w.p->contact&remaining;
                if(countbits(attachment)!=1||w.p->m[first(attachment)]!=3||
                   fork_excluded_width(closer.y)){
                    d.impossible=true;return d.size()-rows_before;
                }
                int j=first(attachment);
                I u=res[remaining].C[j][j]/4;
                I p2=square(dotI(inverse[1],w.beta,scope)/w.z)/2;
                I denom=2*p2+u-1;
                if(denom.l>0){
                    I required=root(pos(2*(p2+u-1)/denom));
                    if(!cross_interval(opening_parameter,required)){
                        d.impossible=true;return d.size()-rows_before;
                    }
                }
            }
        }
        I cosine=closer.p->dotted?I(1)/opening_parameter:closer.p->b[axis];
        I cosh_length=(roots[axis]*cosine).lo();
        if(cosh_length.l<=unit)continue;
        I end=root(pos(square(cosh_length)-1)).lo();
        int tip=first(attaching);
        EACH(i,scope){
            I step=1;
            EACH(j,scope){
                I b=I::exact(max(cost_floor.l,(inverse[j][j]/2).l));
                I u=i==j?I(0):pos((inverse[j][j]-square(inverse[i][j])/inverse[i][i])/2).lo();
                if(u.l>=unit)continue;
                I a=root(pos((b-1)/(b-u))).lo();
                if(a.l<step.l)step=a;
            }
            if(step.l<=0||step.l>=unit)continue;
            I dual_length=root(inverse[i][i]);
            Vec dual=(I(1)/dual_length)*inverse[i];
            I nu=inverse[i][tip]/(2*dual_length);
            I start=(step*nu*roots[axis]).hi();
            if(start.h>end.l)continue;
            I slack=root(pos(1-square(step))).hi();
            for(I travel:{start,end})
                d.add(travel*U[axis]+step*dual,root(1+square(travel))-slack);
        }
    }
    return d.size()-rows_before;
}
