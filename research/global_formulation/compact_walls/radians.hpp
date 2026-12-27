#pragma once
// A supporting plane for z times the angle sum about the projected
// centre of a two-face. Each height in the comparison is that of the
// projected unit side, and z is the length of the timelike projection.
inline int around=0;
inline long long arcs_priced=0,arcs_tested=0;
inline I bound_pi(){
    static I pi=16*atan_inverse(5)-4*atan_inverse(239);
    return pi;
}
// Only lower bounds on positive angles occur. Round the argument down,
// then use the half-angle identity and an even number of series terms.
inline I low_turn(I y){
    I x=pos(y).lo();
    bool reverse=x.l>unit;
    if(reverse)x=I(1)/x;
    constexpr int bins=16384;
    int k=reverse?int(cdiv(i128(x.h)*bins,unit)):int(i128(x.l)*bins/unit);
    k=clamp(k,0,bins);
    static array<I,bins+1> table;
    if(!table[k].h&&k){
        I a=fracI(k,bins);
        I u=a/(1+root(1+square(a))),t=u,h=square(u),S=0;
        for(int j=0;j<14;++j){S+=t/(2*j+1);t=-t*h;}
        table[k]=2*either(S,S+t/29);
    }
    return reverse?(bound_pi()/2-table[k]).lo():table[k].lo();
}
struct ArcBound{
    // z*theta >= slope*z - a*height1 - b*height2 - intercept.
    I slope,a,b,intercept;
    double value(double z,double x,double y)const{
        return slope.mid()*z-a.mid()*x-b.mid()*y-intercept.mid();
    }
};
inline I arc_choice(double x,double low=0.,double high=16.){
    return I::exact(i64(unit*clamp(isfinite(x)?x:low,low,high)));
}
// A supporting plane for the angular contribution at one vertex.
// Rounding any lower bound down and any subtracted coefficient up
// keeps it true because the four tested quantities are nonnegative.
inline ArcBound one_arc(I c,double z,double x,double y,int known){
    c=I::exact(clamp(c.l,i64(0),unit-unit/1024));
    I h=arc_choice(z,0,1),r=root((1+c)/(1-c));
    I p=r*h,B=2*p/(1+square(p));
    ArcBound best{(2*low_turn(p)+B).lo(),0,0,(B*h).hi()};
    auto offer=[&](ArcBound alt){
        if(alt.value(z,x,y)>best.value(z,x,y))best=alt;
    };
    auto single=[&](double f,bool second){
        I s=arc_choice(f/z);
        I a=I(1)/(1+square(s));
        I b=s.h?low_turn(I(1)/I::exact(max(s.h,unit/32768))):(bound_pi()/2).lo();
        offer({(b+s*a).lo(),second?I(0):a.hi(),second?a.hi():I(0),0});
    };
    if(known==0)return best;
    single(x,false);
    if(known==2)single(y,true);
    // AM-GM reduces the product of the two heights to a square.
    // A tangent at q>=1 is global after capping its intercept by pi/2.
    auto joint=[&](double f,double g,I label){
        I w=arc_choice(sqrt((g+.000001)/(f+.000001)),.0625,16.);
        I q=arc_choice((w.mid()*f+g/w.mid())/(2*z),1.13+1.2*label.mid());
        I e=root((1+label)/(1-label+2*square(q)));
        I price=2*q*e/(1+square(q));
        I top=(2*low_turn(e)+q*price).lo();
        top=I::exact(min(top.l,(bound_pi()/2).l));
        return ArcBound{top,(price*w/2).hi(),(price/(2*w)).hi(),0};
    };
    if(known==2)offer(joint(x,y,c));
    else{
        // y is the height of an unknown side. The corner lies in the
        // chamber, so y^2+x^2+z^2<=1. Use a tangent of its upper hemisphere.
        I u=arc_choice(x,0,1),v=arc_choice(z,0,1);
        I g2=1-square(u)-square(v);
        if(g2.l>unit/200){
            I g=root(g2);
            ArcBound j=joint(x,g.mid(),0);
            I b=j.b/g;
            offer({(j.slope+b*v).lo(),(j.a-b*u).hi(),0,b.hi()});
        }
    }
    return best;
}

struct ArcPrices{
    Data& d;
    const Vec& hint;
    const Star& star;
    // At p the two old sides, the side following each, and a possible
    // gap. Indices 0 and 1 are the two old sides, 2 and 3 their
    // respective neighbours. Test at least four sides.
    void pair(int i,int j,int a,int b,bool exercise=false){
        int S=all^bit(i)^bit(j);
        const Mat& M=res[S].C;
        I gap=fracI(10000-energy_limit,10000).lo();
        Vec u=matvec(M,hint,S);
        EACH(k,S)u[k]=u[k].lo();
        I norm=gap+dotI(u,matvec(G,u,S),S);
        if(norm.l<unit/1000000||norm.h>4*unit)return;
        I den=root(norm).hi();
        double z=(gap+dotI(u,hint,S)).mid()/den.mid();
        if(z<.01||z>1.2)return;
        ++arcs_tested;
        int ids[]={j,i,a,b};
        Vec beta[4]{},clear[4]{};
        I scale[4]{};
        Form height[4]{};
        double x[4]{};
        for(int k=0;k<4;++k){
            int h=ids[k];
            EACH(t,S)beta[k][t]=star.angles[h][t];
            clear[k]=matvec(M,beta[k],S);
            I cost=square(star.z[h])-dotI(clear[k],beta[k],S);
            if(cost.l<unit/500000)return;
            scale[k]=root(cost);
            height[k]=(I(1)/scale[k])*Form{star.s[h],star.v[h]-clear[k]};
            x[k]=clamp(height[k].eval(hint).hi().mid(),0.,1.);
        }
        // The old corner uses sides 0,1. Its two neighbours use 0,2
        // and 1,3. A single closing corner uses 2,3.
        auto cosine=[&](int k,int h){
            return pos(star.angles[ids[k]][ids[h]]+dotI(clear[k],beta[h],S))/(scale[k]*scale[h]);
        };
        I old=cosine(0,1),left=cosine(0,2),right=cosine(1,3),last=cosine(2,3);
        // If even the exact values at the suggested heights look too
        // small, we may skip this optional separating inequality.
        if(!exercise&&around<=2){
            auto angle=[&](int k,int h,I c){
                double K=c.lo().mid(),p=x[k],q=x[h];
                double A=(p*q-K*z*z)/sqrt((z*z+p*p)*(z*z+q*q));
                return acos(clamp(A,-1.,1.));
            };
            double used=angle(0,1,old)+angle(0,2,left)+angle(1,3,right);
            if(last.l>=unit){
                for(int k:{2,3}){
                    double g=sqrt(max(0.,1-z*z-x[k]*x[k]));
                    used+=atan2(z,x[k]*g);
                }
            }else if(last.h<unit)used+=angle(2,3,last);
            else used+=2*atan(z);
            if(used<6.26)return;
        }
        I Q=-(2*bound_pi()).hi();
        Form rhs{};
        auto add=[&](int k,int h,I c){
            int count=k<0?0:h<0?1:2;
            ArcBound m=one_arc(c,z,k<0?0:x[k],h<0?0:x[h],count);
            Q+=m.slope;
            rhs.h+=m.intercept;
            if(k>=0)rhs=rhs+m.a*height[k];
            if(h>=0)rhs=rhs+m.b*height[h];
        };
        add(0,1,old);add(0,2,left);add(1,3,right);
        if(last.l>=unit){add(2,-1,0);add(3,-1,0);}
        else if(last.h<unit)add(2,3,last);
        else add(-1,-1,0);
        if(Q.l<=0)return;
        Form bound=den*rhs+Form{0,Q.lo()*u};
        if(exercise||bound.eval(hint).h<(Q.lo()*gap).l){
            bound.at_least(d,Q.lo()*gap);
            ++arcs_priced;
        }
    }
};
inline bool arc_rows(Data& d,const vector<Wall>& ws,bool exercise=false){
    CostMeter clocked(CostMeter::angles);
    if(!around&&!exercise)return false;
    Star r(ws);
    int rounds=exercise?1:min(around,3);
    while(rounds-->0){
        Vec hint{};
        if(d.exclude(&hint))return true;
        int before=d.size();
        ArcPrices rows{d,hint,r};
        for(int a=0;a<int(ws.size());++a)for(int b=0;b<a;++b){
            EACH(i,ws[a].mask)EACH(j,ws[b].mask)
                rows.pair(i,j,n+a,n+b,exercise);
        }
        if(d.impossible)return true;
        if(before==d.size())return false;
    }
    return d.exclude();
}
