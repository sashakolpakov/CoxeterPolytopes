#pragma once
// Keep a single value of a dotted opening on two incident contact
// intervals. Bound both neighbours conditionally before comparing them.
inline int fan_steps=0,contact_grid=0;
inline long long grid_pairs=0,grid_stars=0;
inline long long grid_calls=0,grid_drops=0,grid_changes=0,grid_trims=0;
inline long long fan_groups=0,fan_tests=0,fan_cuts=0,fan_drops=0;
struct OpeningFan{
    struct Pair{
        I base,u,v,w;
        I low;
        I high=-1; // negative means no finite upper bound in use
    };
    int m=0;
    array<int,N> id{};
    Vec D{},k{},y{};
    Pair edge[N][N]{};
    bool finite=false;
    void load(const vector<Wall>& ws){
        for(int a=0;a<int(ws.size());++a){
            auto& f=ws[a];
            if(!f.p->dotted||C[f.anchor][f.anchor].h>192*unit)continue;
            id[m]=a;D[m]=C[f.anchor][f.anchor];k[m]=pos(1-f.p->q);y[m]=f.y;
            ++m;
        }
    }
    void connect(int i,int j,const Wall& a,const Wall& b,I lo,I hi){
        const auto& r=*a.p;const auto& s=*b.p;
        I u=r.residual[b.anchor],v=s.residual[a.anchor];
        I w=dotI(r.residual,s.b)-s.rho*u;
        I c=C[a.anchor][b.anchor];
        edge[i][j]={c,u,v,w,lo,hi};edge[j][i]={c,v,u,w,lo,hi};
        finite|=hi.l>=0;
    }
    bool prepare(const vector<Wall>& ws){
        for(int i=0;i<m;++i)for(int j=0;j<i;++j){
            const auto& a=ws[id[i]];const auto& b=ws[id[j]];
            I h=contact(a,b),z=a.z*b.z;
            if(h.h<0)return false;
            int first=max(separate_support(a,b)?3:2,lower_label[a.anchor][b.anchor]);
            I lo=cosines[first].lo(),hi=-1;
            int top=upper_label[a.anchor][b.anchor];
            if(top)hi=cosines[top].hi();
            if(z.l>0&&h.h<16*i128(z.l)){
                I g=pos(h)/z;
                if(g.l>lo.l)lo=g.lo();
                if(hi.l<0||g.h<hi.h)hi=g.hi();
                for(int a0=first;a0<=cutoff;++a0){
                    if(cosines[a0].h<lo.l&&cosines[a0+1].l>lo.l){lo=cosines[a0+1].lo();break;}
                    if(cosines[a0+1].l>hi.h){
                        if(hi.h>cosines[a0].h)hi=cosines[a0].hi();
                        break;
                    }
                }
            }
            if(hi.l>=0&&hi.h<lo.l)return false;
            connect(i,j,a,b,lo,hi);
        }
        return true;
    }
    I time2(int i,I x)const{return pos(D[i]-k[i]*square(x));}
    // High side for x forces upper bounds for the other openings by
    // acuteness. Low side for x uses any available finite contact ceilings.
    bool possible(int i,I x,bool high)const{
        ++fan_tests;
        Vec t=y;I s=time2(i,x);int changed=0;
        for(int j=0;j<m;++j)if(j!=i){
            const auto& e=edge[i][j];
            if(!high&&e.high.l<0)continue;
            I g=high?e.low:e.high;
            I P=e.base+e.u*x,L=pos(e.v+(e.w+g)*x);
            I A=s*k[j]+square(L),B=P*L,C0=s*D[j]-square(P);
            // Scale the quadratic coefficients together before forming
            // the discriminant. The unit root cap preserves all y in [0,1].
            i64 q=max({A.h,B.h,C0.h})>1024*unit?
                positive_root(A/64,B/64,C0/64,high):positive_root(A,B,C0,high);
            if(high){
                if(C0.h<0||q<t[j].l)return false;
                if(q<t[j].h){t[j].h=q;changed|=bit(j);}
            }else{
                if(q>t[j].h)return false;
                if(q>t[j].l){t[j].l=q;changed|=bit(j);}
            }
        }
        if(!changed)return true;
        for(int j=0;j<m;++j)if(i!=j)for(int h=0;h<j;++h)if(h!=i){
            if(!(changed&(bit(j)|bit(h))))continue;
            const auto& e=edge[j][h];
            if(high&&e.high.l<0)continue;
            I g=high?e.high:e.low;
            I p=pos(e.base+e.u*t[j]+e.v*t[h]+(e.w+g)*t[j]*t[h]);
            I l=time2(j,t[j])*time2(h,t[h]);
            if(high?l.l>square(p).h:l.h<square(p).l)return false;
        }
        return true;
    }
    // Divide the SAME disjoint parameters before taking a contact on
    // each edge. Eliminate pairs of intervals with no common third
    // parameter. Every deletion tests the enclosing intervals directly.
    bool path_grid(int count,int passes,bool spectrum_test=true,Data* rows=nullptr,const vector<Wall>* members=nullptr){
        if(m<3||count<2||count>16)return true;
        int free=0;
        for(int i=0;i<m;++i)free+=y[i].h-y[i].l>unit/1024;
        if(free<3)return true;
        ++grid_calls;
        I x[N][17],s[N][17];
        int length[N]{},domain[N]{},link[N][N][16]{};
        for(int i=0;i<m;++i){
            length[i]=y[i].h-y[i].l<=unit/1024?1:count;
            domain[i]=bit(length[i])-1;
            for(int k=0;k<=length[i];++k){
                x[i][k]=I::exact(y[i].l+i64(i128(k)*(y[i].h-y[i].l)/length[i]));
                s[i][k]=root(time2(i,x[i][k]));
            }
        }
        for(int i=0;i<m;++i)for(int j=0;j<i;++j){
            const auto& e=edge[i][j];
            I h[17][17];
            for(int a=0;a<=length[i];++a){
                I A=x[i][a],q=e.base+e.u*A,t=e.v+e.w*A;
                for(int b=0;b<=length[j];++b)
                    h[a][b]=s[i][a]*s[j][b]-q-t*x[j][b];
            }
            for(int a=0;a<length[i];++a)for(int b=0;b<length[j];++b){
                i64 lo=max<i64>(0,h[a+1][b+1].l),hi=h[a][b].h;
                if(lo>hi)continue;
                I z=I::raw((x[i][a]*x[j][b]).l,(x[i][a+1]*x[j][b+1]).h);
                if(hi<(z*e.low).l||(e.high.h>=0&&lo>(z*e.high).h))continue;
                I interval=I::raw(lo,hi);
                if(spectrum_test&&!spectrum(interval,z))continue;
                if(spectrum_test&&fold&&lift_depth>=3&&members){
                    int p=(*members)[id[i]].kinds,q=(*members)[id[j]].kinds;
                    if(!compatible_lifts(p,q,interval,z))continue;
                }
                link[i][j][a]|=bit(b);link[j][i][b]|=bit(a);
            }
        }
        for(int round=0;round<passes;++round){
            bool change=false;
            for(int i=0;i<m;++i)for(int j=0;j<i;++j){
                int used=0,live=0;
                EACH(a,domain[i]){
                    int& prev=link[i][j][a];
                    int good=prev&domain[j];
                    for(int k=0;k<m&&good;++k)if(k!=i&&k!=j){
                        int possible=0;
                        EACH(c,link[i][k][a]&domain[k])possible|=link[k][j][c];
                        good&=possible;
                    }
                    if(prev!=good){
                        EACH(b,prev&~good)link[j][i][b]&=~bit(a);
                        prev=good;change=true;++grid_changes;
                    }
                    if(good){used|=good;live|=bit(a);}
                }
                if(!used||!live){++grid_drops;return false;}
                if(used!=domain[j]||live!=domain[i]){
                    domain[j]=used;domain[i]=live;change=true;
                }
            }
            if(!change)break;
        }
        if(rows&&members){
            // Three valid signed price directions per entry. The first
            // uses just the step, the second the new wall, and the last
            // the upper bound from nonnegative height.
            struct Bounds{Vec v;I lower[16];i64 best;};
            Bounds offer[N][3]{};
            for(int i=0;i<m;++i){
                const Wall& w=(*members)[id[i]];
                int a=w.anchor;
                I H=unit_cap()?fracI(height_per_mille,1000):root(fracI(energy_limit,10000));
                if(fold&&w.kinds==1)H=original_height();
                I r=roots[a];
                offer[i][0].v=U[a];
                offer[i][1].v=U[a]+(y[i].hi()/r)*w.p->residual;
                offer[i][2].v=-U[a]-(y[i].lo()/r)*w.p->residual;
                for(auto& b:offer[i])b.best=2*unit;
                EACH(j,domain[i]){
                    I Y=x[i][j+1];
                    I gap=pos(1-x[i][j]*w.p->rho.lo());
                    I cap=H;
                    if(gap.h>=x[i][j].l&&gap.h>0){
                        I u=(x[i][j]/gap.hi()).lo();
                        I b=root(pos(1-square(u)));
                        cap=I::exact(min(H.h,b.h));
                    }
                    I step=(s[i][j+1]/(r+root(k[i])*Y)).lo();
                    I low=((s[i][j+1]-Y*cap)/r).lo();
                    I high=-(s[i][j]/r).hi();
                    offer[i][0].lower[j]=w.p->q.zero()&&low.l>step.l?low:step;
                    offer[i][1].lower[j]=low.l>step.l?low:step;
                    offer[i][2].lower[j]=high;
                    for(auto& b:offer[i])b.best=min(b.best,b.lower[j].l);
                }
            }
            for(int i=0;i<m;++i)if(countbits(domain[i])>1){
                for(int h=0;h<3;++h){
                    if(h==1&&(*members)[id[i]].p->q.zero())continue;
                    auto& a=offer[i][h];
                    int last=first(domain[i]);
                    EACH(q,domain[i])if(a.lower[q].l<a.lower[last].l)last=q;
                    Vec star=a.v;
                    int size=0;
                    i64 total[16]{},minimum=a.best;
                    EACH(q,domain[i])total[q]=a.lower[q].l;
                    for(int j=0;j<m;++j)if(j!=i&&countbits(domain[j])>1){
                        if(h==1&&(*members)[id[j]].p->q.zero())continue;
                        auto& b=offer[j][h];
                        i64 gain=2*unit;
                        EACH(k,link[i][j][last]&domain[j])gain=min(gain,b.lower[k].l);
                        if(gain<=b.best+8)continue;
                        i64 pair=4*unit,term[16]{};
                        bool live=true;
                        EACH(q,domain[i]){
                            int mask=link[i][j][q]&domain[j];
                            if(!mask){live=false;break;}
                            i64 low=2*unit;
                            EACH(k,mask)low=min(low,b.lower[k].l);
                            term[q]=low;
                            pair=min(pair,a.lower[q].l+low);
                        }
                        if(!live)continue;
                        if(pair>a.best+b.best+8&&j<i){
                            rows->add(a.v+b.v,I::exact(pair));++grid_pairs;
                        }
                        star=star+b.v;minimum+=b.best;
                        EACH(q,domain[i])total[q]+=term[q];
                        ++size;
                    }
                    if(size>=2){
                        i64 common=32*unit;
                        EACH(q,domain[i])common=min(common,total[q]);
                        if(common>minimum+8){rows->add(star,I::exact(common));++grid_stars;}
                    }
                }
            }
        }
        for(int i=0;i<m;++i){
            int a=first(domain[i]),b=bit_width(unsigned(domain[i]));
            if(a||b<length[i]){
                y[i]=I::raw(x[i][a].l,x[i][b].h);
                ++grid_trims;
            }
        }
        return true;
    }
    bool trim(){
        ++fan_groups;
        for(int i=0;i<m;++i)if(y[i].h-y[i].l>=unit/50000){
            for(bool high:{true,false}){
                i64 l=y[i].l,h=y[i].h;
                if(possible(i,high?y[i].hi():y[i].lo(),high))continue;
                if(!possible(i,y[i],high))return false;
                for(int step=0;step<fan_steps&&h-l>1;++step){
                    i64 a=(l+h)/2;
                    I part=high?I::raw(a,y[i].h):I::raw(y[i].l,a);
                    if(possible(i,part,high)==high)l=a;else h=a;
                }
                if(high&&h<y[i].h){y[i].h=h;++fan_cuts;}
                if(!high&&l>y[i].l){y[i].l=l;++fan_cuts;}
            }
        }
        return true;
    }
};
inline void grid_rows(Data& d,const vector<Wall>& ws){
    if(contact_grid<8||ws.size()<3)return;
    OpeningFan f;f.load(ws);
    if(f.m<3)return;
    if(!f.prepare(ws)||(f.finite&&!f.path_grid(contact_grid,3,true,&d,&ws)))d.impossible=true;
}
inline bool fan_contract(vector<Wall>& ws){
    if(!fan_steps||ws.size()<3)return true;
    int free=0;
    for(auto& w:ws){if(!w.possible)return false;free+=w.p->dotted;}
    if(free<3)return true;
    OpeningFan f;f.load(ws);
    if(f.m<3)return true;
    if(!f.prepare(ws)){++fan_drops;return false;}
    if(!f.finite)return true;
    if(contact_grid&&!f.path_grid(contact_grid,3)){++fan_drops;return false;}
    if(!f.trim()){++fan_drops;return false;}
    for(int j=0;j<f.m;++j){
        Wall& w=ws[f.id[j]];
        if(w.y.l!=f.y[j].l||w.y.h!=f.y[j].h){
            w=Wall(*w.p,f.y[j]);if(!w.possible){++fan_drops;return false;}
        }
    }
    return true;
}
