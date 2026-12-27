#pragma once
// Project three closing walls off the same set of old walls. The
// adjugate handles small determinants without deciding their signs.
inline int triples=0;
inline long long triple_tested=0,triple_cuts=0;
struct Third{
    Data& d;
    const Vec& hint;
    const Wall* walls[3];
    I links[3];
    Third(Data& d,const Vec& point,const Wall& a,const Wall& b,const Wall& c):
         d(d),hint(point),walls{&a,&b,&c},links{pos(contact(b,c)),pos(contact(c,a)),pos(contact(a,b))}{}
    void test(int S){
        I t[3],h[3],s[3],cof[3][3];
        Vec v[3];
        for(int k=0;k<3;++k){
            auto& w=*walls[k];
            s[k]=w.s;
            auto p=w.project(S);t[k]=p.sigma;v[k]=p.v;
            if(t[k].l<=0&&triples<4)return;
        }
        for(int k=0;k<3;++k){
            int i=(k+1)%3,j=(k+2)%3;
            auto& a=*walls[i];auto& b=*walls[j];
            h[k]=pos(links[k]+dotI(a.beta,b.v-v[j],S&a.p->contact));
            if(h[k].h>4*unit)return;
            cof[k][k]=t[i]*t[j]-square(h[k]);
        }
        ++triple_tested;
        for(int k=0;k<3;++k){
            int i=(k+1)%3,j=(k+2)%3;
            cof[i][j]=cof[j][i]=h[k]*t[k]+h[i]*h[j];
        }
        I det=t[0]*cof[0][0]-h[1]*cof[0][2]-h[2]*cof[0][1];
        auto offer=[&](int source){
            I q[3]{},cost=0;
            for(int i=0;i<3;++i){
                if(source<0){
                    for(int j=0;j<3;++j)q[i]+=cof[i][j]*s[j];
                    cost+=q[i]*s[i];
                }else q[i]=cof[i][source];
                if(q[i].l<0)return;
            }
            if(source>=0){
                if(q[source].l<=0)return;
                cost=q[source];
            }
            if(cost.h<=0)return;
            I rhs=root(pos(absI(det)*cost));
            if(det.l>0){
                if(source<0)rhs=root(det.hi()*(det.hi()+cost.hi()))-det.hi();
                else rhs=root(pos(det*cost*fracI(energy_limit,10000)));
            }
            // All three cleared F-values are positive. Lower weights
            // weaken the inequality and remove a source of cancellation.
            I time=0;Vec u{};
            for(int i=0;i<3;++i){
                time+=q[i].lo()*s[i];u=u+q[i].lo()*v[i];
            }
            if((time-dotI(u,hint)).h<rhs.l)return;
            d.add(u,time-rhs);++triple_cuts;
        };
        offer(-1);
        if(triples>=2)for(int j=0;j<3;++j)offer(j);
    }
    void run(){
        EACH(i,walls[0]->mask)EACH(j,walls[1]->mask)EACH(k,walls[2]->mask)
            test(all^bit(i)^bit(j)^bit(k));
        if(triples>=3)test(0);
        if(triples>=4){
            int touched=walls[0]->p->contact|walls[1]->p->contact|walls[2]->p->contact;
            for(int S=1;S<=all;++S){
                if(!(S&touched)||(triples==4&&countbits(S)>3))continue;
                bool used=true;
                for(int part:res[S].parts)if(!(part&touched)){used=false;break;}
                if(used)test(S);
            }
        }
    }
};
inline bool triple_rows(Data& d,const vector<Wall>& ws){
    CostMeter clocked(CostMeter::three);
    if(!triples||ws.size()<3)return false;
    Vec point{};
    if(d.exclude(&point))return true;
    int count=d.size();
    for(int i=2;i<int(ws.size());++i)for(int j=1;j<i;++j)for(int k=0;k<j;++k)
        Third(d,point,ws[i],ws[j],ws[k]).run();
    return d.size()>count&&d.exclude();
}
