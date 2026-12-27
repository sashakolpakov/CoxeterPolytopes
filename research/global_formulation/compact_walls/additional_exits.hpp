#pragma once
// At these vertices order the missing directions by the trial gap.
// The ordering has no mathematical force. Keep every incomplete
// disjunction and allow the old partial-star test to continue.
inline long long ax12_calls=0,ax12_trials=0,ax12_full=0,ax12_price=0,ax12_exact=0,ax12_missing=0;
inline long long ax12_hits[N][N]{};
inline bool compare_returns(Data& d,const vector<Wall>& ws){
    if(!ray_clip||!ray_terms||flag_tail||cutoff<7||d.size()>14600||stop_now())return false;
    bool projected=marked_fork();
    if(!projected&&(n!=9||fold||!unit_cap()||!((family=='D'&&!side)||(family=='E'&&side==1))))return false;
    if(ws.size()<2||ws.size()>6)return false;
    int ties=0,fixed=0,axes=0;
    for(auto& w:ws){
        axes|=w.mask;
        if(!w.p->dotted)++ties;
        if(w.z.h-w.z.l<=unit/10000)++fixed;
    }
    if(!projected&&!(axes&1))return false;
    if(!projected&&ws.size()>=5&&nodes>=100&&nodes%(fixed>=3?4:8))return false;
    if(!projected&&ws.size()==4&&nodes>=200&&nodes%(fixed>=2?2:5))return false;
    if(!projected&&ws.size()>=3&&!fixed&&nodes>=130&&nodes%9)return false;
    if(projected&&nodes>350&&ws.size()>3&&nodes%5)return false;
    Vec hint{},X{},f{};
    if(d.exclude(&hint,nullptr,&X,nullptr,&f))return true;
    ++ax12_calls;
    Star star(ws);Index ids{};AXIS(k)ids[k]=k;
    struct Trial{double score;int a,k,i;};
    vector<Trial> trials;
    for(int k=0;k<int(ws.size());++k){
        if(ws[k].z.l<unit/64)continue;
        EACH(a,ws[k].mask){
            ids[a]=n+k;
            Shift q(star,ids);
            ids[a]=a;
            if(!q.valid||q.time.h>20*unit)continue;
            Vec u{};
            AXIS(h){
                int w=q.ids[h];
                u[h]=(star.s[w]-dotI(star.v[w],hint))/star.z[w];
            }
            double H=((1+dotI(q.mult,u))/q.time).mid();
            AXIS(i)if(i!=a){
                bool possible=true;
                double bound=0.;
                for(auto& e:q.ext){
                    I A=e.v[i]/q.length[i];
                    if(A.h>=e.s.l||e.s.l<=0){possible=false;break;}
                    bound=max(bound,A.mid()/e.s.mid());
                }
                if(!possible)continue;
                double Y=dotI(q.UU[i],u).mid();
                double v=H-bound*Y-sqrt(max(0.,1.-bound*bound));
                if(ws[k].z.h-ws[k].z.l<=unit/30000)v+=.14;
                if(!ws[k].p->dotted)v+=.08;
                if(ax12_hits[a][i])v+=.5;
                if(projected){
                    if(family=='B'&&((a==4&&i==3)||(a==2&&i==0)))v+=.3;
                    if(family=='F'&&((a==0&&(i==3||i==1))||(a==4&&i==3)))v+=.15;
                }else if(family=='E'){
                    if((a==1&&i==3)||(a==0&&(i==8||i==6))||(a==4&&i==5))v+=.18;
                }else if(!ties&&a==2&&i==0)v+=.25;
                if(isfinite(v))trials.push_back({v,a,k,i});
            }
        }
    }
    sort(trials.begin(),trials.end(),[](auto a,auto b){return a.score>b.score;});
    int cap=ws.size()==2?12:ws.size()==3?8:ws.size()==4?5:2;
    if(!fixed&&nodes>=130)cap=2;
    bool inspect=(ax12_calls<35||ws.size()<=3)&&fixed;
    for(auto [cost,a,k,i]:trials){
        if(stop_now()||cap--<=0||d.size()>16500)break;
        ids[a]=n+k;
        Shift q(star,ids);
        ids[a]=a;
        if(!q.valid)continue;
        if(q.released>=0&&chord)q.edge=EndChord(q.rho,q.tangent,X[q.released]);
        TurnPrice step(q,i);
        TurnEnvelope choices(step);
        Data add;++ax12_trials;
        bool keep=choices.apply(add,d,hint,unit_cap(),inspect?5:3,inspect?680:260);
        if(!choices.complete)continue;
        ++ax12_full;
        auto closed=[&](){
            ++ax12_hits[a][i];++ax12_price;
            if(!ct_recent||ct_prior>25*ct_recent){ct_from=a;ct_axis=i;}
            return true;
        };
        if(keep){
            d.append(add);
            if(d.exclude(&hint,nullptr,&X,nullptr,&f))return closed();
        }
        if(choices.bands.size()>6)continue;
        int count=0;
        for(auto& band:choices.bands)
            count+=band.z.l>=unit/64&&band.z.h-band.z.l<=unit/32;
        if(count||inspect){
            ++ax12_exact;
            JointReturns j(step);
            if(j.prune(choices,d,hint,inspect?7:3,inspect?14:0)){
                ++ax12_missing;return closed();
            }
        }
        if(choices.bands.size()>3&&ws.size()>=4)continue;
        ReturnSupport result;
        if(result.project(d,hint,X,f,choices))return closed();
    }
    return false;
}
