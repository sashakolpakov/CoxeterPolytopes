#pragma once
// Select additional vertices by full positive-definite Gram tests.
// The fixed directions affect the order of comparisons only. Every
// actual replacement remains in the disjunction on the chosen edge.
inline long long cr13_trials=0,cr13_complete=0,cr13_hits=0,cr13_groups=0,cr13_rows=0;
inline long long cr13_samples=0,cr13_passed=0;
inline long long ce15_asked=0,ce15_done=0;
inline bool try_other_directions(const Data& d,const vector<Wall>& ws,int depth){
    if(n!=9||fold||!unit_cap()||flag_tail||!ray_clip||!ray_terms||stop_now()||
       ws.size()>N||d.size()>20000||(family!='D'&&family!='E'))return false;
    if(depth<4||depth%3!=1)return false;
    bool good=ct_recent*5>ct_prior&&ct_recent>4;
    if(good&&boxes%179)return false;
    if(!good&&boxes>150&&boxes%(depth<13?47:19))return false;
    Vec hint{};
    if(d.exclude(&hint))return true;
    ++cr13_samples;
    if(!test_next_turn(d,ws,hint,-1,depth<13?124:242))return false;
    ++cr13_passed;return true;
}
inline bool corner_exits(Data& d,const vector<Wall>& ws,bool control){
    if(!control&&(n!=9||fold||!unit_cap()||flag_tail||!ray_clip||!ray_terms||
       (family!='D'&&family!='E')||stop_now()||cutoff<7||d.size()>13500||
       ws.size()<2||ws.size()>5))return false;
    int prec=all,high=0;
    for(int j=0;j<int(ws.size());++j){
        auto& w=ws[j];
        if(w.z.l>unit/64&&w.z.h-w.z.l<=unit/750&&w.s.h-w.s.l<=unit/600)
            prec|=bit(n+j);
        if(!w.p->dotted)++high;
    }
    if(!control){
        if(!high||countbits(prec)<n+2)return false;
        if(ws.size()>3&&nodes>120&&nodes%(ws.size()>4?23:6))return false;
        if(ws.size()==3&&nodes>550&&nodes%5)return false;
    }
    Star star(ws);
    Index ids{};AXIS(i)ids[i]=i;
    KnownCorners graph(star,ids,44);
    AcrossCorners peers;
    for(auto& v:graph.vertices)if(!(v.mask&~prec))peers.add_frame(star,v.ids);
    if(peers.frames.size()<3)return false;
    int count=int(peers.frames.size());
    for(auto& v:graph.vertices)if((v.mask&~prec)&&peers.frames.size()<16)peers.add_frame(star,v.ids);
    Vec hint{},X{},f{};
    if(d.exclude(&hint,nullptr,&X,nullptr,&f))return true;
    struct Visit{double score;int k,i;};
    vector<Visit> visits;
    for(int k=0;k<count;++k){
        const Shift& q=peers.frames[k].q;
        if(countbits(peers.frames[k].support&~all)<2||q.time.h>24*unit)continue;
        Vec u{};
        AXIS(i){
            int a=q.ids[i];
            u[i]=(star.s[a]-dotI(star.v[a],hint))/star.z[a];
        }
        double H=((1+dotI(q.mult,u))/q.time).mid();
        AXIS(i){
            double best=0;
            bool known=false;
            for(auto& e:q.ext){
                I A=e.v[i]/q.length[i];
                if(e.s.l<=0||A.h>=e.s.l){known=true;break;}
                best=max(best,A.mid()/e.s.mid());
            }
            if(known)continue;
            double Y=dotI(q.UU[i],u).mid();
            double score=H-Y*best-sqrt(max(0.,1.-best*best))+.6*(H*best-Y);
            if(q.ids[i]<n)score+=.12;
            if(isfinite(score))visits.push_back({score,k,i});
        }
    }
    if(visits.empty())return false;
    // At a rigid set of simultaneous replacements try every
    // direction, including moves away from the incoming face.
    if(control||(ws.size()<=4&&countbits(prec)==n+int(ws.size())&&
         (nodes<=160||ce15_asked<300))){
        int cap=control?3:52;
        for(auto [value,k,i]:visits){
            if(--cap<0||stop_now())break;
            auto& q=peers.frames[k].q;
            TurnPrice trial(q,i);
            ++ce15_asked;
            ct_stop=ct_nodes+(ws.size()<=3?2700:800);
            if(trial.blocks(d,hint,1)){
                ++ce15_done;return true;
            }
        }
    }
    sort(visits.begin(),visits.end(),[](auto a,auto b){return a.score>b.score;});
    int tried=0;
    ++cr13_groups;
    for(auto [value,k,i]:visits){
        if(++tried>(ws.size()<=3?9:3)||d.size()>14900||stop_now())break;
        auto& q=peers.frames[k].q;
        TurnPrice step(q,i);
        TurnEnvelope family(step);
        Data common;++cr13_trials;
        bool ok=family.apply(common,d,hint,unit_cap(),4,590,false,&peers);
        if(!family.complete)continue;
        ++cr13_complete;
        if(ok){
            d.append(common);
            cr13_rows+=common.size();
            if(d.exclude(&hint,nullptr,&X,nullptr,&f)){++cr13_hits;return true;}
        }
        if(family.bands.size()>6)continue;
        JointReturns back(step);
        if(back.prune(family,d,hint,ws.size()<=3?9:4,ws.size()<=3?23:5)){
            ++cr13_hits;return true;
        }
        ReturnSupport result;
        int before=d.size();
        if(result.project(d,hint,X,f,family)){
            ++cr13_hits;return true;
        }
        cr13_rows+=d.size()-before;
        if(cr13_complete<8){
            cout<<"Joint family axis "<<q.ids[i]+1<<" band count "<<result.live
                <<" known "<<ws.size()<<" vertex "<<peers.frames[k].support;
            for(auto& b:family.bands){
                cout<<" ["<<b.z;AXIS(l)if(b.beta[l].h)cout<<","<<q.ids[l]+1<<"="<<b.beta[l];
                cout<<"]";
            }
            cout<<endl;
        }
    }
    return false;
}
