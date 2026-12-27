// Any two high bonds can make a common orthogonal face whose boundary
// has few possible next contacts. Choose a vertex using those bonds.
// The choice and the budgets affect work only. No such face is assumed.
inline bool compare_crossings(Data& d,const vector<Wall>& ws,int depth){
    if(!ray_clip||!ray_terms||n<9||n>10||fold||flag_tail||!unit_cap()||
       cutoff<7||ws.size()<2||ws.size()>N||d.size()>22500)return false;
    int high=0;
    for(auto& w:ws)if(!w.p->dotted)
        EACH(j,w.p->contact)high+=w.p->m[j]>=6;
    if(!high)return false;
    if(high==1){
        if(!side||ws.size()>5||ws.size()<2||depth>=0)return false;
        int count=0;
        for(auto& w:ws)count+=w.z.h-w.z.l>unit/5000;
        if(count||(ws.size()>3&&nodes>2400))return false;
    }
    if(depth>0&&depth%7!=0)return false;
    ++cs8_start;
    Star star(ws);
    Index first{};AXIS(i)first[i]=i;
    KnownCorners graph_at(star,first,68);
    if(graph_at.vertices.empty())return false;
    AcrossCorners peers;
    int fixed=all;
    for(int k=n;k<star.total;++k)if(star.z[k].l>=unit/32&&
        star.z[k].h-star.z[k].l<=unit/100000)fixed|=bit(k);
    for(int sweep=0;sweep<2;++sweep)for(auto& vertex:graph_at.vertices){
        if(bool(vertex.mask&~fixed)!=bool(sweep))continue;
        if(peers.frames.size()>=36)break;
        peers.add_frame(star,vertex.ids);
    }
    for(auto& f:peers.frames){
        EACH(i,f.support){
            if(graph_at.closed(bit(i))){
                peers.closed.push_back(bit(i));continue;
            }
            EACH(j,f.support&(bit(i)-1))if(graph_at.closed(bit(i)|bit(j)))
                peers.closed.push_back(bit(i)|bit(j));
        }
    }
    sort(peers.closed.begin(),peers.closed.end());
    peers.closed.erase(unique(peers.closed.begin(),peers.closed.end()),peers.closed.end());
    struct Ask {int score,v,i;};
    vector<Ask> todo;
    for(int v=0;v<int(peers.frames.size());++v){
        const auto& r=peers.frames[v];
        const Shift& q=r.q;
        int taken=0,original=0;
        AXIS(i){
            int l=q.ids[i];if(l<n)original|=bit(l);
            for(int j=0;j<i;++j)if((-q.B[i][j]).l>cosines[5].h)taken|=bit(i)|bit(j);
        }
        if(countbits(taken)<(high==1?2:4))continue;
        EACH(i,all&~taken){
            bool offered=true;
            for(auto& e:q.ext)if((e.v[i]/q.length[i]).h>=e.s.l||e.s.l<=0){
                offered=false;break;
            }
            if(!offered)continue;
            int a=q.ids[i];
            if(high==1&&(a>=n||graph[a]))continue;
            int score=(r.support&~fixed?0:100)+(a<n&&(graph[a]&~original)?20:0);
            score+=5*countbits(taken)-countbits(r.support&~all);
            todo.push_back({score,v,i});
        }
    }
    if(todo.empty())return false;
    sort(todo.begin(),todo.end(),[](Ask x,Ask y){return x.score>y.score;});
    Vec point{};if(d.exclude(&point))return true;
    int used=0;
    for(auto [weight,v,i]:todo){
        if(++used>(high>=2&&ws.size()<4?2:1)||d.size()>22000||stop_now())break;
        const Shift& q=peers.frames[v].q;
        TurnPrice step(q,i);
        Data add;
        TurnEnvelope table(step);
        ++cs8_focus;
        bool ok=table.apply(add,d,point,true,5,960,false,&peers);
        if(!table.complete)continue;
        ++cs8_pass;
        if(ok){
            d.append(add);
            if(d.exclude(&point)){++cs8_hit;return true;}
        }
        if(cs8_pass<=6){
            cout<<"Shared return "<<i+1<<" vertices "<<peers.frames.size()<<" rows "<<add.size()
                <<" choices "<<table.bands.size()<<" leaving "<<q.ids[i]+1;
            for(auto& b:table.bands){
                cout<<" ["<<b.z;
                AXIS(j)if(b.beta[j].h)cout<<","<<q.ids[j]+1<<"="<<b.beta[j];
                cout<<"]";
            }
            cout<<endl;
        }
    }
    return false;
}
