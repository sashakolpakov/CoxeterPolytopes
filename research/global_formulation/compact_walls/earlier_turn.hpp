#pragma once
// A comparison may involve only two uncertain old edges. Subdivide
// their parameters while all other walls remain in the parent LP.
// No subdivision or price is transferred to another assignment.
inline long long ve14_tried=0,ve14_clips=0,ve14_whole=0,ve14_refine=0,ve14_parts=0;
inline long long ve14_used[N][N]{},ve14_halt[N][N]{};
struct EarlierTurn{
    int a,i;
    bool test(const vector<Wall>& ws,const Data& d,int levels)const{
        int entry=-1,pivot=-1;
        i64 width=0;
        for(int k=0;k<int(ws.size());++k){
            auto& w=ws[k];
            if(w.mask&bit(a))entry=k;
            if(!levels||!(w.mask&(bit(a)|bit(i)))||!w.p->dotted)continue;
            i64 size=w.y.h-w.y.l;
            if(size<unit/8192)continue;
            if(w.mask&bit(a))size*=2;
            if(size>width){pivot=k;width=size;}
        }
        if(entry<0||d.size()>23500||stop_now())return false;
        {
            Vec point{},X{};
            if(d.exclude(&point,nullptr,&X))return true;
            Star star(ws);
            Index ids{};AXIS(k)ids[k]=k;
            ids[a]=n+entry;
            Shift q(star,ids);
            if(q.valid){
                if(q.released>=0&&chord)q.edge=EndChord(q.rho,q.tangent,X[q.released]);
                ct_stop=ct_nodes+158;
                ++ve14_tried;
                if(TurnPrice(q,i).blocks(d,point,0))return true;
            }
        }
        if(pivot<0||stop_now())return false;
        auto& w=ws[pivot];
        i64 mid=(w.y.h+w.y.l)/2;
        ++ve14_parts;
        for(I y:{I::raw(mid,w.y.h),I::raw(w.y.l,mid)}){
            vector<Wall> branch=ws;
            branch[pivot]=Wall(*w.p,y);
            if(!branch[pivot].possible||!contract(branch))continue;
            Data local=d;
            // Each new row is confined to this child.
            for(int k=0;k<int(ws.size());++k){
                if(ws[k].y.l==branch[k].y.l&&ws[k].y.h==branch[k].y.h)continue;
                assigned_rows(local,branch[k]);
            }
            if(!test(branch,local,levels-1))return false;
        }
        ++ve14_clips;
        return true;
    }
};
// A successful earlier edge supplies a direction to try, never
// a premise. The fallback directions have the same status.
inline bool earlier_turn(const Data& d,const vector<Wall>& ws,int depth){
    if(!ray_clip||!ray_terms||!guided||fold||n!=9||!unit_cap()||cutoff<7||
       flag_tail||stop_now()||ws.size()<2||ws.size()>N||d.size()>19000||
       !((family=='D'&&!side)||(family=='E'&&side==1)))return false;
    int seen=0;
    const Wall *x=nullptr,*y=nullptr;
    for(auto& w:ws){
        seen|=w.mask;
        if(w.mask&1)x=&w;
        if(w.mask&2)y=&w;
    }
    if(!x)return false;
    bool both=family=='D'&&x->p->dotted&&y&&y->p->dotted;
    int a=-1,i=-1;
    if(ct_from>=0&&ct_axis>=0&&ct_from!=ct_axis&&(seen&bit(ct_from))&&
       ct_win[ct_from][ct_axis]){a=ct_from;i=ct_axis;}
    if(both&&(seen&4)&&depth<0&&(ws.size()<=5||a<0)){
        a=2;i=0;
        if(ve14_used[a][i]>8&&nodes%5==0){a=0;i=2;}
    }
    // A trial on the fork uses only the known part of the
    // star. It is particularly cheap when the two long arms
    // end on a common finite wall.
    bool fork_tail=family=='D'&&x->p->dotted&&y&&!y->p->dotted&&
                     (y->mask&6)==6&&((seen&448)==448);
    bool leaves=family=='D'&&x->p->dotted&&y&&((seen&384)==384);
    if(depth<0&&leaves&&ws.size()<=6){
        // Compare the two leaf directions before assigning the
        // other end of the chain. Both signs of every split survive
        // until the full return disjunction rules them out.
        bool forward=true;
        if(fork_tail)for(auto& w:ws)if(w.mask&64)forward=(w.p->contact&128);
        if(EarlierTurn{7,8}.test(ws,d,ws.size()<=5?6:3)){
            ++ve14_whole;remember_turn(7,8);return true;
        }
        if(ws.size()<=5&&EarlierTurn{8,7}.test(ws,d,4)){
            ++ve14_whole;remember_turn(8,7);return true;
        }
        if(fork_tail){a=6;i=forward?8:7;}
    }else if(fork_tail&&(a<0||depth<0&&a!=7)){a=6;i=7;}
    if(a<0){
        if(family=='D'&&both&&(seen&4)){a=2;i=0;}
        if(family=='E'&&!x->p->dotted){
            if(x->p->m[0]==5&&(seen&8)){a=3;i=4;}
            if(x->p->m[0]==8&&(seen&16)){a=4;i=5;}
            if(x->p->m[0]>=9&&(seen&64)){a=0;i=6;}
        }
    }
    if(depth<0&&family=='E'&&!x->p->dotted&&ws.size()<=6){
        int label=x->p->m[0];
        if(label>=7){
            if((seen&4)&&EarlierTurn{0,2}.test(ws,d,ws.size()<=5?5:2)){
                ++ve14_whole;remember_turn(0,2);return true;
            }
            if((seen&64)&&EarlierTurn{0,6}.test(ws,d,ws.size()<=5?5:2)){
                ++ve14_whole;remember_turn(0,6);return true;
            }
        }else if((seen&256)&&(x->mask&2)){
            if(EarlierTurn{0,8}.test(ws,d,ws.size()<=5?5:2)){
                ++ve14_whole;remember_turn(0,8);return true;
            }
        }
    }
    if(a<0||!(seen&bit(a)))return false;
    auto& tries=ve14_used[a][i];auto& hits=ve14_halt[a][i];
    bool fast=(ct_prior>=10&&ct_recent*2>ct_prior)||hits*3>tries;
    bool cold=tries>60&&hits*17<tries;
    int extra=0;
    if(depth<0){
        if(ws.size()>6&&cold&&nodes%5)return false;
        if(ws.size()<=6&&(both||fork_tail||hits||ct_win[a][i]>4)&&
           (!cold||nodes%13==0))extra=ws.size()<=5?4:2;
        if(fork_tail&&ws.size()<=6)extra=ws.size()<=5?7:5;
        if(fork_tail&&ws.size()==7&&(hits||tries<120))extra=3;
        if(leaves&&a==7&&i==8&&ws.size()==7)extra=4;
        if(both&&a==2&&i==0&&ws.size()<=5)extra=6;
    }else{
        if(depth>11||depth==5||depth==10)return false;
        if(!fast&&depth%3!=0)return false;
        if(cold&&!fast&&boxes%7)return false;
    }
    ++tries;
    if(!EarlierTurn{a,i}.test(ws,d,extra))return false;
    ++hits;remember_turn(a,i);
    if(depth<0)++ve14_whole;
    else ++ve14_refine;
    return true;
}
