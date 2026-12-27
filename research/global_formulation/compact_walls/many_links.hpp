#pragma once
// Every collection having only zero and simple contacts is spherical.
// It is enough to test maximal collections, keeping just the forced
// simple bonds if some contacts are still undecided.
inline long long many_blocks=0,many_cuts=0,many_calls=0,max_open=0;
struct MildContacts{
    using Set=std::array<int,2*N>;
    Set easy{},bonds{};
    int extra=0,work=0,limit=240;
    void join(int i,int j,bool forced){
        easy[i]|=bit(j);easy[j]|=bit(i);
        if(forced){bonds[i]|=bit(j);bonds[j]|=bit(i);}
    }
    bool clique(int current,int p,int done){
        if(!p){
            if(done||countbits(current&extra)<3)return true;
            ++many_blocks;
            if(countbits(current)>n)return false;
            Set a{};
            EACH(i,current)a[i]=bonds[i]&current;
            return positive_forest(a,current);
        }
        if(++work>limit||countbits((p|current)&extra)<3)return true;
        int best=first(p),gap=countbits(p);
        EACH(u,p|done){
            int k=countbits(p&~easy[u]);
            if(k<gap){best=u;gap=k;}
            if(!gap)return true;
        }
        EACH(i,p&~easy[best]){
            if(!clique(current|bit(i),p&easy[i],done&easy[i]))return false;
            p&=~bit(i);done|=bit(i);
        }
        return true;
    }
    bool run(const vector<Wall>& ws){
        if(ws.size()<3||ws.size()>size_t(n))return true;
        ++many_calls;
        AXIS(i)for(int j=0;j<i;++j)
            if(old_labels[i][j]<=3)join(i,j,old_labels[i][j]==3);
        for(int h=0;h<int(ws.size());++h){
            int k=n+h;
            const auto& a=ws[h];
            extra|=bit(k);
            AXIS(i)if(!(a.p->dotted&&a.anchor==i)&&a.p->m[i]<=3)join(i,k,a.p->m[i]==3);
            for(int j=0;j<h;++j){
                const auto& b=ws[j];
                I g=contact(a,b);
                if(g.h<0)return false;
                I bound=cosines[4]*(a.z*b.z);
                if(g.h==0||g.h<bound.l)join(n+j,k,g.l>0);
            }
        }
        bool okay=clique(0,all|extra,0);
        max_open=max<long long>(max_open,work);
        if(!okay)++many_cuts;
        return okay;
    }
};
