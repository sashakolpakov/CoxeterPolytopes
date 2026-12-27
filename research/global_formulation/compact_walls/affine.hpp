#pragma once
// Only induced subdiagrams are used. This check also applies when many
// of the other contacts have heavy bonds or are disjoint.
inline long long tested_diagrams=0,excluded_labels=0;
struct Forbidden{
    Marks adj{},simple{},four{},six{};
    int full=0;
    void bond(int i,int j,int m){
        if(m<3)return;
        adj[i]|=bit(j);adj[j]|=bit(i);
        if(m!=3&&m!=4&&m!=6)return;
        auto& graph=m==3?simple:(m==4?four:six);
        graph[i]|=bit(j);graph[j]|=bit(i);
    }
    // Restrict to simple bonds. Delete either endpoint of each
    // remaining old heavy edge, preserving both extra nodes.
    bool bad_simple(int mask)const{
        EACH(i,mask){
            int extra=(adj[i]&~simple[i])&mask;
            if(extra){
                int j=first(extra);
                return bad_simple(mask^bit(i))||bad_simple(mask^bit(j));
            }
        }
        Marks view{};
        EACH(i,mask)view[i]=simple[i]&mask;
        return !positive_forest(view,mask);
    }
    // The path so far begins with a bond labelled four. All unused
    // vertices adjacent to a preceding vertex have been removed.
    bool arm(int i,int free)const{
        if(free&four[i])return true;
        int t=simple[i]&free;
        EACH(j,t)if(t&~(bit(j)|adj[j]))return true;
        EACH(j,t)if(arm(j,free&~adj[i]))return true;
        return false;
    }
    bool bad(int m)const{
        if(m<=3){
            int mask=full&~((adj[n]&~simple[n])|(adj[n+1]&~simple[n+1]));
            if(bad_simple(mask))return true;
        }
        EACH(i,full){
            EACH(j,six[i])if(simple[j]&~(adj[i]|bit(i)))return true;
            EACH(j,four[i]){
                int rest=full&~(bit(i)|bit(j));
                if(arm(j,rest&~adj[i]))return true;
                // An induced chain with labels 3,4,3,3.
                EACH(x,simple[i]&~adj[j])EACH(y,simple[j]&~adj[i]&~adj[x]){
                    if(simple[y]&~(bit(x)|bit(i)|bit(j)|adj[x]|adj[i]|adj[j]))return true;
                }
            }
        }
        return false;
    }
    static int label(const Profile& p,int j){
        if(p.dotted&&j==p.anchor)return 7;
        return min(7,p.m[j]);
    }
    static unsigned shape(const Profile& p){
        unsigned tag=0;
        AXIS(j)tag=8*tag+unsigned(label(p,j));
        return tag;
    }
    static int alternatives(const Wall& a,const Wall& b){
        assert(n+2<=N);
        static unordered_map<uint64_t,int> saved;
        unsigned sa=shape(*a.p),sb=shape(*b.p);
        uint64_t id=(uint64_t(min(sa,sb))<<32)|max(sa,sb);
        if(auto it=saved.find(id);it!=saved.end())return it->second;
        Forbidden table;
        table.full=bit(n+2)-1;
        AXIS(i){
            EACH(j,graph[i]&(bit(i)-1))table.bond(i,j,old_labels[i][j]);
            table.bond(n,i,label(*a.p,i));table.bond(n+1,i,label(*b.p,i));
        }
        int out=0;
        for(int m=2;m<=6;++m){
            ++tested_diagrams;
            Forbidden z=table;z.bond(n,n+1,m);
            if(!z.bad(m))out|=bit(m-2);
            else ++excluded_labels;
        }
        if(saved.size()<1000000)saved.emplace(id,out);
        return out;
    }
};
