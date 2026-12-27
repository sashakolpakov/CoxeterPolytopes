#pragma once
// Choose an orientation of the old diagram once, before choosing any axes.
// Compare discrete labels first. On a full tie use the disjoint parameters.
inline int symmetry=0;
inline long long mirrored=0;
inline vector<Index> permutations;
inline void orient(){
    if(!symmetry)return;
    Index id{};AXIS(j)id[j]=j;
    vector<Index> generators;
    Index t=id;
    if(family=='A'&&!half){
        reverse(t.begin(),t.begin()+rank_main);generators.push_back(t);
    }else if(family=='D'){
        swap(t[rank_main-1],t[rank_main-2]);generators.push_back(t);
    }else if(family=='E'&&rank_main==6){
        reverse(t.begin(),t.begin()+5);generators.push_back(t);
    }
    if(product()){
        int k=rank_main;
        for(size_t i=1;i<types.size();++i){
            auto [a,m]=types[i];
            if(a=='I'||a=='D'||(a=='A'&&m>=3)){
                t=id;
                if(a=='D')swap(t[k+m-2],t[k+m-1]);
                else reverse(t.begin()+k,t.begin()+k+order(a,m));
                generators.push_back(t);
            }
            k+=order(a,m);
        }
    }
    else if(side>=3&&side<=11){
        t=id;swap(t[n-1],t[n-2]);generators.push_back(t);
    }
    for(int g=1;g<(1<<int(generators.size()));++g){
        Index v=id;
        EACH(i,g)AXIS(j)v[j]=generators[i][v[j]];
        AXIS(i)AXIS(j)assert(old_labels[i][j]==old_labels[v[i]][v[j]]);
        permutations.push_back(v);
    }
}
inline bool canonical(const vector<Wall>& ws){
    if(permutations.empty())return true;
    array<const Wall*,N> assigned{};
    int used=0;
    for(auto& w:ws){used|=w.mask;EACH(i,w.mask)assigned[i]=&w;}
    auto label=[](const Profile& a,int j){
        if(a.dotted&&a.anchor==j)return cutoff+2;
        return max(2,min(cutoff+1,a.m[j]));
    };
    for(auto& perm:permutations){
        bool unequal=false;
        // Compare the side first so the two orientations are identified
        // even at the first branch on a dihedral.
        AXIS(k){
            int i=(rank_main+k)%n,h=perm[i];
            if(!assigned[i]||!assigned[h])break;
            AXIS(j){
                int r=label(*assigned[i]->p,j),s=label(*assigned[h]->p,perm[j]);
                if(r>s){++mirrored;return false;}
                if(r<s){unequal=true;break;}
            }
            if(unequal)break;
        }
        if(unequal||used!=all)continue;
        AXIS(i){
            int h=perm[i];
            if(h==i||!assigned[i]->p->dotted)continue;
            I a=assigned[i]->y,b=assigned[h]->y;
            if(a.l>b.h){++mirrored;return false;}
            // Overlap at an earlier entry may hide either order.
            if(a.l!=a.h||a.l!=b.l||b.l!=b.h)break;
        }
    }
    return true;
}
