#pragma once
#include "interval.hpp"
#include <functional>
#include <sstream>
// Input is an entire irreducible schema, with one of the supported complementary types.
inline int side=0, cutoff=9;
inline bool flag_tail=false;
inline char family;
inline vector<pair<char,int>> types;
inline int order(char type,int value){return type=='I'?2:value;}
inline bool product(){return types.size()>1;}
inline array<Marks,N> old_labels, supplied_labels;
inline Marks graph{};
inline Mat G{},U{};
inline Vec roots{};
struct Restriction{
    Mat C{};
    vector<int> parts;
    bool heavy=false;
};
inline array<Restriction,1<<N> res;
inline Mat C;
inline int component(int index,int scope){
    int group=0,work=bit(index);
    while(work){
        int j=first(work); group|=bit(j);
        work=(work|graph[j])&scope&~group;
    }
    return group;
}
inline void init_old(string name,int outside){
    istringstream parse(name);
    string letter;
    while(getline(parse,letter,'+')){
        int value=stoi(letter.substr(1));
        types.push_back({letter[0],value});
    }
    family=types.at(0).first;rank_main=order(family,types.at(0).second);side=outside;
    bool two_pairs=side>=303&&side/100<=10&&side%100>=3&&side%100<=11;
    bool two_triples=side==131||side==132||side==135;
    n=rank_main+(side==1?1:side>120?4:side>11?3:side>1?2:0);
    if(product()){
        if(outside)throw invalid_argument("repeated complement");
        for(size_t i=1;i<types.size();++i)n+=order(types[i].first,types[i].second);
        assert(n>=5&&n<=12);
    }
    flag_tail=n>=11;
    if(flag_tail){
        if(family!='A'&&family!='D'&&family!='E')throw domain_error("only ADE in the flag tail");
        if(side>1&&!product())throw domain_error("use full product notation");
    }
    assert(n>=5&&n<=12&&side>=0&&side!=2&&
        (side<=11||side==31||side==32||side==35||(side>=103&&side<=111)
         ||two_pairs||two_triples));
    if(product())side=n-rank_main;
    all=bit(n)-1; native=bit(rank_main)-1;
    AXIS(i)G[i][i]=1;
    auto edge=[](int i,int j,int m=3){
        assert(i>=0&&i<n&&j>=0&&j<n&&i!=j);
        graph[i]|=bit(j); graph[j]|=bit(i);
        old_labels[i][j]=old_labels[j][i]=m;
        G[i][j]=G[j][i]=-cos_label(m);
    };
    auto check_type=[](char t,int m){
        return (t=='A'&&m>=1&&m<=12)||(t=='D'&&m>=4&&m<=12)||(t=='E'&&m>=6&&m<=8);
    };
    if(flag_tail)for(auto [a,m]:types)assert(check_type(a,m));
    int r=rank_main;
    if(family=='X'){
        assert(side==0&&n==8);
        AXIS(i)for(int j=0;j<i;++j)if(supplied_labels[i][j]>=3)
            edge(i,j,supplied_labels[i][j]);
    }else if(family=='I'){
        int m=types.at(0).second;
        assert(n<=10&&r==2&&product()&&m>=3&&m<=45);
        edge(0,1,m);
    }else if(family=='A'||family=='B'){
        for(int i=1;i<r;++i)edge(i-1,i,family=='B'&&i==r-1?4:3);
    }else if(family=='F'){
        assert(r==4);
        edge(0,1);edge(1,2,4);edge(2,3);
    }else if(family=='H'){
        assert(r==4||r==3);
        for(int i=1;i<r;++i)edge(i-1,i,i==1?5:3);
    }else if(family=='D'||family=='E'){
        assert(family=='D'||r<=8);
        for(int i=1;i<r-1;++i)edge(i-1,i);
        edge(family=='D'?r-3:r-4,r-1);
    }else throw domain_error("old family");
    if(product()){
        int k=r;
        for(size_t j=1;j<types.size();++j){
            auto [a,m]=types[j];
            if(flag_tail){
                for(int i=1;i<(a=='A'?m:m-1);++i)edge(k+i-1,k+i);
                if(a!='A')edge(k+(a=='D'?m-3:m-4),k+m-1);
            }else if(a=='I'){assert(m>=3&&m<=45);edge(k,k+1,m);}
            else if(a=='A'){
                assert(m==1||m==3||m==4||m==5);
                for(int i=1;i<m;++i)edge(k+i-1,k+i,3);
            }else if(a=='D'){
                assert(m==4||m==5);
                for(int i=1;i<m-1;++i)edge(k+i-1,k+i,3);
                edge(k+m-3,k+m-1,3);
            }else if(a=='B'){
                assert(m==3||m==4||m==5);
                for(int i=1;i<m;++i)edge(k+i-1,k+i,i==m-1?4:3);
            }else if(a=='F'){
                assert(m==4);
                edge(k,k+1);edge(k+1,k+2,4);edge(k+2,k+3);
            }else if(a=='H'){
                assert(m==3||m==4);
                for(int i=1;i<m;++i)edge(k+i-1,k+i,i==1?5:3);
            }else throw invalid_argument("complement");
            k+=order(a,m);
        }
        assert(k==n);
    }
    else if(two_pairs){edge(r,r+1,side/100);edge(r+2,r+3,side%100);}
    else if(side==111){} // three singleton components
    else if(side>100&&!two_triples)edge(r,r+1,side-100);
    else if(side>11){edge(r,r+1,side%100==35?5:3);edge(r+1,r+2,side%100==32?4:3);}
    else if(side>=3)edge(r,r+1,side);
    for(int scope=1;scope<=all;++scope){
        auto& w=res[scope];
        int i=first(scope),left=scope^bit(i);
        const auto& a=res[left];
        w.heavy=a.heavy;
        EACH(j,graph[i]&left)w.heavy|=old_labels[i][j]>3;
        int pending=scope;
        while(pending){
            int group=component(first(pending),pending);
            w.parts.push_back(group);pending^=group;
        }
        Vec v=-matvec(a.C,G[i],left);
        I p=1+dotI(v,G[i],left);
        v[i]=1;
        assert(p.l>0);
        I d=I(1)/p;
        EACH(j,scope)EACH(k,scope)w.C[j][k]=a.C[j][k]+v[j]*v[k]*d;
    }
    C=res[all].C;
    AXIS(i){roots[i]=root(C[i][i]);U[i]=(I(1)/roots[i])*C[i];}
}
// Twice the Gram on a tree has determinant a+b*phi for labels <=6.
// Determinants use the matching expansion, so no choice of root is special.
struct Ring{
    i64 a=0,b=0;
    friend Ring operator*(Ring x,Ring y){
        return {x.a*y.a+x.b*y.b,x.a*y.b+x.b*y.a+x.b*y.b};
    }
    friend Ring operator-(Ring x,Ring y){return {x.a-y.a,x.b-y.b};}
    int sign()const{
        // 2(a+b phi)=(2a+b)+b sqrt(5)
        i64 u=2*a+b;
        if(!b)return (u>0)-(u<0);
        if(!u||(b>0)==(u>0))return b>0?1:-1;
        i128 t=i128(u)*u-5*i128(b)*b;
        assert(t!=0);return ((t>0)==(u>0))?1:-1;
    }
};
inline Ring edge2(int m){
    assert(m>=3&&m<=6);
    return m==5?Ring{1,1}:Ring{m==6?3:m-2,0};
}
inline Ring old_det(int S){
    if(!S)return {1,0};
    int i=first(S), rem=S^bit(i);
    Ring d=Ring{2,0}*old_det(rem);
    EACH(j,graph[i]&rem)d=d-edge2(old_labels[i][j])*old_det(rem^bit(j));
    return d;
}
struct Profile{
    int anchor=-1,mask=0,contact=0,multiple=0;
    bool dotted=false;
    Marks m{},last{};                 // above cutoff last=0 denotes an unbounded tail
    Vec b{};                         // zero at the free dotted site
    Vec residual{};
    I q,rho,zmax;
    string str()const{
        ostringstream o;o<<anchor+1<<"[";
        EACH(j,contact){
            o<<j+1<<"=";
            if(dotted&&j==anchor)o<<"d";
            else if(m[j]>cutoff&&!last[j])o<<m[j]<<"+";
            else if(m[j]>cutoff&&last[j]>m[j])o<<m[j]<<"-"<<last[j];
            else o<<m[j];
            o<<",";
        }
        o<<"]/"<<mask;return o.str();
    }
    // Sign on the component containing the extra wall. A cycle of simple
    // bonds obstructs compactness already on the induced cycle.
    int test(int S)const{
        int relevant=0, support=contact&S;
        if(!support)return 1;
        bool cycle=false,large=false;
        for(int part:res[S].parts){
            if(!(part&support))continue;
            relevant|=part;
            if(countbits(part&support)>1)cycle=true;
            EACH(i,part){
                if(m[i]>=7)large=true;
                EACH(j,part&graph[i])if(old_labels[i][j]>=7)large=true;
            }
        }
        if(cycle){
            if(countbits(support)==2&&!(support&multiple)&&!res[relevant].heavy)return 0;
            return -1;  // includes a possibly affine cycle with a further attachment
        }
        if(large)return countbits(relevant)==1?1:-1;
        I q=0;
        EACH(j,support)q+=res[relevant].C[j][j]*square(b[j]);
        if(q.h<unit)return 1;
        if(q.l>unit)return -1;
        Ring d=Ring{2,0}*old_det(relevant);
        EACH(j,support)d=d-edge2(m[j])*old_det(relevant^bit(j));
        return d.sign();
    }
    bool prepare(){
        AXIS(j)if(m[j]>=3){
            contact|=bit(j); if(m[j]>=4)multiple|=bit(j);
            b[j]=m[j]>cutoff?I::raw(cos_label(cutoff+1).l,unit):cos_label(m[j]);
        }
        int i=anchor, S=all^bit(i);
        if(dotted){
            // Native dotted contact creates a Lanner pair by itself.
            if(test(S)!=1)return false;
            contact|=bit(i);multiple|=bit(i);
            mask=bit(i);
        }else{
            if(test(all)!=-1)return false;
            AXIS(j){
                int v=test(all^bit(j));
                if(!v)return false;
                if(v>0)mask|=bit(j);
            }
            if(!mask||first(mask)!=i||countbits(mask)>4)return false;
            // Optional induced affine exclusions. Every minimal empty
            // intersection is Lanner, with at most four old nodes.
            if(mask&native && mask&~native)return false;
            for(int sub=mask;sub<all;sub=(sub+1)|mask)
                if(!test(sub))return false;
        }
        return update_retained();
    }
    bool update_retained(){
        int i=anchor,S=all^bit(i);
        residual=matvec(res[S].C,b,contact&S);
        q=dotI(b,residual,contact&S);
        if(q.l>=unit)return false;
        if(dotted){
            rho=dotI(C[i],b,contact&S)/C[i][i];
            zmax=(I(1)/(1+rho)).hi();
        }else zmax=1;
        return true;
    }
    bool band(int j,int lower,int upper){
        assert(lower>cutoff&&(upper==0||upper>=lower));
        assert(j!=anchor||!dotted);
        m[j]=lower;last[j]=upper;
        b[j]=I::raw(cos_label(lower).l,upper?cos_label(upper).h:unit);
        return update_retained();
    }
};
inline vector<Profile> profiles(){
    vector<Profile> out;
    AXIS(i){
        const auto &a=res[all^bit(i)];
        Profile p;p.anchor=i;
        auto visit=[&](auto&& self,size_t k,I q)->void{
            if(q.l>=unit)return;
            if(k==a.parts.size()){
                for(int label=flag_tail?cutoff+2:2;label<=cutoff+2;++label){
                    Profile u=p;
                    u.dotted=(label==cutoff+2);
                    if(!u.dotted)u.m[i]=label;
                    if(u.prepare())out.push_back(u);
                }
                return;
            }
            self(self,k+1,q);
            EACH(j,a.parts[k]){
                for(int m=3;m<=(flag_tail?3:cutoff+1);++m){
                    I c=cos_label(m),v=q+a.C[j][j]*square(c);
                    if(v.l>=unit)break;
                    p.m[j]=m; self(self,k+1,v);
                }
                p.m[j]=0;
            }
        };
        visit(visit,0,0);
    }
    return out;
}
