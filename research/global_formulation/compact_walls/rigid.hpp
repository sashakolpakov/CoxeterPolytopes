#pragma once
// A spherical component having no connected spherical extension stays
// perpendicular to every other incident wall on its whole face. Each
// of its outward unit duals gives a fixed exit direction there.
inline int rigid=0;
inline long long rigid_count=0,rigid_tests=0;
struct FixedFace{
    int set=0,k=0;
    Index id{};
    Mat C{};
    vector<pair<Form,I>> bounds;
};
struct FixedFaces{
    const Star& r;
    vector<FixedFace> faces;
    I gram[XN][XN]{};
    bool use[XN]{};
    int orth[XN]{};
    Form f[XN];
    explicit FixedFaces(const Star& star):r(star){
        for(int i=0;i<r.total;++i){
            if(r.omit[i]||r.z[i].l<unit/1024)continue;
            use[i]=true;f[i]=Form{r.s[i],r.v[i]};
            for(int j=0;j<i;++j)if(use[j]){
                I g=snap(r.angles[i][j]/(r.z[i]*r.z[j]));
                gram[i][j]=gram[j][i]=g;
                if(g.zero()){orth[i]|=bit(j);orth[j]|=bit(i);}
            }
        }
        // Recognize complete components by intervals on the actual contacts.
        auto is_label=[&](int i,int j,int m){
            I x=gram[i][j];
            return x.l>=cosines[m].l&&x.h<=cosines[m].h;
        };
        for(int a=0;a<r.total;++a)if(use[a])
        for(int b=0;b<r.total;++b)if(use[b]&&b!=a){
            I w=gram[a][b];
            if(b>a&&w.h<unit&&w.l>=cosines[6].l&&w.h-w.l<unit/50){
                // With label six a single simple attachment is affine.
                if(is_label(a,b,6))make({a,b},true);
                else if(w.l>=cos_label(7).l)make({a,b},false);
            }
            if(!is_label(a,b,5)&&!is_label(a,b,3))continue;
            for(int c=0;c<r.total;++c)if(use[c]&&(orth[a]&bit(c))){
                bool H=is_label(a,b,5);
                if(!is_label(b,c,H?3:4))continue;
                for(int e=0;e<r.total;++e)if(use[e]&&(orth[a]&orth[b]&bit(e))&&
                      is_label(c,e,3)&&(H||a<e))make({a,b,c,e},!H);
            }
        }
    }
    void make(initializer_list<int> indices,bool affine){
        FixedFace face;
        for(int a:indices){
            int i=face.k++;face.id[i]=a;face.set|=bit(a);
            Vec h{};
            for(int j=0;j<i;++j)h[j]=gram[a][face.id[j]];
            Vec t=matvec(face.C,h,bit(i)-1);
            I p=1-dotI(t,h);
            if(p.l<unit/400)return;
            I d=I(1)/p;t[i]=1;
            for(int j=0;j<=i;++j)for(int l=0;l<=i;++l)
                face.C[j][l]+=t[j]*t[l]*d;
        }
        auto& C=face.C;
        int k=face.k;
        for(int i=0;i<k;++i){
            I t=1;
            for(int j=0;j<k;++j){
                I B=C[j][j]/4;
                if(affine&&B.l<unit)B=2;
                if(B.l<=unit){t=0;break;}
                I u=j==i?I(0):pos(C[j][j]-square(C[i][j])/C[i][i])/4;
                if(u.l>=unit)continue;
                I lo=root(pos((B.lo()-1)/(B.lo()-u.lo()))).lo();
                if(lo.l<t.l)t=lo;
            }
            if(!t.l)continue;
            Form x{};
            for(int j=0;j<k;++j){
                int a=face.id[j];
                I l=t*C[i][j]/(root(C[i][i])*r.z[a]);
                x=x+l.hi()*f[a];
            }
            face.bounds.push_back({x,root(pos(1-square(t))).hi()});
        }
        if(!face.bounds.empty()){faces.push_back(std::move(face));++rigid_count;}
    }
    void constrain(Data& d,const Form& y,int mask,const FixedFace& F)const{
        // y is a positive expression for the height of a point on F.
        y.at_most(d,1);
        for(auto& e:faces){
            if(e.set!=F.set){
                bool hit=true;
                EACH(i,mask)if((orth[i]&e.set)!=e.set){hit=false;break;}
                if(!hit)continue;
            }
            for(auto& [u,h]:e.bounds){
                (y-u).at_most(d,h);++rigid_tests;
            }
        }
    }
    void rows(Data& d)const{
        for(auto& F:faces){
            int k=F.k;
            auto project=[&](Vec b,Form p,I square_time,int support){
                Vec u=matvec(F.C,b,bit(k)-1);
                I l2=square_time+dotI(b,u);
                if(l2.l<=unit/100000)return;
                I l=root(l2).hi();
                Form y=(I(1)/l).lo()*p;
                for(int j=0;j<k;++j){
                    int a=F.id[j];
                    y=y+(u[j]/(l*r.z[a])).lo()*f[a];
                }
                constrain(d,y,F.set|support,F);
            };
            Vec b{};
            for(int j=0;j<k;++j){
                int a=F.id[j];
                b[j]=r.s[a]/r.z[a];
            }
            // The p term need not be perpendicular to the other faces.
            project(b,Form{1,{}},1,bit(r.total)-1);
            for(int i=0;i<r.total;++i)if(use[i]&&!(F.set&bit(i))){
                for(int j=0;j<k;++j)b[j]=r.z[i]*gram[i][F.id[j]];
                project(b,f[i],-square(r.z[i]),bit(i));
            }
            if(!use_face||n-k<5)continue;
            // The normal projection also fits the radius budget of this face.
            I scale=root(pos(1-radius_floor(n-k)));
            for(int i=0;i<k;++i)for(int j=0;j<=i;++j){
                Form y{};
                I l=root(F.C[i][i]+2*F.C[i][j]+F.C[j][j]).hi();
                for(int u=0;u<k;++u){
                    int a=F.id[u];
                    y=y+((F.C[i][u]+F.C[j][u])/(l*r.z[a])).lo()*f[a];
                }
                y.at_most(d,scale);
                for(auto& [u,h]:F.bounds)(y-scale.hi()*u).at_most(d,scale.hi()*h);
            }
        }
    }
};
#include "double_face.hpp"
inline void rigid_rows(Data& d,const vector<Wall>& ws){
    CostMeter clocked(CostMeter::fixed);
    Star star(ws);
    FixedFaces fixed(star);fixed.rows(d);
    if(tubes)joint_faces(fixed,d);
}
