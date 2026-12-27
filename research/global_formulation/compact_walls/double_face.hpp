#pragma once
// Projection of p or a known wall onto the joint face. Optionally
// clear the remaining orthogonal old normals at the same time.
inline long long double_sets=0,double_points=0,double_price=0,double_caps=0;
inline I combined_cap(const TurnAside& t,I floor){
    I len=root(square(t.a)+square(t.b)).hi();
    I delta=root(pos(1-floor)).hi();
    if((delta*len).h>=unit-unit/1024)return delta;
    I cap=delta*t.h/(1-delta*len);
    return I::exact(min(delta.h,cap.h));
}
struct DoubleFace{
    const FixedFaces& f;
    Data& d;
    const FixedFace& a;
    const FixedFace& b;
    int both,other;
    vector<Form> heights;
    DoubleFace(const FixedFaces& f,Data& d,const FixedFace& a,const FixedFace& b):
        f(f),d(d),a(a),b(b),both(a.set|b.set),other(0){}
    I strength(const FixedFace& e)const{
        i64 t=200*unit;
        for(int i=0;i<e.k;++i)t=min(t,e.C[i][i].l);
        return I::exact(t/4);
    }
    Form dual(const FixedFace& e,int i)const{
        Form x{};
        for(int k=0;k<e.k;++k){
            int j=e.id[k];
            x=x+(e.C[i][k]/(root(e.C[i][i])*f.r.z[j])).hi()*f.f[j];
        }
        return x;
    }
    void source(int at){
        Form v=at<0?Form{1,{}}:f.f[at];
        I q=at<0?I(1):-square(f.r.z[at]);
        auto beta=[&](int j){
            return at<0?f.r.s[j]/f.r.z[j]:f.r.z[at]*f.gram[at][j];
        };
        for(auto e:{&a,&b}){
            Vec w{};
            for(int i=0;i<e->k;++i)w[i]=beta(e->id[i]);
            Vec u=matvec(e->C,w,bit(e->k)-1);
            q+=dotI(w,u,bit(e->k)-1);
            for(int i=0;i<e->k;++i){
                int j=e->id[i];
                v=v+(u[i]/f.r.z[j]).lo()*f.f[j];
            }
        }
        auto keep=[&](){
            if(q.l>unit/20000){
                heights.push_back((I(1)/root(q)).lo()*v);
                ++double_points;
            }
        };
        keep();
        if(!other||at<0||(other&bit(at)))return;
        Vec w{};
        EACH(i,other)w[i]=beta(i);
        Vec u=matvec(res[other].C,w,other);
        I gain=dotI(w,u,other);
        if(gain.h<=0)return;
        q+=gain;
        EACH(i,other)v=v+u[i].lo()*f.f[i];
        keep();
    }
    void add(){
        if(both!=(a.set^b.set))return;
        EACH(i,a.set)if((f.orth[i]&b.set)!=b.set)return;
        I A=strength(a),B=strength(b);
        if(A.l<=unit||B.l<=unit)return;
        ++double_sets;
        AXIS(i)if((f.orth[i]&both)==both)other|=bit(i);
        source(-1);
        for(int i=0;i<f.r.total;++i)if(f.use[i]&&!(both&bit(i)))source(i);
        I adaptive=1;
        if(a.k==2&&b.k==2){
            TurnAside t(f.gram[a.id[0]][a.id[1]],f.gram[b.id[0]][b.id[1]]);
            if(t.a.l){
                if(use_face&&n>=9)adaptive=combined_cap(t,radius_floor(n-4));
                Form u=t.x*(dual(a,0)+dual(a,1))+t.y*(dual(b,0)+dual(b,1));
                for(auto& h:heights){
                    (h-u).at_most(d,t.h);
                    ++turned_pairs;
                }
            }
        }
        for(int i=0;i<a.k;++i)for(int j=0;j<b.k;++j){
            Form x=dual(a,i),y=dual(b,j);
            int steps=tubes>1?1:0;
            for(int m=-steps;m<=steps;++m){
                if(d.size()>33000)return;
                TubeLength r(A,B,m);
                Form u=r.a*x+r.b*y;
                for(auto& h:heights){
                    (h-u).at_most(d,r.slack);
                    ++double_price;
                }
                int s=n-a.k-b.k;
                if(!use_face||s<5)continue;
                I scale=root(pos(1-radius_floor(s))).hi();
                // Here x,y are the *upper* enclosures of the dual
                // heights. For lower estimates use the full intervals.
                auto low=[&](const FixedFace& e,int v){
                    Form h{};
                    for(int t=0;t<e.k;++t){
                        int k=e.id[t];
                        h=h+(e.C[v][t]/(root(e.C[v][v])*f.r.z[k])).lo()*f.f[k];
                    }
                    return h;
                };
                auto e=low(a,i),g=low(b,j);
                if(!m&&adaptive.h<unit){
                    for(int x=1;x<=3;++x){
                        int y=4-x;
                        (x*e+y*g).at_most(d,adaptive*root(I(x*x+y*y)));++double_caps;
                    }
                    e.at_most(d,adaptive);g.at_most(d,adaptive);
                }
                for(auto w:{e,g,(I(1)/root(I(2))).lo()*(e+g)})
                    (w-scale*u).at_most(d,scale*r.slack);
            }
        }
    }
};
inline void joint_faces(const FixedFaces& f,Data& d){
    for(int i=0;i<int(f.faces.size());++i)for(int j=0;j<i;++j)
        if(d.size()<32000)DoubleFace(f,d,f.faces[i],f.faces[j]).add();
}
