#pragma once
// One normal-projection cone for each recognized Coxeter face. Generate
// a supporting vector at the proposed minimizer. All bounds use the
// original unit normals and an upper interval evaluation of the norm.
inline int cones=0;
inline long long face_count=0,face_cuts=0;
struct FaceCones{
    const Star& r;
    Data& d;
    const Vec& xi;
    I pair[XN][XN]{};
    int links[XN]{};
    int heavy[XN]{};
    Form height[XN]{};
    double hints[XN]{};
    int live=0;
    FaceCones(const Star& a,Data& data,const Vec& point):r(a),d(data),xi(point){
        for(int i=0;i<r.total;++i)if(!r.omit[i]&&r.z[i].l>=unit/1024){
            live|=bit(i);
            height[i]=Form{r.s[i],r.v[i]};
            hints[i]=max(0.,height[i].eval(xi).mid()/r.z[i].mid());
            EACH(j,live&(bit(i)-1)){
                I g=snap(r.angles[i][j]/(r.z[i]*r.z[j]));
                pair[i][j]=pair[j][i]=g;
                if(g.l<=0||g.h>=unit)continue;
                links[i]|=bit(j);
                links[j]|=bit(i);
                if(g.l>cosines[3].h){
                    heavy[i]|=bit(j);
                    heavy[j]|=bit(i);
                }
            }
        }
    }
    void impose(int mask,int rank){
        ++face_count;
        Index ids{};int a=0;EACH(i,mask)ids[a++]=i;
        Mat M{};
        for(int j=0;j<rank;++j){
            Vec u{};
            for(int k=0;k<j;++k)u[k]=pair[ids[j]][ids[k]];
            Vec y=matvec(M,u,bit(j)-1);
            I D=1-dotI(u,y,bit(j)-1);
            if(D.l<=unit/500)return;
            I factor=I(1)/D;y[j]=1;
            for(int k=0;k<=j;++k)for(int l=0;l<=j;++l)M[k][l]+=y[k]*y[l]*factor;
        }
        double top=0,sq=0;
        array<double,N> alpha{};
        for(int j=0;j<rank;++j){
            for(int k=0;k<rank;++k)alpha[j]+=M[j][k].mid()*hints[ids[k]];
            if(!isfinite(alpha[j])||alpha[j]<0)return;
            top=max(top,alpha[j]);
            sq+=alpha[j]*hints[ids[j]];
        }
        I cap=projected_cost(n-rank);
        if(!(top>0)||sq<.91*cap.lo().mid())return;
        Vec coeff{};Form y{};I norm=0;
        for(int j=0;j<rank;++j){
            int i=ids[j];
            I x=coeff[j]=I::exact(i64(unit*alpha[j]/top));
            norm+=square(x);
            for(int k=0;k<j;++k)norm-=2*x*coeff[k]*pair[i][ids[k]];
            y=y+(x/r.z[i]).lo()*height[i];
        }
        I h=root(pos(norm*cap));
        y.at_most(d,h);++face_cuts;
    }
    void test(int mask){
        int k=countbits(mask);
        if(k<3)return;
        bool good=false;
        EACH(j,mask){
            if(heavy[j]&mask)good=true;
            // A connected, spherical four-node branching diagram is D4.
            if(k==4&&countbits(links[j]&mask)==3)good=true;
        }
        if(good)impose(mask,k);
    }
    void run(){
        // Connected subsets, each visited at most once. Unknown bonds
        // are never required to be right angles for the definiteness test.
        int maxrank=min(n-5,cones);
        auto visit=[&](auto&& self,int mask,int agenda,int free)->void{
            test(mask);
            if(countbits(mask)>=maxrank)return;
            while(agenda){
                int u=first(agenda);
                agenda^=bit(u);free&=~bit(u);
                self(self,mask|bit(u),agenda|(links[u]&free),free);
            }
        };
        EACH(i,live){
            int free=live&-bit(i+1);
            visit(visit,bit(i),links[i]&free,free);
        }
    }
};
inline bool face_rows(Data& d,const vector<Wall>& ws){
    if(!use_face||cones<3||n<9)return false;
    Vec xi{};
    if(d.exclude(&xi))return true;
    Star r(ws);
    int before=d.size();
    FaceCones(r,d,xi).run();
    return d.size()>before&&d.exclude();
}
