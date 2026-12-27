#pragma once
// In the plane of one visible axis and one axis of I_2(7), use
// both true closing sides. The visible wall is perpendicular to
// the entire hidden plane. All angle tests are on ambient normals.
inline long long hg_planes=0,hg_calls=0,hg_bridges=0,hg_reject=0,hg_strong=0,hg_giveup=0;
inline I orthogonal_advance(I r,I l){
    // z >= r+l sqrt(1-z^2). Round the increasing solution down.
    if(r.l<=0||r.l>=unit||l.l<=0)return r.lo();
    r=r.lo();l=I::exact(min<i64>(8*unit,l.l));
    return ((r+l*root(pos(1+square(l)-square(r))))/(1+square(l))).lo();
}
struct HiddenGap{
    const vector<Wall>& walls;
    const Wall& A;
    int h,i,S;
    I a,b,r,t,r2,t2,B,delta,aa,bb,z1,z2;
    Vec R{};
    bool valid=false,abort=false;
    int work=0;
    HiddenGap(const vector<Wall>& ws,const Wall& A,int h,int i,I a,I b)
        :walls(ws),A(A),h(h),i(i),S(all^bit(i)),a(a),b(b){
        if(a.l<=unit/2||a.h>=unit||b.l<=unit/3||b.h>=3*unit/4||
           A.A[i].l<=unit/128||A.z.l<=unit/4096)return;
        r2=pos(1-square(a));t2=pos(1-square(b));
        delta=square(a)+square(b)-1;
        if(delta.l<=unit/2048||r2.l<=unit/4096)return;
        r=root(r2);t=root(t2);B=triangle_s/b;
        if(B.l<=unit/2)return;
        R=matvec(res[S].C,A.beta,S);
        aa=(r/b).lo();bb=(t/a).lo();
        // Separate next sides. At the first new endpoint the
        // other closing side has projected contact >= its norm.
        z1=orthogonal_advance(aa,aa*t);
        z2=orthogonal_advance(bb,bb*r);
        valid=true;
    }
    static I weight(int m){
        return m<=cutoff?cosines[m]:I::raw(cosines[m].l,unit);
    }
    bool viable(I K,const Vec& v,I j,I u,I w)const{
        // e = time p - d U_i - D V_h - sum v_l n_l - j H
        // and d = a time - u, D = b time - w.
        I shift=a*u+b*w;
        I time=(shift+root(pos(square(shift)+delta*pos(K-square(u)-square(w)))))/delta;
        if(time.h>=10000*unit)return true;
        I d=pos(a*time-u),D=pos(b*time-w);
        if(!d.h||!D.h)return false;
        I c=cosines[7],s=root(pos(1-square(c)));
        I J=s*D-c*j;
        if(!spectrum(J,1))return false;
        I mu=d/roots[i]+dotI(G[i],v,S);
        if(!spectrum(mu,1))return false;
        for(const auto& x:walls)if(&x!=&A){
            // A visible wall has D=0, so it cannot be this bridge.
            I g=time*(x.s-a*x.A[i])+u*x.A[i]-dotI(x.beta,v,S);
            if(!spectrum(g,x.z))return false;
        }
        return true;
    }
    // For the common next side, its two projected contacts,
    // divided by the respective axial coefficients, are u,w.
    void bridge(I K,const Vec& v,I j,I u,I w){
        if(++work>650){abort=true;return;}
        ++hg_calls;
        I k1=pos(K-square(u)/r2),k2=pos(K-square(w)/t2);
        if(!k1.h||!k2.h)return;
        I m1=aa*w+(a/r)*u,m2=bb*u+(b/t)*w;
        auto price=[](I initial,I m,I k){
            I x=I::exact(max<i64>(unit/2048,root(k).h));
            return orthogonal_advance(initial,m.lo()/x);
        };
        I left=price(aa,m1,k1),right=price(bb,m2,k2);
        if(left.l>=z1.l&&right.l>=z2.l)return;
        if(!viable(K,v,j,u,w)){++hg_reject;return;}
        ++hg_bridges;
        if(left.l<z1.l)z1=left;
        if(right.l<z2.l)z2=right;
        if(z1.l<=aa.l&&z2.l<=bb.l)abort=true;
    }
    void complete(I cost,const Vec& beta,int touched){
        Vec v=matvec(res[S].C,beta,touched);
        I u0=pos(dotI(beta,R,touched));
        for(int k=2;k<=cutoff+1&&!abort;++k){
            I j=weight(k),K=pos(1-cost-square(j));
            if(!K.h)return;
            I x=r*root(K),y=t*root(K);
            I w0=h?j/2:I(0);
            for(int l=2;l<=cutoff+1&&!abort;++l){
                I u=pos(u0+A.z*weight(l))/A.A[i];
                if(u.l>=x.h)break;
                for(int q=2;q<=cutoff+1&&!abort;++q){
                    I w=pos(w0+weight(q))/B;
                    if(w.l>=y.h)break;
                    bridge(K,v,j,u,w);
                }
            }
        }
    }
    void enumerate(size_t group,I cost,Vec& beta,int touched){
        if(abort||cost.l>=unit)return;
        if(++work>650){abort=true;return;}
        const auto& parts=res[S].parts;
        if(group==parts.size()){complete(cost,beta,touched);return;}
        enumerate(group+1,cost,beta,touched);
        EACH(k,parts[group]){
            if(abort)return;
            for(int l=3;l<=cutoff+1;++l){
                I f=weight(l);
                I P=cost+res[S].C[k][k]*square(f);
                if(P.l>=unit)break;
                beta[k]=f;
                enumerate(group+1,P,beta,touched|bit(k));
                if(abort)return;
            }
            beta[k]=0;
        }
    }
    bool search(){
        if(!valid)return false;
        ++hg_planes;
        Vec beta{};
        enumerate(0,0,beta,0);
        if(abort){++hg_giveup;return false;}
        ++hg_strong;
        return true;
    }
    template<class Apply>void supports(Apply apply)const{
        // X_i is between J(a_lo) and a_hi. The minimum of the
        // height at the visible end, over a, is concave in X_i.
        I x0=j_lower(a.lo()),x1=a.hi();
        if(z1.l>aa.l&&z1.l<unit&&x1.l>x0.h+unit/4096){
            I slope=(1-root(pos(1-square(x1))))/(x1-x0);
            I scale=I(1)/z1;
            apply(scale*Form{1+slope*x0-root(pos(1-square(z1))),slope*U[i]});
        }
        if(z2.l>bb.l&&z2.l<unit){
            apply((I(1)/b)*Form{1-t*root(pos(1-square(z2))),(t*z2)*U[i]});
        }
    }
};
