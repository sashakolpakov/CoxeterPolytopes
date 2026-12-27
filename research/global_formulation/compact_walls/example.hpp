#pragma once
// A local lift from the independently stored H8 chamber. A successful
// regression has no bearing on exhaustiveness in another dimension.
// Independent angle enclosure for the geometric control, without the
// dyadic lookup table. Two half-angle reductions then the alternating
// series suffice for every nonnegative input in this regression.
inline I test_positive_turn(I x){
    for(int k=0;k<2;++k)x=x/(1+root(1+square(x)));
    I h=square(x),t=x,v=0;
    for(int k=0;k<14;++k){v+=t/(2*k+1);t=-t*h;}
    return 4*either(v,v+t/29);
}
inline void quotient_control(){
    long long total=0;
    for(int k=0;k<62;++k)for(int j=0;j<62;++j)for(i64 off:{-1,0,1}){
        i64 b=(1LL<<j)+off;
        if(b<=0)continue;
        for(i64 direction:{-1,1}){
            i64 a=direction*((1LL<<k)-off);
            i128 exact=fdiv(i128(a)*unit,b);
            if(exact>i128(1LL<<62)||exact<-i128(1LL<<62))continue;
            if(i128(grid_floor(a,b))!=exact)throw domain_error("inexact grid floor");
            ++total;
        }
    }
    for(int k=0;k<512;++k)for(int m:{k+2,k+514,k+2}){
        I v=cos_label(m),z=compute_cos_label(m);
        if(v.l!=z.l||v.h!=z.h)throw domain_error("lost label");
    }
    cout<<"GRID_CONTROL "<<total<<" exact divisions and 1536 cosine checks"<<endl;
}
inline void arc_control(){
    quotient_control();
    int tried=0,strict=0;
    for(I c:{I(0),cosines[3],cosines[4],cosines[5]}){
        for(int i=1;i<16;i+=2)for(int j=0;j<=15;j+=2)for(int k=0;k<=15;k+=3){
            I u=fracI(j,16),v=fracI(k,16),z=fracI(i,16);
            I H2=square(z)+(square(u)+2*c*u*v+square(v))/(1-square(c));
            if(H2.h>=unit)continue;
            I re=u*v-c*square(z);
            I im=z*root((1-square(c))*H2);
            if(im.l<=0)throw domain_error("angle scale");
            I theta=bound_pi()/2;
            if(re.l>=0)theta-=test_positive_turn(re/im);
            else if(re.h<=0)theta+=test_positive_turn(-re/im);
            else continue;
            for(int count=0;count<=2;++count)for(int moved=0;moved<2;++moved){
                ArcBound p=one_arc(c,moved?.3:z.mid(),moved?.26:u.mid(),moved?.17:v.mid(),count);
                I w=p.slope*z-p.a*u-p.b*v-p.intercept,b=z*theta;
                if(w.l>b.h)throw domain_error("angle lower bound failed");
                strict+=w.h<=b.l;
                ++tried;
            }
        }
    }
    cout<<"ANGLE_FIXTURES "<<tried<<" separated "<<strict<<endl;
    if(!strict||tried<500)throw domain_error("too few angle tests");
}
inline void check_example(const vector<int>& live){
    assert(n==8&&!use_face&&!use_cap&&!simple_faces&&energy_limit==10000);
    auto diagram=[](initializer_list<array<int,3>> bonds,bool forbidden){
        Forbidden a;a.full=bit(n+2)-1;int m=2;
        for(auto [i,j,k]:bonds){
            if(i==n&&j==n+1)m=k;
            a.bond(i,j,k);
        }
        assert(a.bad(m)==forbidden);
    };
    arc_control();
    {
        I full=I::raw(0,unit),crossed=full;
        crossed.l=60672590742LL;crossed.h=60649134695LL;
        if(cross_interval(full,crossed)||cross_interval(crossed,full))
            throw domain_error("empty interval admitted");
        I a=I::raw(0,unit/2),b=I::raw(unit/2,unit);
        if(!cross_interval(a,b)||a.l!=unit/2||a.h!=unit/2)
            throw domain_error("endpoint lost");
        cout<<"INTERVAL_CAP_CONTROL 2 empty 1 endpoint"<<endl;
    }
    diagram({{n,n+1,3},{n,0,3},{n+1,0,3}},true);
    diagram({{n,n+1,3},{n,0,3},{n+1,0,4}},false);
    diagram({{n,n+1,6},{n,0,3}},true);
    diagram({{n,n+1,4},{n,0,3},{0,1,4}},true);
    diagram({{n,n+1,4},{n,0,3},{0,1,3},{0,2,3}},true);
    diagram({{n,n+1,4},{n,0,3},{0,1,3},{n+1,2,3}},true);
    diagram({{n,n+1,4},{n,0,3},{n+1,2,3}},false);
    cout<<"INDUCED_TESTS 7"<<endl;
    Vec xi{};
    AXIS(i){
        i64 x;if(!(cin>>x)||x<0||x>=unit)throw invalid_argument("old height");
        xi[i]=I::raw(x,x+1);
    }
    int amount=0,covered=0;cin>>amount;
    List ws;
    for(int j=0;j<amount;++j){
        int mask; i64 y;
        cin>>mask>>y;
        Marks m{};
        AXIS(i)if(!(cin>>m[i]))throw invalid_argument("fixture row");
        assert(mask&&!(covered&mask));covered|=mask;
        const Profile* found=nullptr;
        I interval=y<0?I(1):I::raw(y,y+1);
        for(int k:live){
            auto& a=cells[k].w;
            if(a.mask==mask&&a.p->m==m&&a.p->dotted==(y>=0)&&
                    interval.h>=a.y.l&&interval.l<=a.y.h)found=a.p;
        }
        if(!found)throw domain_error("actual opposite lost in initial pricing");
        ws.emplace_back(*found,interval);
    }
    if(covered!=all||!contract(ws))throw domain_error("real lift failed contact tests");
    {
        int old=linkage;
        linkage=4;
        if(!all_links(ws))throw domain_error("failed actual simple bonds");
        for(int cycle=0;cycle<2;++cycle){
            MildContacts trial;
            int test=0;
            for(int i=n;i<n+3;++i){
                test|=bit(i);
                for(int j=n;j<i;++j)trial.join(j,i,cycle||j+1==i);
            }
            trial.extra=test;
            if(trial.clique(0,test,0)==bool(cycle))throw domain_error("missed cycle in three walls");
        }
        if(!many_calls||!many_blocks)throw domain_error("unexercised simple bonds");
        cout<<"MANY_LIFT "<<many_calls<<" checks "<<many_blocks<<" sets"<<endl;
        linkage=old;
    }
    auto check=[&](const Data& d,string stage){
        Vec X{},normal{};
        if(d.impossible||d.exclude(nullptr,nullptr,&X,nullptr,&normal))throw domain_error(stage+" rejects a known vertex");
        AXIS(i)if(xi[i].l>normal[i].h||xi[i].h<normal[i].l)
            throw domain_error(stage+" loses an old wall height");
        Vec actual=matvec(U,xi);
        AXIS(i)if(actual[i].l>X[i].h||actual[i].h<X[i].l)
            throw domain_error(stage+" loses an axis from the cap");
        for(auto w:ws)if(!cut_chart(X,w))
            throw domain_error(stage+" rejects a known parameter");
        for(int i=0;i<d.size();++i){
            I h=0;
            AXIS(j)h+=I::exact(d.rows[i*(n+1)+j])*xi[j];
            if(h.h<d.rows[i*(n+1)+n]){
                cerr<<stage<<" row "<<i<<" left "<<h<<" right "<<I::exact(d.rows[i*(n+1)+n])<<endl;
                throw domain_error("real vector lost");
            }
        }
    };
    {
        long long saved=foot_prices;
        Data marks;
        marks.basics(false);
        int count=0;
        for(auto& w:ws)if(w.p->dotted){
            // A triangular contact can lower the cap on just the new
            // wall. The old height in this two-variable LP is independent.
            DottedPrice check_one(*w.p,w.y,1);
            I alpha=fracI(1,2);
            if(check_one.support(alpha,1,0,1,fracI(1,10)).h<unit)
                throw domain_error("old height received a one-wall cap");
            for(I y:{w.y,I::raw(0,w.p->zmax.h)}){
                DottedPrice(*w.p,y,1).add(marks,y,w.minJ,4);
                ++count;
            }
        }
        if(!count||foot_prices==saved)throw domain_error("missing disjoint test");
        check(marks,"both feet and the same distance");
        cout<<"DOTTED_PRICE_CONTROL "<<count<<" ranges "<<foot_prices-saved<<" rows separate caps"<<endl;
    }
    // In the tangent space supplied by the example take a synthetic
    // orthogonal pair of type I2(7). Its old triangle itself must
    // survive the check at p. No higher-dimensional realization assumed.
    {
        Star start(List{});
        Index ids{};AXIS(i)ids[i]=i;
        Shift here(start,ids);
        if(!here.valid)throw domain_error("missing old frame");
        I prior_s=triangle_s,c=cos_label(7);
        I b=fracI(1,4)/(1-square(c));
        triangle_s=root(b-1);
        I price=here.seven_step();
        I expected=triangle_s/(c*root(b));
        if(price.l>expected.h||price.l+1000<expected.l)
            throw domain_error("discarded the common triangle");
        // Removing the old centre in this algebraic test by changing
        // the distance exercises the contact test on every alternative.
        here.time=fracI(11,10);
        I other=here.seven_step();
        if(other.l<=price.h)throw domain_error("contact did not raise the step");
        {
            int old_arm=arm_prices,old_fold=fold,old_vertical=vertical;
            arm_prices=2;fold=7;vertical=1;here.time=1;
            I m=hidden_price(here);
            if(m.l>expected.h||m.l+1000<expected.l)throw domain_error("triangle price overreach");
            // Test all finite contacts below the tail against the old
            // axes, using the squared coefficients in the opposite order.
            int checks=0;
            for(int i=3;i<=7;++i)for(int j=2;j<=i;++j){
                I u=cosines[i],v=cosines[j];
                HiddenArm shape(u,v,c,fracI(973,1000));
                I R=(square(u)+square(v)+2*c*u*v)/(1-square(c));
                I w=(v+c*u)/root(1-square(c));
                I g=shape.B-R,h=shape.A2-square(w);
                if(g.h<0||g.l>0||h.h<0||h.l>0)throw domain_error("hidden coefficients");
                ++checks;
            }
            HiddenArm heavy(cosines[4],0,c,fracI(973,1000));
            I s=root(heavy.B-1);
            I pure=heavy.price((s/root(heavy.A2)).lo(),s,true);
            if(!arm_caps||pure.l<fracI(93,100).l)throw domain_error("hidden wall cap");
            I key=0,ordinary=hidden_price(here,&key);
            if(ordinary.l!=m.l||key.l<ordinary.l||key.h>unit)
                throw domain_error("hidden endpoint lost in return computation");
            I actual=(s/root(heavy.A2)).lo(),k=heavy.difference(actual,0);
            I y=root(pos(1-fracI(max(8000,prior),10000)));
            I rho=root(pos(1-square(actual)));
            I H=(y+rho*root(fracI(1,5)))/actual;
            if(k.l<=actual.l||(H-y).l>root(pos(1-square(k))).h)
                throw domain_error("hidden return price");
            cout<<"ARM_DELTA 1 old triangle 1 double bond"<<endl;
            here.time=fracI(11,10);I raised=hidden_price(here);
            if(raised.l<=m.h||!arm_rejected)throw domain_error("missing hidden contacts");
            cout<<"HIDDEN_PAIR "<<checks<<" shapes "<<arm_trials<<" tests "<<arm_rejected
                <<" discarded "<<arm_caps<<" cap checks"<<endl;
            arm_prices=old_arm;fold=old_fold;vertical=old_vertical;
            // Algebraic positive tests. Append a formal I2(7) to the
            // actual visible Gram, and use a pure opening on a chosen
            // visible axis. No ten-dimensional chamber is postulated.
            int old_ends=triangle_ends;triangle_ends=3;
            int count_end=0,high=0,marked=0,stages=0;
            for(int h=0;h<2;++h){
                TriangleEnd corner(h);
                for(int i=0;i<n;++i){
                    Profile spec;spec.anchor=i;spec.dotted=true;
                    if(!spec.prepare())throw domain_error("synthetic perpendicular opening");
                    Wall W(spec,fracI(1,128));
                    if(!W.possible)throw domain_error("synthetic visible parameter");
                    List walls{W};
                    I price=corner.step(walls,walls[0],i);
                    Vec input{};
                    input[i]=fracI(94,100)/roots[i];
                    Vec position=matvec(C,input);
                    Data rows;
                    corner.impose(rows,walls,position,dotI(position,input));
                    if(rows.impossible)throw domain_error("triangle end rows");
                    for(int u=0;u<rows.size();++u){
                        I left=0;
                        AXIS(z)left+=I::exact(rows.rows[(n+1)*u+z])*input[z];
                        if(left.h<rows.rows[(n+1)*u+n])throw domain_error("triangle supporting row");
                        ++stages;
                    }
                    for(int k=0;k<4;++k){
                        I d0=k==3?fracI(1,2):I(0),d1=k==2?fracI(1,2):I(0);
                        I g=k==0?fracI(17,16):k==2?I(0):fracI(1,2);
                        I s=corner.min_time(d0,d1,g);
                        I A=root(pos(square(s)+1-corner.added(d0,d1)));
                        if(A.l<roots[i].h)continue;
                        I p=corner.C0*s-corner.offset(d0,d1);
                        if((p*W.s-A*W.A[i]).l<W.z.h)continue;
                        I t=s/A;
                        if(price.l>t.h)throw domain_error("triangle end rejects step");
                        if(t.h>=corner.target.l||!corner.options[i].complete)continue;
                        ++count_end;if(!k)++high;if(k==2)++marked;
                    }
                }
            }
            if(!high||!marked||!stages)throw domain_error("missing triangle end test");
            cout<<"TRIANGLE_ENDS "<<count_end<<" steps "<<high<<" disjoint "<<marked
                <<" returning "<<stages<<" rows"<<endl;
            triangle_ends=4;
            {
                TriangleEnd left(0),right(1);
                I sw=left.switch_floor(),ch=cosines[7]/root(fracI(3,4));
                I test=(1+ch)*fracI(1,2)/ch;
                if(square(sw).l>test.h||sw.l<fracI(990,1000).l||
                   (left.S0/left.C0).l<=root(fracI(1,5)).h)
                    throw domain_error("base length or angle");
                StepPattern pat;pat.k=1;
                I d=fracI(1,2),u=left.min_time(0,0,d);
                TriangleEnd::Offer candidate{pat,u,1,0,0,0,0,d};
                I bound;
                if(!left.both(right,candidate,u,bound))throw domain_error("common end return");
                I true_end=right.min_time(0,d,0)/root(square(u)+1);
                if(bound.l>true_end.h||true_end.h-bound.l>unit/1000000)
                    throw domain_error("common end price");
                candidate.g=d;
                if(right.added(d,d).h<unit)throw domain_error("common flat pair");
                int prices=0;
                for(int i=0;i<n;++i){
                    Profile spec;spec.anchor=i;spec.dotted=true;
                    if(!spec.prepare())throw domain_error("strip fixture opening");
                    List walls{Wall(spec,fracI(1,128))};
                    auto& W=walls[0];
                    W.s=fracI(7,10);W.A[i]=1;
                    I z=left.transverse(right,walls,W,i),target=W.s*right.C0;
                    if(z.l>target.h||target.h-z.l>unit/1000000)
                        throw domain_error("common old endpoint price");
                    ++prices;
                }
                cout<<"TRIANGLE_STRIP "<<prices<<" common axes 1 return 1 switch"<<endl;
            }
            {
                // Equal projections on the dihedral pair, with a
                // known affine offset in a real visible unit direction.
                Vec at{};at[0]=fracI(9,10)/roots[0];
                Vec x=matvec(C,at);I norm=dotI(at,x);
                I t0=fracI(31,100)*root((1+cosines[7])/2);
                TriangleSupport pair(at);
                pair.offer(0,Form{t0+fracI(9,10),U[0]});
                pair.offer(1,Form{t0,{}});
                Data rows;pair.combine(rows,x,norm);
                for(int h:{0,1}){
                    TriangleEnd r(h);
                    I b=r.S0/r.C0;
                    for(I a:{fracI(7,10),fracI(97,100)}){
                        I test=tri_switch(a,r.C0);
                        I same=a*r.C0;
                        I sw=root((1+I(1)/r.C0)*fracI(1,2));
                        if(test.l>min(same.h,sw.h)||test.l<min(same.l,sw.l)-8)
                            throw domain_error("triangle base tangent");
                        triangle_base(rows,x,norm,test,0);
                        // Both feet are feasible in the model Lorentz frame.
                        I t=a,u=b;
                        if((square(a)+square(b)).l>unit)u=(1-square(a))/b;
                        if((square(t)+square(u)).h>unit||(t*a+u*b).l>unit)
                            throw domain_error("triangle first foot");
                        if((square(a)+square(b)).l>unit)t=(1-square(b))/a;
                        if((square(t)+square(b)).h>unit||(t*a+square(b)).l>unit)
                            throw domain_error("triangle second foot");
                    }
                }
                cout<<"TRIANGLE_BASE 2 ends 2 choices 8 feet"<<endl;
                for(int i=0;i<rows.size();++i){
                    I left=0;
                    AXIS(k)left+=I::exact(rows.rows[(n+1)*i+k])*at[k];
                    if(left.h<rows.rows[(n+1)*i+n])throw domain_error("joint triangle inequality");
                }
                if(rows.impossible||!rows.size())throw domain_error("triangle cone test");
                I t=fracI(19,20),z=root(pos(1-square(t)));
                I floor=triangle_return(t,1,0,0,0,0,nullptr);
                I value=t-z*fracI(55,100);
                if(floor.l<=t.h||(root(pos(1-square(floor)))+floor*value).h<unit)
                    throw domain_error("triangle tangent cap");
                I y=triangle_return(t,fracI(3,4),fracI(1,2),0,0,0,nullptr);
                if(y.l<t.l||y.h>unit)throw domain_error("triangle attached return");
                cout<<"TRIANGLE_JOINT "<<rows.size()<<" rows 2 returns"<<endl;
            }
            {
                // Append a hidden pair to each axis of the genuine Gram.
                // At a small positive determinant a right-angled bridge
                // has two dotted missing products. It must be retained.
                int kept=0,cut=0,rows=0,positive=0;
                for(int h:{0,1})AXIS(i){
                    TriangleEnd side(h);
                    I b=side.S0/side.C0;
                    Profile spec;spec.anchor=i;spec.dotted=true;
                    if(!spec.prepare())throw domain_error("transverse control opening");
                    List ws{Wall(spec,fracI(1,128))};
                    auto& A=ws[0];
                    A.beta={};A.A[i]=1;
                    for(int choice:{0,1}){
                        I determinant=choice?square(b)*(1-square(c))/square(fracI(3,5)):fracI(1,700);
                        I a=root(pos(1-square(b)+determinant));
                        A.s=a;A.z=root(pos(1-square(a)));
                        HiddenGap step(ws,A,h,i,a,b);
                        if(!step.valid)throw domain_error("missing plane for bridge control");
                        Vec zero{};
                        bool ok=step.viable(1,zero,0,0,0);
                        if(!choice){
                            if(!ok||step.search())throw domain_error("lost a perpendicular bridge");
                            ++kept;
                            continue;
                        }
                        if(ok)throw domain_error("undetected gap in the contact spectrum");
                        ++cut;
                        if(!step.search())continue;
                        step.supports([&](Form u){
                            // X=a and Y=b are the coordinates of the
                            // two separate axial upper endpoints.
                            Vec f{};f[i]=a/roots[i];
                            if(u.eval(f).l>b.h)throw domain_error("gap control height");
                            ++rows;
                        });
                        I d=fracI(1,4),w=fracI(1,5),K=fracI(3,4);
                        I L=a*d+b*w;
                        I s=(L+root(square(L)+determinant*(K-square(d)-square(w))))/determinant;
                        I V=a*s-d,D=b*s-w;
                        I r=root(1-square(a)),t=root(1-square(b));
                        I x=(s-a*V)/(r*D),y=(s-b*D)/(t*V);
                        I l1=(r/b*w+a*d/r)/root(K-square(d/r));
                        I l2=(t/a*d+b*w/t)/root(K-square(w/t));
                        I z1=orthogonal_advance(r/b,l1),z2=orthogonal_advance(t/a,l2);
                        if(z1.l>x.h||z2.l>y.h||x.h-z1.l>unit/100000||y.h-z2.l>unit/100000)
                            throw domain_error("bridge price misses the direct tangent");
                        ++positive;
                    }
                }
                if(!kept||!cut||!positive||!rows)throw domain_error("incomplete gap control");
                cout<<"GAP_CONTROL "<<kept<<" perpendicular "<<cut<<" separated "
                    <<positive<<" mixed "<<rows<<" supports"<<endl;
            }
            triangle_ends=old_ends;
        }
        triangle_s=prior_s;
        cout<<"DIHEDRAL_STEP_CONTROL "<<price<<" raised "<<other<<endl;
    }
    {
        // Check both height caps and the changed unit scales before
        // applying a supporting direction on the removed span.
        long long trials=0;int positive[3]{};
        for(int dim:{9,10})for(I g:{cosines[3],cosines[4],cosines[5],fracI(9,8),fracI(3,2),I(3)}){
            int kind=g.h>unit?2:g.l>cosines[3].h?1:0;
            for(I a:{I(0),I(1),root(2),I(2)})for(I b:{I(0),I(1),root(2),I(2)}){
                if(!(a.h+b.h))continue;
                I cap=ambient_allowance(a,b,g,1,dim);
                for(int i=0;i<=17;++i)for(int j=0;j<=17;++j){
                    I x=fracI(i,32),y=fracI(j,32);
                    if(g.h<unit){
                        I target=(kind==0?fracI(49,80):dim==9?fracI(1,5):fracI(3,20));
                        if((square(x)+square(y)+2*g*x*y).h>(target*(1-square(g))).l)continue;
                    }else{
                        I r=root(pos(square(g)-1));
                        if((g*x+y).h>r.l||(g*y+x).h>r.l)continue;
                    }
                    ++trials;if(i&&j)++positive[kind];
                    if((a*x+b*y).l>cap.h)throw domain_error("short pair support");
                }
            }
        }
        for(int t:positive)if(!t)throw domain_error("empty disjoint support");
        cout<<"RESTORED_PAIR_CONTROL "<<trials<<" heights "<<positive[0]<<"/"<<positive[1]<<"/"<<positive[2]<<endl;
    }
    {
        int saved=fold;I old_triangle=triangle_s;
        int done=0,tail=0,triangles=0;
        int paired=0,forced=0,triangular=0;
        for(fold=1;fold<=4;++fold){
            initialize_lifts();
            int rank=fold==1?4:fold;
            for(int i=0;i<rank;++i)for(int j=0;j<rank;++j){
                I product=deleted_entry(i,j);
                for(int k=0;k<rank;++k)if(k!=i){
                    if(fold==1){
                        if(i==3||k==3)product-=deleted_entry(k,j)/2;
                    }else if(abs(k-i)==1){
                        I a=max(k,i)==rank-1?cos_label(4):cos_label(3);
                        product-=a*deleted_entry(k,j);
                    }
                }
                I target(i==j);
                if(product.l>target.h||product.h<target.l)
                    throw domain_error("wrong inverse on removed span");
            }
            for(int j=0;j<classes;++j)for(int k=0;k<classes;++k){
                if(j&&k){
                    I value=deleted_entry(deleted_node(j),deleted_node(k))/4;
                    if(value.l>correction[j][k].h||value.h<correction[j][k].l)
                        throw domain_error("inconsistent projection correction");
                    if(j==k){
                        I q=1-value;
                        if(q.l>norm_factor[j][j].h||q.h<norm_factor[j][j].l)
                            throw domain_error("inconsistent projected length");
                    }
                }
                for(I g:{I(0),cos_label(3),cos_label(4),cos_label(7),cos_label(10),
                        cos_label(cutoff+1),fracI(9,8),I(7)}){
                    I G=(g+correction[j][k])/norm_factor[j][k];
                    if(G.l<=unit)continue;
                    I rho=fracI(1,4),D=2,c=fracI(2,3);
                    I y=I(1)/(G+rho),band=I::raw(0,unit);
                    int choices=bit(classes)-1;
                    if(!lift_window(band,choices,k,rho,D,c,false)||
                       !(choices&bit(j))||band.l>y.h||band.h<y.l)
                        throw domain_error("lost a projected reciprocal");
                    I P=fracI(1,2),z=fracI(3,4),L=fracI(1,5),b=L+G*z;
                    I s=(P+b*y)/root(D-c*square(y));
                    I R=D*square(s)-square(P),A=c*square(s)+square(b),B=P*b;
                    if(positive_root(A,B,R,false)>y.h||positive_root(A,B,R,true)<y.l)
                        throw domain_error("lost a lifted pair root");
                    SecondLift::list.prepare();
                    for(I u:{y.hi(),fracI(1,1)}){
                        I gap=s*root(pos(D-c*square(u)))-P-L*u;
                        I ask=SecondLift::list.next(j,bit(k),gap,z*u,0);
                        if(ask.l>G.h||lifted_root_upper(D,c,s,P,L,z,ask,u.h)<y.l)
                            throw domain_error("second lift discarded a true contact");
                        I need=SecondLift::list.next(j,bit(k),1-rho*u,u,1);
                        if(need.l>G.h)throw domain_error("second lift changed a disjoint label");
                        if(ask.l>unit)++forced;
                        ++paired;
                    }
                    ++done;if(g.l>unit)++tail;
                }
            }
        }
        fold=7;
        I cos7=cos_label(7);
        triangle_s=root(fracI(1,4)/(1-square(cos7))-1);
        for(I g:{cos_label(4),cos_label(6),cos_label(7),fracI(3,2),I(4)}){
            I D=2,c=fracI(2,3),b=square(triangle_s);
            I y=root((b*D)/(square(g)+b*c)),band=I::raw(0,unit);
            if(y.h>=unit)continue;
            int choices=1;
            if(!lift_window(band,choices,0,0,D,c,true)||band.l>y.h||band.h<y.l)
                throw domain_error("lost a triangular opening");
            Index id{};AXIS(j)id[j]=j;
            Star basis(List{});Shift start(basis,id);
            StepPattern p;p.k=c;
            int saved=second_lifts;second_lifts=4;
            SecondLift lift(start,0,p);lift.D=D;
            i64 v=lift.limit(y.h,0);
            if(v<y.l)throw domain_error("second lift discarded the third wall");
            second_lifts=saved;++triangular;
            ++triangles;
        }
        if(!paired||!forced||!triangular)throw domain_error("second lift control");
        cout<<"SECOND_SPECTRUM "<<paired<<" alternatives "<<forced<<" separated "
            <<triangular<<" triangles"<<endl;
        if(!done||!tail||!triangles)throw domain_error("missing reciprocal tests");
        cout<<"LIFT_WINDOW_CONTROL "<<done<<" contacts "<<tail<<" disjoint "<<triangles<<" triangular"<<endl;
        fold=saved;triangle_s=old_triangle;initialize_lifts();
    }
    {
        int saved=pieces;pieces=4;
        // Two orthogonal unit vectors with a budget of .09 in the
        // second direction. The support of their sum lies in (1.24,1.30).
        i128 len=100*100*unit;
        if(!split_support(len,len,130,10000,9100,10000)||
           split_support(len,len,124,10000,9100,10000)||
           !split_support(len,len,130,10000,0,900)||
           split_support(len,len,124,10000,0,900)||
           split_support(len,len,130,10000,100,9900)||
           !split_support(len,len,142,10000,100,9900)||
           split_support(0,len,30,10000,9100,10000))
            throw domain_error("two block support endpoints");
        Mat identity{};
        for(int i=0;i<=n;++i)identity[i][i]=1;
        WholePrice lp(n,n+1,identity,9100,10000);
        Vec price{};price[0]=1;price[n]=1;
        lp.add(price,fracI(13,10));
        auto calls=block_proposals;
        if(!lp.exclude(2)||calls==block_proposals)throw domain_error("missing block proposal");
        lp.rows[n+1]=fracI(124,100).l;
        Vec x{};x[0]=fracI(956,1000);x[n]=fracI(29,100);
        lp.check(x);
        if(lp.exclude(2))throw domain_error("admissible block pair lost");
        int j=-1;AXIS(i)if(i&&!G[i][0].h&&!G[i][0].l)j=i;
        if(j<0)throw domain_error("missing orthogonal fixture");
        // Projection off node j in the actual incident Gram.
        Mat rem{};
        AXIS(i)AXIS(k)rem[i][k]=G[i][j]*G[j][k];
        BlockPrice block(rem,fracI(9,100));
        array<i128,N+1> c{};
        c[0]=c[j]=100;c[n]=130;
        if(!block.reject(c,10000))throw domain_error("missed split price");
        c[n]=124;
        if(block.reject(c,10000))throw domain_error("incorrect split price");
        cout<<"ORTHOGONAL_PRICE_CONTROL 7 supports 2 programs 2 face prices"<<endl;
        pieces=saved;
    }
    // Check the rank two equations and proximity rules on an
    // orthogonal copy of the (2,3,7) triangle in the test frame.
    {
        int original_fold=fold;I original_s=triangle_s;
        fold=7;norm_factor[0][0]=1;correction[0][0]=0;
        I c=cos_label(7),s=root(1-square(c));
        triangle_s=root(fracI(1,4)/square(s)-1);
        Marks empty{};
        WholeFrame local(n,G,C,empty);
        WholePrice rows(n,n+2,local.gram,0,10000);
        local.basics(rows,true);
        WholeWall e=local.triangle();
        local.impose(rows,e,true);
        Vec point{};
        point[n]=point[n+1]=fracI(31,100)*s/(1+c);
        auto saved_size=rows.rows.size();
        local.hidden_shell(rows,9917,9100);
        rows.check(point);
        cout<<"REMOVED_NORM_CONTROL "<<(rows.rows.size()-saved_size)/(rows.d+1)<<" inequalities"<<endl;
        rows.rows.resize(saved_size);
        if(rows.exclude(2))throw domain_error("arithmetic triangle lost in pressure test");
        int comparisons=0;
        for(I time:{I(1),fracI(23,20),fracI(3,2),I(2),I(3)}){
            for(int h=0;h<2;++h){
                I w=triangle_shadow(time,h);
                I expected=WholeFrame::step(e.time*time,e.v[n+h]/local.length[n+h]);
                if(w.l>expected.l+500||expected.l>w.l+500)
                    throw domain_error("triangle shadow scale");
                ++comparisons;
            }
        }
        // Synthetic visible unit walls at fixed products with d. Choose
        // F(w)=1/16. Test only the stated two-wall and norm inequalities.
        int checked=0;
        for(I g:{cos_label(4),fracI(11,10)}){
            I time=g/triangle_s,spatial=root(1+square(time));
            I visible=(time-fracI(1,16))/spatial;
            Vec h{},supp=3*U[0];
            h[0]=visible/roots[0];
            I value=triangle_s-root(deleted_entry(0,0))*fracI(31,200);
            if(value.l<=visible_cost(fracI(4,5)).h)throw domain_error("wrong erased minimum");
            if(g.h<unit){
                if((square(value)+value*g/8+fracI(1,256)).h>=((1-square(g))/5).l)
                    throw domain_error("multiple pair input");
            }else{
                if((value*g+fracI(1,16)).h>=root(square(g)-1).l||
                   (value+g/16).h>=root(square(g)-1).l)throw domain_error("two feet input");
            }
            Data cut;
            triangular_prices(cut,time,spatial*U[0],1,fracI(4,5),&supp,9);
            if(cut.impossible||cut.size()<2)throw domain_error("erased price absent");
            for(int j=0;j<cut.size();++j){
                I y=0;
                AXIS(i)y+=I::exact(cut.rows[j*(n+1)+i])*h[i];
                if(y.l<cut.rows[j*(n+1)+n])throw domain_error("invalid erased height bound");
                ++checked;
            }
        }
        Data excluded;
        triangular_prices(excluded,cos_label(40)/triangle_s,U[0],1,fracI(4,5));
        if(!excluded.impossible)throw domain_error("large angle interval retained");
        cout<<"TRIANGLE_PRICE_CONTROL "<<checked<<" rows and one excluded contact"<<endl;
        fold=original_fold;triangle_s=original_s;
        cout<<"TRIANGLE_BLOCK_CONTROL "<<comparisons<<" steps "<<rows.size()<<" rows"<<endl;
    }
    // An actual D4 face through this H8 maximum. Use the supplied
    // numbering, recover the three attachment classes from the branch
    // and invert the projection for every old and new incident pair.
    {
        int k=0;AXIS(i)if(countbits(graph[i])==3)k|=bit(i);
        if(countbits(k)!=1)throw domain_error("control needs the old branch");
        int t=first(k),S=k|graph[t];
        int old=fold;fold=1;initialize_lifts();
        Marks index{};int used=0;
        EACH(i,graph[t])index[i]=++used;
        int type[XN]{},total=0;
        I scale[XN]{};Vec beta[XN]{},clear[XN]{};
        int corrections=0,seen=0;
        Star original(ws);
        int ids[XN]{};
        for(int a=0;a<original.total;++a){
            if(a<n?(S&bit(a)):!(ws[a-n].mask&~S))continue;
            int r=total++;ids[r]=a;
            EACH(i,S){
                I v=beta[r][i]=original.angles[a][i];
                if(!v.h)continue;
                if(type[r]||!index[i])throw domain_error("ambiguous D4 extension");
                type[r]=index[i];++corrections;
            }
            clear[r]=matvec(res[S].C,beta[r],S);
            I norm=square(original.z[a])-dotI(beta[r],clear[r],S);
            if(norm.l<=0)throw domain_error("nonpositive projected side");
            scale[r]=root(norm);
            for(int j=0;j<r;++j){
                I z=scale[r]*scale[j];
                I h=original.angles[a][ids[j]]+dotI(beta[r],clear[j],S);
                if(!may_lift(type[r],type[j],h,z))throw domain_error("lost projected contact");
                if(!fork_contact(type[r],type[j],h,z,h.h<z.l))
                    throw domain_error("lost actual D4 pair");
                ++seen;
            }
        }
        {
            // Measure the removed norm and the two actual unit heights.
            // Use only these measurements on the H8 section.
            I room=root(pos(dotI(xi,matvec(res[S].C,xi,S),S)));
            int prices=0;
            auto normal=[&](int h){
                int a=ids[h];
                return (original.s[a]-dotI(original.v[a],xi))/original.z[a];
            };
            auto project=[&](int h){
                int a=ids[h];
                return (original.s[a]-dotI(original.v[a],xi)+dotI(clear[h],xi,S))/scale[h];
            };
            for(int a=0;a<total;++a)for(int b=0;b<a;++b)
                for(auto [x,y]:{pair{1,0},pair{0,1},pair{1,1}}){
                    I u=I(x)/norm_factor[0][type[a]],v=I(y)/norm_factor[0][type[b]];
                    I cost=u*normal(a)+v*normal(b);
                    I limit=restored_support(u,v,type[a],type[b],cost,room);
                    if((x*project(a)+y*project(b)).l>limit.h)
                        throw domain_error("failed lifted pair bound");
                    ++prices;
                }
            if(!prices)throw domain_error("lifted pairs untested");
            cout<<"RESTORED_TURN_LIFT "<<prices<<" actual bounds"<<endl;
        }
        // Recover lengths and actual opening coordinates along all
        // four removed axes, in the chamber's own ordering.
        int restored_axes=0,reverse=0;
        EACH(k,S){
            int h=k==t?3:index[k]-1;
            Vec coeff{},projected_heights{},weights{};
            I D=deleted_entry(h,h);
            for(int j=0;j<total&&ids[j]<n;++j){
                int a=ids[j];
                weights[a]=scale[j];
                coeff[a]=clear[j][k]/scale[j];
                projected_heights[a]=(xi[a]+dotI(clear[j],xi,S))/scale[j];
            }
            EACH(i,all^S)EACH(j,all^S)
                D+=coeff[i]*coeff[j]*weights[i]*weights[j]*C[i][j];
            if(D.l>C[k][k].h||D.h<C[k][k].l)throw domain_error("hidden dual length");
            I value=dotI(res[S].C[k],xi,S);
            EACH(i,all^S)EACH(j,all^S)
                value+=coeff[i]*weights[i]*C[i][j]*weights[j]*projected_heights[j];
            I target=dotI(C[k],xi);
            if(value.l>target.h||value.h<target.l)throw domain_error("hidden dual height");
            ++restored_axes;
            for(int j=0;j<total;++j)if(ids[j]>=n){
                const Wall& w=ws[ids[j]-n];
                I a=type[j]?scale[j]*deleted_entry(h,type[j]-1)/(2*norm_factor[0][type[j]]):I(0);
                EACH(i,all^S)a+=coeff[i]*weights[i]*w.v[i];
                if(a.l>w.v[k].h||a.h<w.v[k].l)throw domain_error("hidden shadow scale");
                I u=a/roots[k];
                if(u.h>0&&w.s.h>0){
                    I y=I::exact(min({unit,(u.lo()/w.s.hi()).l,(w.s.lo()/u.hi()).l}));
                    if(dotI(U[k],xi).h<j_lower(y).l)throw domain_error("lost hidden shadow");
                }
                ++reverse;
            }
        }
        // Rebuild the original linear program in a block basis. Use
        // the actual eight-dimensional example without a higher-dimensional
        // height or radius premise, including for exterior-wall tests.
        {
            constexpr int size=4;
            Mat g{},c{};Marks labels{},order{};
            Vec point{};
            EACH(i,S){
                int k=i==t?3:index[i]-1;
                order[size+k]=i;point[size+k]=xi[i];
            }
            for(int i=0;i<size;++i){
                labels[i]=type[i];order[i]=ids[i];
                point[i]=(xi[ids[i]]+dotI(clear[i],xi,S))/scale[i];
                for(int j=0;j<size;++j){
                    I z=scale[i]*scale[j];
                    g[i][j]=(G[ids[i]][ids[j]]-dotI(beta[i],clear[j],S))/z;
                    c[i][j]=C[ids[i]][ids[j]]*z;
                }
            }
            WholeFrame f(size,g,c,labels);
            for(int i=0;i<8;++i){
                I actual=xi[order[i]],expected=dotI(f.old[i],point);
                if(actual.l>expected.h||actual.h<expected.l)throw domain_error("incorrect original height map");
                I y=dotI(U[order[i]],xi),v=dotI(f.direction[i],point);
                if(y.l>v.h||y.h<v.l)throw domain_error("incorrect original direction map");
                for(int j=0;j<8;++j){
                    I x=C[order[i]][order[j]],z=f.inverse[i][j];
                    if(x.l>z.h||x.h<z.l)throw domain_error("incorrect recovered ambient inverse");
                }
            }
            WholePrice program(size,8,f.gram,0,10000);
            f.basics(program,true);
            vector<WholeWall> lifted;
            for(int i=size;i<total;++i){
                int a=ids[i];Vec angles{};
                I weight=norm_factor[0][type[i]];
                for(int j=0;j<size;++j)angles[j]=(original.angles[a][ids[j]]+
                     dotI(beta[i],clear[j],S))/(weight*scale[j]);
                WholeWall w=f.recover(original.s[a]/weight,original.z[a],angles,type[i]);
                for(int j=0;j<8;++j){
                    I v=w.v[j],u=original.v[a][order[j]];
                    if(v.l>u.h||v.h<u.l)throw domain_error("incorrect recovered exterior");
                }
                for(auto& e:lifted){
                    I h;
                    if(!f.compatible(w,e,h))throw domain_error("false exterior incompatibility");
                    f.pair(program,w,e,h,true);f.release_both(program,w,e);
                }
                lifted.push_back(w);
                f.impose(program,w,true);
            }
            program.check(point);
            if(program.exclude(2))throw domain_error("block price at actual point");
            int confirmed=0,supports=0,full_ranges=0;
            for(int j=size;j<8;++j){
                f.generate(j);
                bool included=false;
                for(auto& w:ws)if(w.mask&bit(order[j])){
                    vector<WholeWall> others;
                    for(int i=size;i<total;++i)if(!(ws[ids[i]-n].mask&bit(order[j])))
                        others.push_back(lifted[i-size]);
                    for(auto& q:f.sites[j-size]){
                        if(q.dotted!=w.p->dotted)continue;
                        bool ok=true;
                        for(int l=0;l<8;++l){
                            if(j==l&&q.dotted)continue;
                            I a=w.beta[order[l]],b=w.z*(l==j?q.mu:q.b[l]);
                            if(a.l>b.h||a.h<b.l)ok=false;
                        }
                        if(!ok)continue;
                        I y=1;
                        if(q.dotted){
                            I range=I::raw(0,(I(1)/(1+q.rho)).h);
                            if(!f.trim(q,others,range)||range.l>w.y.h||range.h<w.y.l)continue;
                            y=both(range,w.y);
                            bool contained=false;
                            for(auto& piece:f.bands(q,others)){
                                if(piece.l<=w.y.h&&w.y.l<=piece.h)contained=true;
                            }
                            if(!contained)throw domain_error("lost disjoint union");
                            ++full_ranges;
                        }
                        WholeWall a;
                        if(!f.candidate(q,y,a))continue;
                        WholePrice test=program;
                        for(auto& e:others){
                            I h;
                            if(!f.compatible(a,e,h))throw domain_error("lost actual opening");
                            f.pair(test,a,e,h,true);f.release_both(test,a,e);++supports;
                        }
                        f.impose(test,a,true);
                        test.check(point);
                        if(test.exclude(2))throw domain_error("false angular block price");
                        included=true;break;
                    }
                }
                if(!included)throw domain_error("actual alternative missing in ambient coordinates");
                ++confirmed;
            }
            for(int i:{0,4}){
                WholePrice test=program;
                Vec e{};e[i]=1;
                test.add(e,fracI(11,10));
                if(!test.exclude(2))throw domain_error("failed test of block price");
            }
            int bands_tested=0;
            {
                Mat identity{};Marks zero{};
                for(int j=0;j<size;++j)identity[j][j]=1;
                WholeFrame synthetic(size,identity,identity,zero);
                WholeSite a{};a.h=size;a.k=1;a.dotted=true;
                I y=fracI(1,2);
                WholeWall w;
                if(!synthetic.candidate(a,y,w))throw domain_error("lost test opening");
                for(int m=3;m<=cutoff+3;++m){
                    I g=m<=cutoff+1?cos_label(m):m==cutoff+2?fracI(5,4):I(3);
                    WholeWall e;e.scale=1;e.time=g*y/w.time;
                    e.v[0]=e.beta[0]=e.row[0]=root(1+square(e.time));
                    bool good=false;
                    for(auto& range:synthetic.bands(a,{e}))
                        if(range.l<=y.l&&y.h<=range.h)good=true;
                    if(!good)throw domain_error("lost test contact band");
                    ++bands_tested;
                }
            }
            cout<<"DOMAIN_UNION_CONTROL "<<full_ranges<<" actual disjoint ranges "
                <<bands_tested<<" test contacts"<<endl;
            cout<<"BLOCK_HEIGHT_CONTROL "<<confirmed<<" axes "<<supports<<" contacts "
                <<program.size()<<" rows 2 exclusions"<<endl;
        }
        if(restored_axes!=4||reverse<4)throw domain_error("hidden-axis fixture incomplete");
        cout<<"HIDDEN_AXIS_CONTROL "<<restored_axes<<" lengths and heights "<<reverse<<" shadows"<<endl;
        if(corrections<2||seen<10)throw domain_error("control lacks lifted walls");
        {
            int missed=0,ok=0;
            for(int a=0;a<4;++a)for(int b=0;b<4;++b){
                for(int m=2;m<=10;++m){
                    I h=(cos_label(m)+correction[a][b])/norm_factor[a][b];
                    if(fork_null(a,b,m)){
                        if(!(h.l<=unit&&h.h>=unit)||fork_contact(a,b,h,1))
                            throw domain_error("failed null D4 test");
                        ++missed;
                    }else{
                        if(!fork_contact(a,b,h,1,h.h<unit))
                            throw domain_error("lost non-null D4 contact");
                        ++ok;
                    }
                }
            }
            if(missed!=9||ok!=135)throw domain_error("D4 test sizes");
            cout<<"STRICT_CONTACT_LIFT "<<seen<<" observed "<<missed
                <<" null "<<ok<<" retained"<<endl;
        }
        int count=0;
        for(fold=1;fold<=4;++fold){
            initialize_lifts();
            for(int a=0;a<classes;++a)for(int b=0;b<classes;++b){
                for(I g:{I(0),cos_label(3),cos_label(4),cos_label(5),I(2)}){
                    I h=(g+correction[a][b])/norm_factor[a][b];
                    if(!may_lift(a,b,h,I(1)))throw domain_error("lift inversion");
                    ++count;
                }
            }
            if(may_lift(1,0,cos_label(3),1))throw domain_error("impossible colour change");
            // Check an ambient label five which appears disjoint after projection.
            I restored=white_limit(bit(1),cos_label(5)/norm_factor[0][1],1);
            I bound=root((1-square(cos_label(5)))*(ambient()==9?fracI(1,5):fracI(3,20)));
            if(restored.h<bound.l||restored.h>bound.h+1000)throw domain_error("projected label five");
            if(white_limit(bit(1),I::raw(unit,2*unit),1).h<fracI(55,100).l)
                throw domain_error("uncertain ambient contact");
        }
        // The cap belongs to a unit in the original chamber. Check
        // the normalization separately from the measured H8 heights.
        {
            auto old_n=n,old_fold=fold;
            char old_family=family;bool old_near=near_diameter;
            n=5;fold=1;family='B';near_diameter=true;
            I limit=original_height();
            if(!marked_fork()||limit.l!=fracI(420,1000).l||limit.h!=fracI(420,1000).h)
                throw domain_error("wrong original height on a fork");
            if(contact_cap(I(0),1).h!=limit.h)throw domain_error("wrong white height");
            if(ambient_allowance(1,1,0,1,9).h!=(2*limit).h)
                throw domain_error("wrong pair price on a fork");
            for(int alias=0;alias<3;++alias){
                n=alias==0?6:5;fold=alias==1?2:1;near_diameter=alias!=2;
                if(marked_fork()||original_height().l!=fracI(11,20).l)
                    throw domain_error("unproved original height");
            }
            n=old_n;fold=old_fold;family=old_family;near_diameter=old_near;
            cout<<"ORIGINAL_FORK_LIFT 420/1000 and 3 other domains"<<endl;
        }
        cout<<"FACE_EXTENSION_CONTROL "<<total<<" normals "<<corrections<<" attachments "
            <<seen<<" contacts "<<count<<" inversion tests"<<endl;
        fold=old;classes=0;paint.fill(0);attached=0;
    }
    // Two overlapping outer approximations to the same true alternative.
    // The first encloses one coordinate tightly, the second another.
    {
        Vec X=matvec(U,xi);
        int i=0;
        AXIS(j)if(X[j].l>X[i].l)i=j;
        int j=(i+1)%n;
        if(X[i].l<unit/3||X[j].l<=0)throw domain_error("control needs two positive axes");
        List duplicate={ws[0],ws[0]},empty;
        vector<Vec> boxes(2);
        vector<Plane> caps(2);
        for(int k=0;k<2;++k){
            Vec a=10*U[i]+k*U[j];
            Data t;t.add(a,5*X[i].lo());
            Vec enclosure{};
            t.cap({1},enclosure,nullptr,&caps[k]);
            if(!caps[k].set()||dotI(caps[k].a,xi).h<caps[k].h.l)
                throw domain_error("invalid cap for the control");
            auto& b=boxes[k];
            b.fill(I::raw(0,unit));
            b[k?j:i].l=X[k?j:i].l;
        }
        CommonSupport test(duplicate,empty,caps,ws[0].mask,&boxes);
        Data mixed;int old=planes;planes=5;
        auto m=mixed_box_rows,a=adaptive_rows;
        test.mixed_boxes({0,1},mixed,{});
        test.price({0,1},mixed,{});
        if(mixed_box_rows<=m||adaptive_rows<=a)throw domain_error("untested mixed projections");
        check(mixed,"mixed support comparisons");
        planes=old;
        int both=0,count=0;
        auto ff_count=ff_orders,ff_test=ff_products,ff_old=ff_chords;
        // The secant identity works on every coordinate subspace. Choose
        // the floor from the measured lower endpoint of the left side.
        for(int S=1;S<all;++S)if(countbits(S)>=2&&countbits(S)<=4){
            I q=dotI(xi,matvec(C,xi))-dotI(xi,matvec(res[S].C,xi,S),S);
            if(q.l<=unit/100)continue;
            ThroughFace f(S,int(i128(q.l)*10000/unit));Data out;f.impose(out,X);
            check(out,"projected face secant");
            // Controls for both the hidden cap and the visible secant.
            // Increasing the hidden cap preserves the row directions.
            int lo=int(i128(q.l)*10000/unit);
            int b=10000-lo;
            for(int extra:{0,min(90,lo-1)}){
                Data test;
                auto p=regions.size(),r=through.size(),e=extra_prices.size();
                coordinate_budget(test,S,lo-extra,b+extra);
                auto& cap=regions.back();
                cap.price(test,matvec(C,xi));
                AXIS(i)cap.price(test,U[i]);
                through.back().impose(test,X);
                Vec held=matvec(U,xi);
                int saved_mul=multiply;multiply=1;
                PartialFrame support(held,xi,xi,S,through.back().floor);
                if(support.at_value.l>q.h||support.at_value.h<q.l)
                    throw domain_error("projected square mismatch");
                support.run(test,&through.back(),true);
                multiply=saved_mul;
                check(test,"other projected face and omitted norm");
                ++both;
                regions.pop_back();through.pop_back();
                if(pieces)extra_prices.pop_back();
                assert(p==regions.size()&&r==through.size()&&e==extra_prices.size());
            }
            ++count;
        }
        if(count<30)throw domain_error("missing projected face tests");
        if(ff_orders-ff_count!=both||ff_products-ff_test!=both||ff_chords-ff_old!=both)
            throw domain_error("missing partial norm test");
        cout<<"PARTIAL_FRAME_CONTROL "<<both<<" chords, orders and products"<<endl;
        cout<<"COMPANION_LIFT "<<both<<" caps and secants"<<endl;
        cout<<"DISJUNCTION_LIFT "<<mixed.size()<<" mixed rows "<<count<<" face secants"<<endl;
    }
    // Test the same code paths as family coverage. The pool here has
    // just the actual alternatives, so every restriction must retain them.
    domain_join=1;extension_price=3;
    window_steps=5;window_lower=4;favorites=5;
    normal_caps=1;
    edge_exchange=1;
    propagate=3;visible=1;boost=4;triples=5;spend=2;focused=1;
    tubes=2;
    {
        section_tests=3;
        Data known;
        if(section_cuts_at(known,ws)||!section_vertices)throw domain_error("unverified selected corner");
        check(known,"selected corner");
        cout<<"SECTION_LIFT "<<section_vertices<<" compared "<<known.size()<<endl;
        section_tests=0;
    }
    jump_steps=2;schur_gaps=2;
    try_recent=1;
    recent={0,0,0};
    {
        I x=fracI(1,512),v=fracI(1,200);
        Vec beta{};beta[0]=cosines[3];
        if(finite_band(v)||spherical_band(x,1,beta))
            throw domain_error("incorrect one-wall gap");
        beta[0]=cosines[6];
        if(!spherical_band(x,1,beta))throw domain_error("lost dihedral exception");
    }
    complements=2;linkage=3;radial=2;chart=3;hull=1;reach=16;memo=3;fast=11;
    strips=1;rounds=2;strong=1;tight=1;
    for(int a=0;a<amount;++a){
        List fixed{ws[a]},remaining;
        for(int b=0;b<amount;++b)if(a!=b)remaining.push_back(ws[b]);
        Data stage;
        if(!condition(fixed,remaining,all^ws[a].mask,stage))
            throw domain_error("condition rejects actual assignment");
        check(stage,"conditional");
        Data support;
        if(stage.exclude(nullptr,nullptr,nullptr,&support))
            throw domain_error("lost known support");
        check(support,"support");
        int mask=fixed.front().mask;
        for(auto& w:remaining)mask|=w.mask;
        if(mask!=all)throw domain_error("lost a known axis");
    }
    if(!reach_tests||!hull_rows||!requests)throw domain_error("untested conditional step");
    if(!relay_rows)throw domain_error("empty support");
    cout<<"PARENT_LIFT "<<relay_rows<<endl;
    cout<<"CONDITIONAL_LIFT support "<<reach_tests<<" hull "<<hull_rows
        <<" memo "<<hits<<"/"<<requests<<" angles "<<corner_rows<<" radial "<<radial_rows<<endl;
    // Synthetic two-wall data isolate the LP projection. They are
    // separate from the test on the actual eight-dimensional chamber.
    joint=3;rotation=6;curves=3;
    // Disjoint openings with an additional retained contact.
    // Solve the two original wall-height identities for a positive
    // vector supported on the two anchors. Enlarge both openings.
    {
        bool saved=use_cap;use_cap=true;
        auto psd=bend_psd,rr=bend_rows;
        int tested=0;
        AXIS(i)AXIS(j)if(i!=j)AXIS(k)if(k!=i){
            Profile p{},q{};p.anchor=i;q.anchor=j;
            p.dotted=q.dotted=true;p.m[k]=3;
            if(!p.prepare()||!q.prepare())continue;
            for(int v:{3,5,7})for(int w:{3,5,7}){
                I r=p.zmax.lo()*v/8,t=q.zmax.lo()*w/8;
                Wall a(p,r),b(q,t);
                if(!a.possible||!b.possible)continue;
                I det=a.v[i]*b.v[j]-a.v[j]*b.v[i];
                if(det.l<=unit/10||contact(a,b).l<=(a.z*b.z).h)continue;
                I A=a.s-a.z/8,B=b.s-b.z/8;
                Vec height{};
                height[i]=(A*b.v[j]-B*a.v[j])/det;
                height[j]=(B*a.v[i]-A*b.v[i])/det;
                if(min(height[i].l,height[j].l)<=0)continue;
                if(dotI(height,matvec(C,height)).h>=unit)continue;
                if(dotI(U[i],height).l<a.minJ[i].h||dotI(U[j],height).l<b.minJ[j].h)continue;
                auto wide=[](I z){return I::raw(z.l-z.l/32,z.h+z.h/32);};
                Wall x(p,wide(r)),y(q,wide(t));
                if(!x.possible||!y.possible)continue;
                Data trial;
                edge_sum(trial,x,y,pos(contact(x,y)),fracI(55,100));
                if(trial.impossible)throw domain_error("lost retained-contact pair");
                if(!trial.size())continue;
                for(int s=0;s<trial.size();++s){
                    I l=0;AXIS(a)l+=I::exact(trial.rows[s*(n+1)+a])*height[a];
                    if(l.l<trial.rows[s*(n+1)+n])throw domain_error("bad retained angle support");
                }
                ++tested;
            }
        }
        if(!tested||bend_psd<=psd||bend_rows<=rr)throw domain_error("retained contacts untested");
        cout<<"EDGE_SUM_CONTROL "<<tested<<" pairs "<<bend_psd-psd<<" cones "
            <<bend_rows-rr<<" wall prices"<<endl;
        use_cap=saved;
    }

    int fixtures=0,systems=0,positive_pair=0;paths=8;
    {
        Vec start{};
        EndProgram mixer({},start,nullptr,true);
        mixer.used=bit(0)|bit(1);
        // A coupled infeasible instance at xi=0 with two genuine
        // unknowns. At xi[0]=1/2 the same rows have a common point.
        mixer.low(EndProgram::Y(0),EndProgram::constant(fracI(1,8)));
        mixer.low(EndProgram::Y(1),EndProgram::constant(fracI(1,4)));
        Vec e{};e[0]=-1;
        mixer.add({0,e},{EndProgram::Y(0),1},{EndProgram::Y(1),1});
        Data trial;
        if(!endpoint_price(mixer.rules,mixer.used,start,trial)||trial.size()!=1||
           trial.impossible||trial.rows[n]<=0||trial.rows[0]<2*trial.rows[n])
            throw domain_error("missed coupled endpoint price");
        for(int j=1;j<n;++j)if(trial.rows[j])
            throw domain_error("unrelated coordinate in coupled price");
        cout<<"ENDPOINT_DUAL_CONTROL 2 unknowns 3 rules 1 price"<<endl;
    }
    AXIS(i)for(int j=0;j<i;++j){
        I K=pos(U[i][j]/roots[j]);
        if(K.l<unit/2||K.h>=unit)continue;
        for(int flip:{0,1})for(int a=2;a<=15;++a){
            int x=flip?j:i,y=flip?i:j;
            I r=fracI(a,16)/roots[x];
            I t=root(pos(1-square(r)));
            I goal=square(t)-square(K);
            if(goal.l<=unit/20000)continue;
            for(I g:{I(0),fracI(1,2),cosines[4],I(1),fracI(11,10),fracI(27,20),fracI(5,2)}){
                I p=square(t)+square(g*r),q=K*g*r;
                I s=goal/(root(square(q)+p*goal)+q);
                if(s.l<unit/128||(s*roots[y]).h>=unit)continue;
                I u=root(pos(1-square(s)));
                I eps=I::exact(min(r.l,s.l)/10);
                I den=1-square(K);
                Vec v{};
                v[x]=(1-eps)*(t-K*u)/(den*roots[x]);
                v[y]=(1-eps)*(u-K*t)/(den*roots[y]);
                if(v[x].l<=0||v[y].l<=0)continue;
                if(dotI(v,matvec(C,v)).h>=unit)continue;
                Profile px{},py{};
                auto set=[&](Profile& f,int k){
                    f.dotted=true;f.anchor=k;f.mask=f.contact=bit(k);f.zmax=1;
                };
                set(px,x);set(py,y);
                auto wide=[](I t){return I::raw(t.l-t.l/20,min(unit,t.h+t.l/20));};
                Wall A(px,wide(r*roots[x])),B(py,wide(s*roots[y]));
                if(!A.possible||!B.possible)continue;
                Data rows;
                joint_rows(rows,A,B,g*A.z*B.z);
                edge_sum(rows,A,B,g*A.z*B.z,fracI(55,100));
                if(!g.zero()&&(g.l>unit||g.h<unit)){
                    long long was=rotation_rows;
                    sine_rows(rows,A,B,g*A.z*B.z,fracI(55,100));
                    if(g.l>unit&&rotation_rows>was)++positive_pair;
                }
                if(rows.impossible||!rows.size())throw domain_error("two-distance test missing");
                for(int k=0;k<rows.size();++k){
                    I h=0;
                    AXIS(l)h+=I::exact(rows.rows[k*(n+1)+l])*v[l];
                    if(h.l<rows.rows[k*(n+1)+n])throw domain_error("two-distance row fails");
                }
                if(g.h<unit||g.l>unit){
                    Wall A0(px,r*roots[x]),B0(py,s*roots[y]);
                    if(!A0.possible||!B0.possible)throw domain_error("point outside test band");
                    EndProgram problem(List{A,B},v,nullptr,true);
                    Data derived;
                    problem.price(derived);
                    problem.check(v,List{A0,B0});
                    if(derived.impossible)throw domain_error("endpoint projection contradiction");
                    for(int k=0;k<derived.size();++k){
                        I h=0;
                        AXIS(l)h+=I::exact(derived.rows[k*(n+1)+l])*v[l];
                        if(h.h<derived.rows[k*(n+1)+n])throw domain_error("price on endpoint fixture");
                    }
                    ++systems;
                }
                ++fixtures;
            }
        }
    }
    if(!fixtures||!upper_distances||!lower_distances)throw domain_error("no pair fixture");
    if(!positive_pair)throw domain_error("no disjoint sine pair");
    cout<<"SINE_CONTROL "<<positive_pair<<" disjoint, "<<rotation_rows<<" inequalities"<<endl;
    cout<<"TWO_DISTANCE_FIXTURES "<<fixtures<<" lower "<<lower_distances<<" upper "<<upper_distances<<endl;
    // Test the chord for both signs of both coefficients, including a
    // stationary minimum in the interior of a distance interval.
    chord=2;angle_steps=2;
    if(!curve_lo||!curve_hi||!curve_short||!curve_mix)throw domain_error("missing coupled contact test");
    cout<<"CIRCLE_CONTROL "<<curve_lo<<" lower "<<curve_hi<<" upper "
        <<curve_short<<" length "<<curve_mix<<" height"<<endl;
    cout<<"JOINT_CONTACT_CONTROL "<<ep_contacts<<" rows"<<endl;
    if(ep_added<30||!ep_contacts||!ep_pivots||!ep_tables)throw domain_error("missing reverse endpoint support");
    cout<<"REVERSE_CONTROL "<<ep_added<<" inequalities "<<ep_tables<<" tables "<<ep_pivots<<" pivots"<<endl;
    cout<<"END_SYSTEM_FIXTURES "<<systems<<" constraints "<<local_rules<<" updates "<<local_bounds<<" prices "<<local_prices<<endl;
    if(!systems||!local_prices)throw domain_error("endpoint systems untested");
    int chord_checks=0;
    for(int z=1;z<=14;++z){
        I rho=fracI(z,16);
        I t=root(pos(1-square(rho)));
        I band=I::raw(rho.l-unit/32,rho.h+unit/32);
        EndChord test(band,root(pos(1-square(band))));
        assert(test.valid);
        for(int j=0;j<=8;++j){
            I X=(j*t+(8-j)*(t/(1+rho)))/8;
            assert(test.x.l<=X.l&&X.h<=test.x.h);
            I H=(1-t*X)/rho,Y=(t-X)/rho;
            Vec trial{};trial[0]=X/roots[0];
            for(int b=-3;b<=4;++b)for(int a=-4;a<=4;++a){
                Data d;
                test.add(d,0,b,a,b*H-a*Y,{});
                if(d.impossible)throw domain_error("invalid distance chord");
                for(int k=0;k<d.size();++k){
                    I h=0;
                    AXIS(l)h+=I::exact(d.rows[k*(n+1)+l])*trial[l];
                    if(h.h<d.rows[k*(n+1)+n])throw domain_error("endpoint coefficient");
                }
                ++chord_checks;
            }
        }
    }
    cout<<"END_CHORD_FIXTURES "<<chord_checks<<" rows "<<chord_rows<<endl;
    int trials=0;
    for(size_t i=1;i<ws.size();++i)for(size_t j=0;j<i;++j){
        int k=ws[i].anchor,l=ws[j].anchor;
        for(int m=2;m<=6;++m){
            List below=ws,above=ws;
            upper_label[k][l]=upper_label[l][k]=m;
            bool ok=contract(below);
            upper_label[k][l]=upper_label[l][k]=0;
            lower_label[k][l]=lower_label[l][k]=m+1;
            bool upper=contract(above);
            lower_label[k][l]=lower_label[l][k]=0;
            if(!ok&&!upper)throw domain_error("lost both label alternatives");
            ++trials;
        }
    }
    cout<<"SPLIT_LIFT "<<trials<<endl;
    // Replace point parameters by enclosing intervals. The selected
    // p, x and all the other walls stay exactly the same.
    List broad=ws;
    for(auto& w:broad)if(w.p->dotted){
        i64 err=max<i64>(unit/4096,w.y.l/50);
        I span=I::raw(max<i64>(0,w.y.l-err),min(w.p->zmax.h,w.y.h+err));
        w=Wall(*w.p,span);
        if(!w.possible)throw domain_error("expanded domain rejected");
    }
    long long before_chords=chord_rows;
    Data wide=base;
    long long before_lp=local_rules,before_update=local_bounds,before_price=local_prices;
    path_control=true;path_actual=&ws;path_xi=&xi;
    move_rows(wide,broad);
    cout<<"RECOVERED_ENDPOINT_CONTROL "<<ep_recovered<<" rows"<<endl;
    path_control=false;path_actual=nullptr;path_xi=nullptr;
    cout<<"END_SYSTEM_LIFT constraints "<<local_rules-before_lp
        <<" bounds "<<local_bounds-before_update<<" prices "<<local_prices-before_price<<endl;
    if(local_rules==before_lp||local_prices==before_price)
        throw domain_error("no tested endpoint lift");
    check(wide,"expanded edge bands");
    cout<<"END_CHORD_LIFT "<<chord_rows-before_chords
        <<" spectral improvements "<<shifted_contacts<<endl;
    if(chord_rows==before_chords)throw domain_error("actual chord not exercised");
    {
        // Potential distances are tightened on whole triangles. Use the
        // actual omitted choices as well as separate three-wall identities.
        fan_steps=7;
        for(auto* sample:{&ws,&broad}){
            List test=*sample;
            if(!fan_contract(test))throw domain_error("three distances on real example");
            for(auto& w:test)for(auto& z:ws)if(z.mask==w.mask)
                if(w.y.h<z.y.l||w.y.l>z.y.h)throw domain_error("incorrect opening contraction");
        }
        int total=0,mixed=0,sloped=0;
        auto old=fan_cuts;
        AXIS(i)for(int j=0;j<i;++j)for(int l=0;l<j;++l){
            for(int r=0;r<12;++r){
                Profile p[3]{};int at[3]={i,j,l};
                Vec target{},s{};Mat B{},V{};
                List intervals;bool valid=true;
                for(int a=0;a<3;++a){
                    int b=at[a],c=(b+r+a+1)%n;
                    auto& f=p[a];f.anchor=b;f.mask=f.contact=bit(b);f.dotted=true;
                    int m=all^bit(b);
                    if(c!=b&&r>=3&&res[m].C[c][c].h<3*unit){
                        f.b[c]=fracI(1,2);f.contact|=bit(c);
                        f.residual=matvec(res[m].C,f.b,m);
                        f.q=dotI(f.residual,f.b);f.rho=dotI(C[b],f.b)/C[b][b];
                    }
                    f.zmax=I(1)/(1+f.rho);
                    I y=f.zmax*fracI(7+(r+3*a)%6,16);target[a]=y;
                    B[a]=y*f.b;B[a][b]=1-y*f.rho;
                    V[a]=matvec(C,B[a]);s[a]=root(pos(dotI(B[a],V[a])-square(y)));
                    I z=I::raw(y.l-y.l/9,y.h+y.l/9);
                    intervals.emplace_back(f,z);
                    valid&=intervals.back().possible;
                }
                if(!valid)continue;
                OpeningFan fan;fan.load(intervals);if(fan.m!=3)continue;
                int nz=0;
                for(int a=0;a<3;++a)for(int b=0;b<a;++b){
                    I g=(s[a]*s[b]-dotI(V[a],B[b]))/(target[a]*target[b]);
                    if(g.l<0||g.h>160*unit)valid=false;
                    fan.connect(a,b,intervals[a],intervals[b],g.lo(),g.hi());
                    nz+=!p[a].q.zero()||!p[b].q.zero();
                }
                if(!valid)continue;
                if(!fan.path_grid(8,4,false))throw domain_error("realizable contact grid lost");
                if(!fan.trim())throw domain_error("three-opening fixture removed");
                for(int a=0;a<3;++a)if(fan.y[a].l>target[a].h||fan.y[a].h<target[a].l)
                    throw domain_error("three-opening fixture trimmed past target");
                ++total;mixed+=nz!=0;
                for(int a=0;a<3;++a)for(int b=0;b<a;++b)
                    sloped+=fan.edge[a][b].w.l<0;
            }
        }
        // Equal disjoint openings on three orthogonal axes. Keep all
        // eight products of the lower and upper admissible axis heights.
        {
            Mat old_U=U;Vec old_roots=roots;
            bool cap=use_cap;int limit=energy_limit;
            use_cap=false;energy_limit=10000;
            OpeningFan f;f.m=3;
            List boxes;Profile unit_axes[3]{};
            I y=fracI(5,8),t=root(1-square(y)),g=square(t)/square(y);
            for(int i=0;i<3;++i){
                roots[i]=1;U[i]=Vec{};U[i][i]=1;
                f.id[i]=i;f.D[i]=1;f.k[i]=1;
                f.y[i]=I::raw(unit/2,3*unit/4);
                boxes.push_back(ws[0]);
                boxes.back().anchor=i;
                unit_axes[i].anchor=i;unit_axes[i].dotted=true;
                boxes.back().p=&unit_axes[i];
                for(int j=0;j<i;++j)
                    f.edge[i][j]=f.edge[j][i]={0,0,0,0,g.lo(),g.hi()};
            }
            f.edge[1][2]=f.edge[2][1]={0,0,0,0,0,-1};
            Data d;
            if(!f.path_grid(16,4,true,&d,&boxes)||d.impossible||!d.size())
                throw domain_error("missing price rows on a feasible contact grid");
            for(int a=0;a<8;++a){
                Vec z{};for(int k=0;k<3;++k)z[k]=(a&bit(k))?t:j_lower(t);
                for(int i=0;i<d.size();++i){
                    I h=0;AXIS(j)h+=I::exact(d.rows[i*(n+1)+j])*z[j];
                    if(h.h<d.rows[i*(n+1)+n])throw domain_error("incorrect contact grid price");
                }
            }
            U=old_U;roots=old_roots;use_cap=cap;energy_limit=limit;
            cout<<"CONTACT_PRICE_CONTROL "<<d.size()<<" rows on eight combinations"<<endl;
        }
        // Three independently plausible products of transverse
        // lengths cannot be realized by one triple in the box.
        {
            OpeningFan conflict;
            conflict.m=3;
            for(int a=0;a<3;++a){
                conflict.D[a]=1;conflict.k[a]=1;
                conflict.y[a]=I::raw(fracI(1,5).l,fracI(4,5).h);
                for(int b=0;b<a;++b){
                    int g=(a==2&&b==0)?16:2;
                    conflict.edge[a][b]=conflict.edge[b][a]={0,0,0,0,I(g),I(g)};
                }
            }
            if(conflict.path_grid(16,4))throw domain_error("missed impossible three products");
        }
        if(!grid_calls||!grid_drops||!grid_changes)throw domain_error("untested interval path");
        cout<<"CONTACT_GRID_CONTROL "<<grid_calls<<" shared triples "<<grid_drops
            <<" rejections "<<grid_changes<<" path tests "<<grid_trims<<" interval trims"<<endl;
        fan_steps=0;
        if(!total||!mixed||fan_cuts==old)throw domain_error("missing three-opening control");
        cout<<"FAN_LIFT "<<total<<" residuals "<<mixed<<" negative "<<sloped
            <<" trims "<<fan_cuts-old<<endl;
    }
    {
        // The perpendicular bisectors of regular right-angled m-gons
        // meet at their centre. In the two incident orthogonal axes
        // it has equal coordinates tanh(L/2). Also test the same
        // maximum with a deliberately relaxed bound on that height.
        int checked=0;
        for(int m:{5,6}){
            I g=m==5?(1+root(I(5)))/2:I(2);
            I s=root(square(g)-1),x=s/(g+1);
            Wall a=ws.front(),b=ws.back();
            a.A[1]=b.A[0]=0;a.A[0]=b.A[1]=g;a.s=b.s=s;
            Vec left{},right{};left[0]=right[1]=1;
            I h=(I(1)/(g+s)).lo(),t=strip_bound(h,m==6);
            I target=root((1+(m==5?I(1)/g:root(2/(1+g))))/2);
            if(t.l>target.h||target.h-t.l>unit/1000000)
                throw domain_error("regular polygon price");
            for(I q:{I(0),x.lo()}){
                b.minJ[1]=q;
                Data local;
                strip_direction(local,a,b,0,1,1,m==6,0,left,right,false);
                if(local.impossible||local.size()!=1)
                    throw domain_error("regular polygon support");
                auto r=local.rows.data();
                I lhs=(I::exact(r[0])+I::exact(r[1]))*x;
                if(lhs.h<r[n])throw domain_error("regular polygon centre");
                ++checked;
            }
        }
        cout<<"STRIP_CONTROL 5 6 sides "<<checked<<" supports"<<endl;
    }
    Data d=known(ws);check(d,"known");
    {
        // Retain the actual three alternatives after omitting each in turn.
        mutual=3;planes=2;vector_steps=4;
        int kept=0,trial=0,pair_examples=0;
        auto old_rows=mutual_rows;
        simultaneous_limit=2000;simultaneous_start=0;simultaneous_price=3;
        auto was=simultaneous_prices;
        for(auto* sample:{&ws,&broad}){
            for(int i=-1;i<int(sample->size());++i){
                List chosen,rest;
                int rem=all;
                for(int j=0;j<int(sample->size());++j){
                    if(j==i){chosen.push_back((*sample)[j]);rem^=chosen.back().mask;}
                    else rest.push_back((*sample)[j]);
                }
                Data local=known(chosen);
                vector<Plane> records;
                for(auto& w:rest){
                    Vec X{},N{};
                    Range out;
                    auto& entry=records.emplace_back();
                    strip(local,w,chosen,0,out,&X,&N,&entry);
                    if(out.empty()||!entry.set())throw domain_error("lost real wall price");
                    for(auto& actual:ws)if(actual.mask==w.mask){
                        if(out.lo>actual.y.h||out.hi<actual.y.l)
                            throw domain_error("lost real wall distance");
                    }
                    if(dotI(xi,entry.a).h<entry.h.l)throw domain_error("invalid cap height");
                    ++kept;
                }
                CommonSupport m(rest,chosen,records,rem);
                bool changed=false;
                Data added;
                if(!m.reduce(added,{},changed,nullptr,&local)||changed)throw domain_error("lost a real partner");
                check(added,"joint spherical cap");++trial;
            }
        }
        AXIS(i){
            Vec a{};a[i]=1;
            auto row=[&](Vec v){
                Data test;Plane cap;Vec box;
                test.add(v,fracI(3,4));
                test.cap({1},box,nullptr,&cap);
                return cap;
            };
            Vec b{};b[(i+1)%n]=1;
            auto p=row(a),q=row(b);
            if(!p.set()||!q.set()||!p.disjoint(q)||p.disjoint(p))
                throw domain_error("opposing cap test");
            ++pair_examples;
        }
        if(mutual_rows==old_rows)throw domain_error("missing common support rows");
        cout<<"MUTUAL_LIFT "<<trial<<" walls "<<kept<<" rows "<<mutual_rows-old_rows
            <<" opposite tests "<<pair_examples<<endl;
        cout<<"VECTOR_LIFT "<<vector_tests<<" cuts "<<vector_cuts<<endl;
        if(!vector_tests)throw domain_error("no spatial distance trials");
        if(simultaneous_prices<=was)throw domain_error("untested common choice");
        cout<<"CHOOSE_LIFT "<<simultaneous_prices-was<<" pairs "<<simultaneous_checks<<" trials"<<endl;
        simultaneous_start=1;simultaneous_price=2;
        mutual=planes=vector_steps=0;
    }
    {
        point_pass=2;
        Star star(ws);
        ConePoints T(star,xi);
        // Evaluate every source for every subset, without selecting on
        // the proposed score. The known centre must pass all these rows.
        long long before_points=point_exact;
        Data p=base;
        for(int k=0;k<=star.total;++k){
            for(int mask=0;mask<bit(star.total);++mask)
                if(!(mask&bit(k))&&countbits(mask)<=n)
                    T.certify(p,ConePoints::Pick{0,mask,k});
        }
        if(point_exact-before_points<1000)throw domain_error("missing projection checks");
        check(p,"positive cone of real walls");
        if(cone_points(d,ws))throw domain_error("selected cone price on real chamber");
        check(d,"proposed cone subset");
        cout<<"CONE_CONTROL_POINTS "<<point_exact-before_points<<" rows "<<p.size()
            <<" offers "<<point_offers<<endl;
        point_pass=0;
    }
    if(triple_rows(d,ws))throw domain_error("real triple rejected");
    check(d,"three opposites");
    rigid_rows(d,ws);check(d,"rigid");
    if(arc_rows(d,ws,true))throw domain_error("polygon angle price on real vertex");
    check(d,"angle sum");
    cout<<"ANGLE_LIFT tested "<<arcs_tested<<" applied "<<arcs_priced<<endl;
    if(!arcs_tested||!arcs_priced)throw domain_error("no angle fixture");
    {
        int old=transverse;transverse=3;
        transverse_rows(d,Star(ws));check(d,"transverse");
        transverse_rows(d,Star(broad));check(d,"wide perpendicular feet");
        transverse=old;
        if(!cone_pairs)throw domain_error("no common link checks");
        auto actual=cone_pairs;
        Star test(List{});
        test.total=4;test.s={};test.z.fill(1);test.angles={};
        test.s[1]=fracI(3,4);test.s[2]=test.s[3]=fracI(2,3);
        auto set=[&](int i,int j,I g){test.angles[i][j]=test.angles[j][i]=g;};
        set(0,1,fracI(5,4));set(1,2,fracI(1,2));
        set(1,3,fracI(1,2));set(2,3,fracI(17,9));
        if(!partial_link(test,0,1,0,fracI(9,16)))throw domain_error("missed partial link");
        cout<<"PERPENDICULAR_LIFT "<<actual<<" synthetic "<<cone_pairs-actual<<endl;
    }
    polygon_rows(d,ws);check(d,"polygons");
    {
        int saved=cross_strip,was=polygon;
        cross_strip=4;polygon=2;
        auto before=cs_added,possible=cs_checks;
        Data extra=d;polygon_rows(extra,ws);check(extra,"common perpendicular strip");
        cross_strip=saved;polygon=was;
        // Price the step in every ordered pair of true old
        // directions, using synthetic two-dimensional closing lines.
        int chords=0,edges=0;
        for(int a0=0;a0<6;++a0)for(int b0=a0;b0<6;++b0)
        for(int mode=0;mode<4;++mode){
            I l=fracI(7+a0,16),r=fracI(8+b0,16),m=fracI(mode,5);
            I lo=j_lower(l),hi=r.hi();
            AdvanceChord chord(either(l,r),m,I::raw(lo.l,hi.h));
            if(!chord.ok)throw domain_error("advance chord failed");
            for(int j=0;j<=4;++j)for(int k=0;k<=4;++k){
                I x=lo+(hi-lo)*fracI(k,4),a=l+(r-l)*fracI(j,4);
                I h=(1+x*m-a*(x+m))/root(1-square(a));
                if((chord.c-chord.d*x).l>h.h)throw domain_error("advance chord overreach");
                ++chords;
            }
        }
        AXIS(i)AXIS(j)if(i!=j){
            Profile p;p.anchor=i;p.dotted=true;
            if(!p.prepare())throw domain_error("advance fixture opening");
            Wall A(p,fracI(1,128)),B=A;
            I k=pos(U[i][j]/roots[j]),s=root(pos(1-square(k)));
            if(s.l<unit/32)continue;
            for(int m=0;m<=1;++m){
                I a=1-(1-k)/16,r=root(pos(1-square(a)));
                I u=m?(1-k)/16:I(0);
                A.s=B.s=a;A.A[i]=B.A[j]=1;
                A.A[j]=B.A[i]=k+s*u;
                I z=root(square(r)+square(u));
                I H=square(a)-k-2*s*u+k*square(u);
                if(H.l<=square(z).h)throw domain_error("non-disjoint fixture");
                I gap=square(H)-square(square(z));
                I q=(B.s-a*B.A[i])/r;
                I foot=root(pos(1-gap/(square(z)*square(q))));
                I ext=(square(z)/H).lo();
                I t=(foot+ext)/(1+foot*ext);
                I x=j_lower(a);
                Data P;
                corner_projection(P,A,B,i,j,z,ext,x);
                if(P.impossible||P.size()!=1)throw domain_error("missing tilted price");
                // At xi_i=X/sqrt(Cii), F(V)=0. Compare the entire
                // generated row to the position obtained from the
                // Gram at the foot, including the reverse edge term.
                I known=(1-a*x-t*u*(a-x)/z)/r-root(pos(1-square(t)));
                I charge=I::exact(P.rows[n])-I::exact(P.rows[i])*x/roots[i];
                if(charge.l>known.h||known.h-charge.l>unit/10000)
                    throw domain_error("advance row check");
                ++edges;
            }
        }
        if(!edges)throw domain_error("missing actual old directions");
        cout<<"ADVANCE_CONTROL "<<chords<<" chords "<<edges<<" edge frames"<<endl;
        // Regular right hexagon. From the old vertex the disjoint
        // openings have cosh D=3. Equality holds for the centre.
        I g=3,span=root(square(g)-1),h=I(1)/root(I(3));
        auto [l,m]=crossing_chord(g,h,h);
        I t=root((1+I(1)/g)/2);
        I raw=(l+m)*h/span,bound=root(pos(1-square(t)));
        if(raw.l>bound.h||bound.h-raw.l>unit/1000000)
            throw domain_error("common perpendicular hexagon");
        int tested=0;
        for(int i=0;i<=8;++i)for(int j=i;j<=8;++j){
            auto [p,q]=crossing_chord(g,I::raw(i*unit/8,j*unit/8),
                                       I::raw(unit-j*unit/8,unit-i*unit/8));
            for(int k=i;k<=j;++k){
                I x=fracI(k,8);
                I value=p*x+q*(1-x);
                if(value.l>root(1+2*(g-1)*x*(1-x)).h)
                    throw domain_error("common perpendicular chord");
                ++tested;
            }
        }
        cout<<"CROSS_STRIP_CONTROL "<<tested<<" chords 1 hexagon "<<cs_checks-possible
            <<" pairs "<<cs_added-before<<" rows"<<endl;
    }
    move_rows(d,ws);check(d,"moved");
    {
        const int old_bundles=bundles,old_rays=bundle_rays,old_motion=motion;
        const auto before=bundle_valid,initial=bundle_radiating,used=bundle_rows;
        const int old_slots=changed_axes;
        auto start=ca_tests,suggest=ca_slots,found=ca_valid;
        changed_axes=4;
        bundles=5;bundle_rays=2;motion=1;
        Data batch=base;
        move_rows(batch,ws);check(batch,"simultaneous exchanges");
        move_rows(batch,broad);check(batch,"wide simultaneous exchanges");
        if(bundle_valid<=before||bundle_radiating<=initial||bundle_rows<=used)
            throw domain_error("no simultaneous exchanges checked");
        cout<<"EXCHANGES_CHECKED "<<bundle_valid-before<<" corners "
            <<bundle_radiating-initial<<" stars "<<bundle_rows-used<<" rows"<<endl;
        cout<<"AXIS_CHANGE "<<ca_tests-start<<" tests "<<ca_slots-suggest
            <<" proposals "<<ca_valid-found<<" vertices"<<endl;
        changed_axes=old_slots;
        bundles=old_bundles;bundle_rays=old_rays;motion=old_motion;
    }
    foot_rows(d,ws);check(d,"feet");
    if(look){
        if(missing_wall(d,ws))throw domain_error("missing actual continuation");
        // With all eleven walls known there is no further normal to seek.
        // Hide two at a time and demand a possible replacement at each
        // direction that can no longer be closed by a known wall.
        for(const auto& w:ws)if(missing_wall(d,List{w}))
            throw domain_error("missing continuation with withheld walls");
        assert(looking>0&&look_attempts>0);
        support_degree=2;support_count=4;support_limit=128;
        int old_limit=look_cap;
        look_cap=6000;extension_price=2;
        // The two lists may use the same hidden face. The direct checks
        // below exercise both coincidence and distinctness in each order.
        Choices from_chamber;
        for(auto& w:ws){
            Data add;w.add(add,2);
            from_chamber.emplace_back(w,std::move(add));
        }
        for(auto& a:from_chamber)for(auto& b:from_chamber)
            if(!a.possible(b,d))throw domain_error("known pair unsupported");
        if(size_t(continued_edges)!=ws.size()*ws.size())
            throw domain_error("continuation pairs untested");
        auto direct=continued_edges;
        for(size_t mask=1;mask+1<(size_t(1)<<ws.size());++mask){
            List selected;
            for(size_t j=0;j<ws.size();++j)if(mask&bit(j))selected.push_back(ws[j]);
            if(bridge_support(d,selected))
                throw domain_error("lost a real incidence after removing walls");
        }
        look_cap=old_limit;extension_price=3;
        cout<<"CONTINUATION_LIFT "<<continued_sets<<" candidates "<<continued_nodes
            <<" pairs "<<continued_edges-direct<<" direct "<<direct<<endl;
        all_depth=3;all_rows=2;all_price=2;
        Star star(ws);
        auto real=spherical_subsets(star,xi);
        if(real.size()!=41)throw domain_error("incomplete chamber reconstruction");
        Data rest=d;
        auto prior=recalled_vertices;
        Data retry_check=d;
        // Independently recompute the duals after projection, this
        // time at all known vertices of this D4 face, not just p.
        {
            int previous_fold=fold;fold=1;initialize_lifts();
            int middle=-1;
            AXIS(i)if(countbits(graph[i])==3)middle=i;
            if(middle<0)throw domain_error("missing D4 branch");
            int removed=bit(middle)|graph[middle];
            // Direct projection on a known face through p. The small
            // chamber is a control, so derive its floors from this
            // particular centre instead of any higher-dimensional bound.
            {
                I visible=dotI(xi,matvec(C,xi))-dotI(xi,matvec(res[removed].C,xi,removed),removed);
                int target=int((i128(visible.h)*10000+unit-1)/unit);
                array<Vec,N> u{};
                Vec value{};
                Data proof;
                EACH(i,all^removed){
                    Vec proj{};proj[i]=1;
                    EACH(j,removed)proj[j]=-dotI(res[removed].C[j],G[i],removed);
                    I norm=root(dotI(proj,G[i]));
                    u[i]=(-I(1)/norm)*proj;
                    value[i]=-dotI(u[i],xi);
                    int cost=int(i128((visible-square(value[i])).l)*10000/unit);
                    fibre_linear(proof,fibre_radius(target,cost),0,u[i],1);
                    EACH(j,(all^removed)&(bit(i)-1)){
                        I c=pos(-dotI(u[j],matvec(G,u[i])));
                        if(c.h>=unit)throw domain_error("singular height test");
                        I q=(square(value[i])+square(value[j])+2*c*value[i]*value[j])/(1-square(c));
                        int price=int(i128((visible-q).l)*10000/unit);
                        fibre_edge(proof,fibre_radius(target,price),c.lo(),0,u[i],1,0,u[j],1);
                    }
                }
                check(proof,"face height allowance");
                if(proof.size()<4)throw domain_error("unused face allowance");
                cout<<"SMALL_FACE_CONTROL 4 normals 6 pairs "<<proof.size()<<" rows"<<endl;
            }
            int fibre_number=0,fibre_total=0,restored_trials=0;
            Index fibre_id{};Vec fibre_x{};
            EACH(i,removed){
                int v=i==middle?3:fibre_number++;
                fibre_id[i]=v;fibre_x[v]=xi[i];
            }
            I fibre_square=dotI(xi,matvec(res[removed].C,xi,removed),removed);
            I real_fibre=root(fibre_square);
            FibreSupport hub(4,xi,real_fibre.lo(),real_fibre.hi(),true);
            {
                Vec top{};
                EACH(i,all^removed){
                    Vec row{};row[i]=1;
                    EACH(j,removed)row[j]=-dotI(res[removed].C[j],G[i],removed);
                    top=top+(roots[i]*dotI(U[i],xi).hi())*row;
                }
                hub.lower_shell(top,dotI(xi,matvec(C,xi)).lo());
            }
            auto check_hub=[&](const FibreSupport& set){
                for(auto& v:set.slots)if(v.id>=0){
                    I right=0;
                    for(int j=0;j<4;++j)right+=v.a[j]*fibre_x[j];
                    if(v.l.eval(xi).l>right.h)throw domain_error("lost observation of the actual removed normal heights");
                }
            };
            check_hub(hub);
            int count=0,angles=0,shadows=0,steps=0,whole_rows=0,whole_contacts=0;
            int hs_visible=0,hs_secondary=0,hs_success=0;
            int visible_prices=0,attached_prices=0;
            for(auto& vertex:real){
                auto& a=vertex.q;
                int mask=0;
                Index ids{},colours{},number{};int leaves=0;
                AXIS(i)if(a.ids[i]<n&&(removed&bit(a.ids[i]))){
                    mask|=bit(i);
                    int j=a.ids[i]==middle?3:leaves++;
                    ids[j]=i;number[i]=j;
                }
                if(countbits(mask)!=4)continue;
                ++count;int rest=all^mask;
                auto label=[&](const Vec& beta,I scale){
                    int kind=0;
                    EACH(i,mask)if(beta[i].h>0){
                        if(beta[i].l<=0||number[i]==3||kind||(scale/2).l>beta[i].h||
                                (scale/2).h<beta[i].l)return -1;
                        kind=number[i]+1;
                    }
                    return kind;
                };
                Mat proj{};Vec weights{},f{},g{},part{};
                AXIS(i){
                    int j=a.ids[i];f[i]=(star.s[j]-dotI(star.v[j],xi))/star.z[j];
                }
                EACH(i,rest){
                    int kind=label(-a.B[i],1);
                    if(kind<0)throw domain_error("bad incident attachment");
                    colours[i]=bit(kind);
                    weights[i]=norm_factor[0][kind];
                    g[i]=f[i]/weights[i];
                    for(int j=0;j<4;++j)g[i]+=Returned::entry(j,kind)*f[ids[j]];
                }
                EACH(i,rest)if(first(colours[i])>0){
                    int k=first(colours[i])-1,old=a.ids[ids[k]];
                    int w=a.ids[i];
                    Form projected{star.s[w],star.v[w]};
                    projected=(I(1)/star.z[w])*projected;
                    for(int j=0;j<4;++j)projected.v[a.ids[ids[j]]]-=deleted_entry(k,j)/2;
                    projected=(I(1)/weights[i])*projected;
                    if(projected.eval(xi).l>g[i].h||projected.eval(xi).h<g[i].l)
                        throw domain_error("reconstructed lifted normal");
                    hub.attachment(fibre_id[old],projected,weights[i],f[i].hi());
                    int p=fibre_id[old]+1;
                    EACH(j,rest)if(j!=i){
                        int z=first(colours[j]),q=z?fibre_id[a.ids[ids[z-1]]]+1:0;
                        int id=a.ids[j];Form other{star.s[id],star.v[id]};
                        other=(I(1)/star.z[id])*other;
                        if(z)for(int h=0;h<4;++h)
                            other.v[a.ids[ids[h]]]-=deleted_entry(z-1,h)/2;
                        other=(I(1)/weights[j])*other;
                        I measured=f[i]/weights[i]+f[j]/weights[j];
                        hub.pair(p,q,projected+other,measured.hi());
                    }
                }
                check_hub(hub);
                EACH(i,rest)EACH(j,rest)proj[i][j]=weights[i]*weights[j]*a.CC[i][j];
                Returned axes[4];
                for(int h=0;h<4;++h){
                    int k=ids[h];auto& u=axes[h];u.calculate(h,proj,colours,rest);
                    if(u.length.l>a.length[k].h||u.length.h<a.length[k].l)
                        throw domain_error("reconstructed vertex length");
                    I height=dotI(u.part,g,rest);
                    for(int j=0;j<4;++j)height+=deleted_entry(h,j)*f[ids[j]];
                    part[k]=height/u.length;
                    I actual=dotI(a.UU[k],f);
                    if(part[k].l>actual.h||part[k].h<actual.l)
                        throw domain_error("reconstructed vertex product");
                    for(int j=0;j<h;++j){
                        I c=u.correlation(axes[j],rest);
                        if(c.l>a.K[k][ids[j]].h||c.h<a.K[k][ids[j]].l)
                            throw domain_error("reconstructed vertex correlation");
                        ++angles;
                    }
                }
                I height=(1+dotI(a.mult,f))/a.time;
                // Independently compute the original two-block coordinate
                // system, with a fixed order of the removed nodes at q.
                {
                    Mat gram{},inv{},at_p{},map{};
                    Marks labels{},p_labels{},order{},p_order{};
                    Vec point{};
                    for(int h=0;h<4;++h){
                        int l=a.ids[ids[h]];
                        map[l][4+h]=1;point[4+h]=xi[l];
                        order[4+h]=ids[h];p_order[4+h]=l;
                    }
                    int index=0;
                    EACH(i,all^removed){
                        int kind=0;
                        for(int h=0;h<4;++h)if(G[i][p_order[4+h]].h<0)kind=h+1;
                        if(kind>=4)throw domain_error("central attachment at p");
                        I z=norm_factor[0][kind];
                        map[i][index]=z;point[index]=xi[i]/z;
                        for(int h=0;h<4;++h){
                            I r=Returned::entry(h,kind);
                            map[i][4+h]=-z*r;
                            point[index]+=r*point[4+h];
                        }
                        p_order[index]=i;p_labels[index++]=kind;
                    }
                    index=0;
                    EACH(i,rest){order[index]=i;labels[index++]=first(colours[i]);}
                    for(int i=0;i<4;++i)for(int j=0;j<4;++j){
                        int h=order[i],l=order[j];
                        int u=labels[i],v=labels[j];
                        gram[i][j]=i==j?I(1):(a.B[h][l]-correction[u][v])/norm_factor[u][v];
                        inv[i][j]=proj[h][l];
                        u=p_labels[i];v=p_labels[j];
                        at_p[i][j]=i==j?I(1):(G[p_order[i]][p_order[j]]-correction[u][v])/norm_factor[u][v];
                        at_p[4+i][4+j]=G[p_order[4+i]][p_order[4+j]];
                    }
                    WholeFrame frame(4,gram,inv,labels);
                    auto& change=frame.change;
                    change.active=true;change.time=a.time;
                    I test=1;
                    for(int i=0;i<4;++i){
                        int l=order[i],j=a.ids[l];
                        change.mult[i]=weights[l]*a.mult[l];
                        change.s[i]=star.s[j];change.z[i]=star.z[j]*weights[l];
                        AXIS(h)change.v[i]=change.v[i]+star.v[j][h]*map[h];
                        for(int h=0;h<4;++h)
                            change.v[i][4+h]-=change.z[i]*Returned::entry(h,labels[i]);
                        I value=(change.s[i]-dotI(change.v[i],point))/change.z[i];
                        if(value.l>g[l].h||value.h<g[l].l)throw domain_error("shifted visible height");
                        test+=change.mult[i]*value;
                    }
                    test=test/change.time;
                    if(test.l>height.h||test.h<height.l)throw domain_error("shifted total height");
                    WholePrice whole(4,8,at_p,0,10000);
                    frame.basics(whole,true);
                    vector<WholeWall> prior;
                    for(auto& w:a.ext){
                        // Axes through this four-dimensional face have
                        // the same unit tangent before and after projection.
                        int u=label(w.b,w.z);
                        EACH(h,rest){
                            I A=w.v[h]/a.length[h];
                            if(A.l<=w.s.h)continue;
                            if(u<0)throw domain_error("invisible actual exit");
                            int v=first(colours[h]);
                            I sigma=norm_factor[0][u];
                            I mu=(w.b[h]/w.z+correction[u][v])/norm_factor[u][v];
                            I ker=pos(square(A)-square(w.s))/square(sigma*w.z);
                            I cap=pos((star.s[w.id]-dotI(star.v[w.id],xi))/star.z[w.id]).hi();
                            I sq=pos(square(sigma)*ker).lo();
                            ExitHeight charge{a,h,cap};
                            I extent=charge.via(u,h,mu,1,sq,reverse_cap(sq,cap),false,bit(v));
                            I t=w.s/A,price=pure_price(t.lo(),extent);
                            I Y=dotI(a.UU[h],f);
                            if(t.h>=unit||((t*height-Y)/root(pos(1-square(t)))).l>extent.h||
                               (height-price*Y).l>root(pos(1-square(price))).h)
                                throw domain_error("lost projected tangent");
                            ++visible_prices;
                            if(u)++attached_prices;
                        }
                        WholeWall actual;actual.time=w.s;actual.scale=w.z;
                        for(int i=0;i<8;++i){
                            actual.v[i]=w.v[order[i]];
                            actual.beta[i]=w.b[order[i]];
                        }
                        actual.row=frame.cut(actual.beta,actual.v);
                        frame.impose(whole,actual,true);
                        for(auto& other:prior){
                            I h;
                            if(!frame.compatible(actual,other,h))throw domain_error("shifted exterior product");
                            frame.pair(whole,actual,other,h,true);
                            frame.release_both(whole,actual,other);
                        }
                        prior.push_back(actual);
                    }
                    // Independently reconstruct the inverse from the visible
                    // four-dimensional Gram and the four removed normals.
                    Index kinds{};
                    for(int j=0;j<4;++j)kinds[j]=bit(labels[j]);
                    OriginalSteps check_frame(4,4,inv,kinds);
                    if(!check_frame.ready)throw domain_error("ambient length control inverse");
                    AXIS(i)AXIS(j){
                        I h=check_frame.M[i][j]-a.CC[order[i]][order[j]];
                        if(h.l>0||h.h<0)throw domain_error("wrong ambient inverse entry");
                    }
                    for(auto& w:a.ext){
                        int kind=label(w.b,w.z);
                        if(kind<0)continue;
                        Vec x{};
                        for(int i=0;i<4;++i)x[i]=weights[order[i]]*w.v[order[i]];
                        check_frame.offer(x,w.s,w.z*norm_factor[0][kind],bit(kind));
                        const auto& e=check_frame.known.back();
                        AXIS(i){
                            I y=e.v[i]*w.z-w.v[order[i]]*e.z;
                            if(y.l>0||y.h<0)throw domain_error("changed original contact vector");
                        }
                        ++hs_visible;
                    }
                    int level=hidden_lengths;hidden_lengths=3;
                    for(int h=4;h<8;++h){
                        I step=0;int actual=0;
                        check_frame.known.clear();
                        for(auto& w:prior){
                            if(w.v[h].l>(w.time*check_frame.length[h]).h){
                                step=w.time*check_frame.length[h]/w.v[h];
                                AXIS(j)if(w.v[j].l>(w.time*check_frame.length[j]).h)actual|=bit(j);
                            }else check_frame.accept({w.v,w.time,w.scale});
                        }
                        if(step.l<=0)throw domain_error("hidden test edge");
                        for(auto low:{I(0),step.lo()/2,step.lo()}){
                            int shared;
                            I t=check_frame.assess(h,low,shared,10000,4);
                            if(t.l>step.h||(actual&~shared))throw domain_error("missed original closing");
                            if(shared!=all)++hs_secondary;
                            ++hs_success;
                        }
                        RestoredExit sample;
                        sample.band.active=true;
                        sample.band.highH=height.hi();
                        sample.band.lowY=part[order[h]].lo();
                        sample.band.highY=part[order[h]].hi();
                        sample.direct=true;
                        AXIS(j)sample.heights[j]=f[order[j]].hi();
                        I cap=0;
                        for(auto& w:prior)if(w.v[h].l>(w.time*check_frame.length[h]).h){
                            I value=w.time*height;
                            AXIS(j)value-=w.v[j]*f[order[j]];
                            if(w.scale.l<=0)throw domain_error("missing original wall scale");
                            cap=pos(value/w.scale).hi();
                        }
                        if(cap.l<0||cap.h>=unit)throw domain_error("lost actual ambient cap");
                        sample.limit=cap;
                        for(int mode:{0,1}){
                            if(mode)for(auto& w:prior)if(w.v[h].l>(w.time*check_frame.length[h]).h)
                                check_frame.accept({w.v,w.time,w.scale});
                            for(I initial:{I(0),step.lo()}){
                                int unused;
                                I t=check_frame.assess(h,initial,unused,10000,4,0,&sample);
                                if(height.l>(root(pos(1-square(t)))+part[order[h]]).h)
                                    throw domain_error("lost restored return comparison");
                                ++restored_trials;
                            }
                        }
                    }
                    hidden_lengths=level;
                    whole.check(point);
                    if(whole.exclude(2))throw domain_error("lost actual changed coordinate point");
                    whole_contacts+=int(a.ext.size());
                    whole_rows+=whole.size();
                }
                for(auto& w:a.ext){
                    int kind=label(w.b,w.z);
                    if(kind<0)continue;
                    Vec v{};EACH(i,rest)v[i]=weights[i]*w.v[i];
                    for(int h=0;h<4;++h){
                        int k=ids[h];
                        I d=axes[h].displacement(v,w.z*norm_factor[0][kind],bit(kind),rest);
                        I value=w.v[k]/a.length[k];
                        if(d.l>value.h||d.h<value.l)throw domain_error("restored displacement");
                        ++shadows;
                        if(d.h>0&&w.s.l>0){
                            I t=I::exact(min({unit,(d.lo()/w.s.hi()).l,(w.s.lo()/d.hi()).l}));
                            if(height.l>(root(pos(1-square(t)))+t*part[k]).h)
                                throw domain_error("restored shadow on the real vertex");
                            int slot=fibre_id[a.ids[k]];
                            FibreSupport::Coef lambda{};
                            lambda[slot]=t/axes[h].length;
                            Vec visible=t*a.UU[k];
                            for(int j=0;j<4;++j)visible[ids[j]]-=lambda[slot]*deleted_entry(h,j);
                            hub.step(a,slot,-1,lambda,visible,root(pos(1-square(t))));
                            check_hub(hub);++fibre_total;

                            ++steps;
                        }
                    }
                }
            }
            {
                Data rows;
                Vec direction=matvec(C,xi);
                Vec dropped=matvec(res[removed].C,xi,removed);
                EACH(i,removed)direction[i]-=dropped[i];
                I visible=dotI(direction,xi);
                if(visible.l<=0||visible.h>=unit||fibre_total<4)throw domain_error("lost removed coordinate sample");
                for(int count:{1,4,12})hub.impose(rows,direction,visible,count);
                check(rows,"joint support of removed observations");
                // Check the norm calculation itself, also on the three
                // chain diagrams in the projected comparison.
                int r=fold,identities=0;
                for(int which:{1,2,3,4}){
                    fold=which;
                    int length=fold==1?4:fold;
                    for(int i=0;i<length;++i)for(int j=0;j<length;++j){
                        I m=0;
                        for(int h=0;h<length;++h)m+=FibreSupport::g(length,i,h)*deleted_entry(h,j);
                        I truth=i==j?1:0;
                        if(m.l>truth.l||m.h<truth.h)throw domain_error("wrong complementary metric");
                        ++identities;
                    }
                }
                fold=r;
                if(rows.size()<1)throw domain_error("missing combined observation");
                cout<<"FIBRE_LIFT "<<identities<<" inverse entries "<<fibre_total<<" steps "
                    <<rows.size()<<" rows"<<endl;
            }
            if(count<2||angles<12||shadows<=8||steps<4)throw domain_error("returned axes incomplete");
            if(whole_rows<100||whole_contacts<8||!unfold_shadow_pairs)
                throw domain_error("insufficient transported controls");
            if(!hs_visible||!hs_success||!hs_secondary||!hs_dotted)
                throw domain_error("lost original height tests");
            if(visible_prices!=32)throw domain_error("visible edge count");
            cout<<"HIDDEN_DELTA "<<restored_trials<<" returns"<<endl;
            cout<<"RETURN_LIFT "<<visible_prices<<" edges "<<attached_prices<<" attached"<<endl;
            cout<<"ORIGINAL_STEPS "<<hs_success<<" directions "<<hs_secondary<<" separated "
                <<hs_visible<<" returned "<<hs_dotted<<" dotted levels"<<endl;
            cout<<"SHIFTED_PROJECTION "<<shifted_full_shadows<<endl;
            cout<<"TRANSPORTED_BLOCKS "<<count<<" vertices "<<whole_contacts<<" walls "
                <<whole_rows<<" rows "<<unfold_shadow_pairs<<" paired shadows"<<endl;
            cout<<"RESTORED_LIFT "<<count<<" vertices "<<angles<<" pairs "<<shadows
                <<" displacements "<<steps<<" steps"<<endl;
            fold=previous_fold;initialize_lifts();
        }
        for(auto& vertex:real){
            if(vertex.vacant)throw domain_error("open edge in a closed chamber");
            vertex.add(rest,xi);
            VertexOrder::last={VertexHint(vertex.q)};
            if(VertexOrder::retry(retry_check,ws))throw domain_error("lost a real corner on recall");
        }
        if(recalled_vertices-prior!=41)throw domain_error("incomplete vertex order control");
        check(retry_check,"replayed vertices");
        VertexOrder::last.clear();
        check(rest,"all actual vertices");
        {
            int old=trees,enable=fork_steps,project=fold;
            trees=3;fork_steps=1;
            long long calls=d4_alone+d4_inside;
            Data rows;
            for(auto& h:real)h.q.four_directions(rows,xi);
            if(calls==d4_alone+d4_inside||!rows.size())throw domain_error("no trivalent test");
            check(rows,"all known trivalent directions");
            fold=1;
            for(int j=0;j<3;++j){
                I g=deleted_entry(3,j)/root(deleted_entry(3,3)*deleted_entry(j,j));
                I step=fork_threshold(g,false);
                if(square(step).h<fracI(828,1000).l||square(step).l>(2/(1+root(2))).h)
                    throw domain_error("isolated fork correlation");
                I s2=square(cosines[5])*deleted_entry(j,j)-1;
                int k=(j+1)%3;
                I t2=s2*deleted_entry(k,k)/square(deleted_entry(j,k)*cosines[5]);
                if(t2.l<square(step).h||t2.h>=unit)
                    throw domain_error("shared fork exit");
            }
            cout<<"TRIVALENT_LIFT "<<d4_alone+d4_inside-calls<<" forks "<<rows.size()
                <<" rows 3 shared tests"<<endl;
            trees=old;fork_steps=enable;fold=project;
        }
        if(corner_support(d,ws))throw domain_error("lost real chamber in full comparison");
        {
            // Withhold the two endpoint normals of actual edges. Some
            // trials also have p at one endpoint, hence allow x=1 here.
            int tested_steps=0,checked_ties=0,tested_pairs=0;
            int old_caps=return_caps;return_caps=4;
            auto start_reverse=tie_reverse,start_delta=tie_height_gains;
            fixture_limit=0;
            for(int i=0;i<star.total;++i){
                I h=(star.s[i]-dotI(star.v[i],xi))/star.z[i];
                if(h.h>fixture_limit.h)fixture_limit=h.hi();
            }
            auto start_gains=stair_raised;
            step_limit=10000;step_rounds=3;
            for(auto& h:real)AXIS(i){
                Shift q=h.q;
                int at=-1;I t=0;
                for(int a=0;a<int(q.ext.size());++a){
                    const auto& w=q.ext[a];
                    I A=w.v[i]/q.length[i];
                    if(A.l>w.s.h){
                        if(at!=-1)throw domain_error("two real closing walls");
                        t=w.s/A;at=a;
                    }
                }
                if(at<0)throw domain_error("actual edge not enclosed");
                q.ext.erase(q.ext.begin()+at);
                {
                    int which=tie_level;tie_level=2;
                    int possible=0;I longest=0;
                    const auto& w=h.q.ext[at];
                    AXIS(k){
                        I a=w.v[k]/q.length[k];
                        if(a.l>w.s.h){
                            possible|=bit(k);
                            I u=w.s/a;
                            if(u.h>longest.h)longest=u.hi();
                        }
                    }
                    if(countbits(possible)>1){
                        Ties list(q,i,3000);
                        if(!list.complete||list.common(possible).l>longest.h)
                            throw domain_error("missing simultaneous closing");
                        ++checked_ties;
                    }
                    if(i==0){
                        Index untested{};untested.fill(-1);
                        Data marks;
                        tie_rows(q,marks,untested,xi,true);
                        tested_pairs+=marks.size();
                        check(marks,"pair envelope after withholding a wall");
                    }
                    tie_level=which;
                }
                for(auto l:{I(0),t.lo()/2,t.lo()})
                    if(stair_floor(q,i,l).l>t.h)throw domain_error("missed actual length");
                ++tested_steps;
            }
            fixture_limit=1;return_caps=old_caps;
            if(tie_reverse<=start_reverse)throw domain_error("missing common reverse tests");
            cout<<"COMMON_DELTA "<<tie_reverse-start_reverse<<" prices "
                <<tie_height_gains-start_delta<<" gains"<<endl;
            if(tested_steps!=328||start_gains==stair_raised||!stair_dotted)
                throw domain_error("unexercised edge length table");
            if(!tested_pairs||!checked_ties||!ue_levels)throw domain_error("no simultaneous controls");
            cout<<"TIE_LIFT "<<checked_ties<<" common openings "<<tested_pairs<<" rows "
                <<ue_levels<<" levels"<<endl;
            cout<<"STAIR_LIFT "<<tested_steps<<" directed edges raised "<<stair_raised-start_gains
                <<" tested "<<stair_tried<<" dotted "<<stair_dotted<<endl;
            int old_cells=cell_dimension;cell_dimension=4;
            if(cell_obstruction(ws)||cell_obstruction(broad))throw domain_error("false closed face");
            star.cells=ClosedCells(ws);
            ClosedCells& actual_cells=star.cells;
            int verified=0;
            for(int J=1;J<=all;++J)if(countbits(J)>=2&&countbits(J)<=4&&actual_cells.closed(J)){
                ++verified;
                for(auto& w:ws)if(!(J&w.mask)){
                    int S=all^J;
                    if((dotI(w.beta,matvec(res[S].C,w.beta,S),S)-square(w.z)).h<0)
                        throw domain_error("unexpected intersection in a closed face");
                }
            }
            if(!verified)throw domain_error("no closed faces");
            cout<<"CLOSED_FACES "<<verified<<" through dimension four"<<endl;
            int old_links=finite_links;
            finite_links=1;
            long long previous_links=checked_openings;
            int old_filled=filled_edges;
            filled_edges=3;
            long long old_occupied=occupied_test;
            int old_side=opposite_side;
            opposite_side=4;
            Data bound;
            int full=0,returned=0,prices=0,sealed=0;
            long long was_test=side_extent,was_price=return_pure;
            long long first_caps=rc_trials,first_levels=rc_levels;
            int calls=0,kept_caps=return_caps,delta_checks=0;
            auto dbefore=delta_trials,dprices=delta_prices;
            auto old_cuts=ee_tests,old_direct=ee_direct,old_spans=ee_spans;
            int kept_ranges=exit_ranges;
            {
                Plane P;Vec f{},X{};
                if(d.exclude(nullptr,nullptr,&X,nullptr,&f,nullptr,&P))
                    throw domain_error("actual height band");
                star.ranges(f,X,P);
                for(int a=0;a<star.total;++a){
                    I h=(star.s[a]-dotI(star.v[a],xi))/star.z[a];
                    if(star.band[a].l>h.h||star.band[a].h<h.l)throw domain_error("exterior band");
                }
                star.ranges(xi,matvec(U,xi),Plane{});
            }
            auto one_corner=[&](const Shift& h){
                if(!h.valid)throw domain_error("unknown endpoint");
                AXIS(j){
                    Shift q=h;
                    int at=-1;I t=0,cap=1;
                    for(int a=0;a<int(q.ext.size());++a){
                        auto& e=q.ext[a];
                        I A=e.v[j]/q.length[j];
                        if(A.l>e.s.h){
                            if(at!=-1)throw domain_error("two actual exits");
                            at=a;t=e.s/A;
                            // Only the height of the actual closing wall
                            // is assumed for this control on a real chamber.
                            cap=pos((q.r.s[e.id]-dotI(q.r.v[e.id],xi))/q.r.z[e.id]).hi();
                        }
                    }
                    if(at<0)throw domain_error("unseen actual exit");
                    I cost=pos(square(q.ext[at].v[j]/q.length[j])-square(q.ext[at].s))/square(q.ext[at].z);
                    I reverse=reverse_cap(cost,cap);
                    Vec value{};
                    AXIS(k){
                        int a=q.ids[k];
                        value[k]=(q.r.s[a]-dotI(q.r.v[a],xi))/q.r.z[a];
                    }
                    I H=(1+dotI(q.mult,value))/q.time,Y=dotI(q.UU[j],value);
                    if(t.h<unit&&((t*H-Y)/root(1-square(t))).l>reverse.h)throw domain_error("reverse height angle");
                    SideGap direct(q,j);
                    I lower=direct.improve(0);
                    if(lower.l>t.h)throw domain_error("failed opposite line");
                    if(direct.i>=0)++full;
                    if(direct.i>=0&&direct.opposite!=q.ext[at].id)++returned;
                    q.ext.erase(q.ext.begin()+at);
                    SideGap hidden(q,j);
                    if(hidden.i>=0)++sealed;
                    I a=hidden.improve(0);
                    if(a.l>t.h||stair_floor(q,j,a).l>t.h)throw domain_error("failed returned contact");
                    I price=stair_floor(q,j,a,-1,cap);
                    q.axis(bound,j,price);
                    for(int row=1;row<=3;++row){
                        return_caps=row;exit_ranges=row-1;
                        I stronger=stair_floor(q,j,a,-1,cap);
                        q.axis(bound,j,stronger);++calls;
                    }
                    for(int row:{4,5}){
                        return_caps=row;exit_ranges=2;
                        I u=stair_floor(q,j,a,-1,cap,true);
                        I rhs=root(pos(1-square(u.lo())));
                        if((H-Y).l>rhs.h)throw domain_error("return height difference");
                        q.add(bound,1,q.UU[j],rhs);++delta_checks;
                    }
                    return_caps=kept_caps;exit_ranges=kept_ranges;
                    ++prices;
                }
            };
            for(auto& h:real)one_corner(h.q);
            // Use the original order of the walls in the one-step frame.
            Index original{};
            AXIS(i)original[i]=i;
            for(int a=0;a<int(ws.size());++a)EACH(i,ws[a].mask){
                original[i]=n+a;
                one_corner(Shift(star,original));
                original[i]=i;
            }
            if(prices!=392||!full||side_extent==was_test||return_pure==was_price)
                throw domain_error("incomplete return-side control");
            check(bound,"price at the returned edge");
            if(delta_checks!=784||delta_trials<=dbefore||delta_prices<=dprices)
                throw domain_error("missing return height comparisons");
            cout<<"DELTA_CONTROL "<<delta_checks<<" edges "<<delta_trials-dbefore
                <<" alternatives "<<delta_prices-dprices<<" gains"<<endl;
            // The fixture checks the scalar height step when it is stronger.
            I trial=pure_price(fracI(24,25),fracI(11,20));
            if(trial.l<=fracI(24,25).h||j_lower(trial).h>fracI(403,500).h)
                throw domain_error("pure price arithmetic");
            if(calls!=1176||rc_trials==first_caps||rc_levels==first_levels)
                throw domain_error("missing lift caps");
            if(ee_tests<=old_cuts||ee_direct<=old_direct)throw domain_error("missing band tests");
            cout<<"EXIT_RANGES "<<calls<<" directed "<<ee_tests-old_cuts<<" pairs "
                <<ee_direct-old_direct<<" projections "<<ee_spans-old_spans<<" components"<<endl;
            cout<<"EXIT_HEIGHT "<<calls<<" comparisons "<<rc_trials-first_caps
                <<" heights "<<rc_levels-first_levels<<" bands"<<endl;
            cout<<"RETURN_SIDE_CONTROL "<<prices<<" steps "<<full<<" sides "<<returned
                <<" further "<<sealed<<" hidden "<<side_spectrum<<" spectrum "
                <<return_pure-was_price<<" prices"<<endl;
            if(!reverse_angles)throw domain_error("missing reverse angles");
            cout<<"REVERSE_ANGLE "<<prices<<" directed checks "<<reverse_angles<<" bounds"<<endl;
            opposite_side=old_side;
            cout<<"OCCUPIED_EDGES "<<occupied_test-old_occupied<<" tests "<<occupied_q
                <<" at q "<<occupied_old<<" at p "<<occupied_recip<<" trims"<<endl;
            filled_edges=old_filled;
            cout<<"FINITE_LEVELS "<<checked_openings-previous_links<<" checks "
                <<forbidden_openings<<" forbidden"<<endl;
            finite_links=old_links;cell_dimension=old_cells;
            step_limit=140;step_margin=20;step_width=0;step_rounds=2;
            vector<int> masks;
            for(auto& a:real){
                int m=0;AXIS(j)m|=bit(a.q.ids[j]);masks.push_back(m);
            }
            Data part=d.shortlist(xi),joined=d;
            int edges=0,certified=0;
            int old=line_slots;line_slots=12;
            for(int a:masks)for(int b:masks)if(a<b&&countbits(a&b)==n-1){
                ++edges;
                Star omitted(ws);
                EACH(j,a^b)omitted.omit[j]=true;
                HiddenEdge h(omitted);
                if(!h.init(a&b))continue;
                if(h.impose(joined,part))throw domain_error("missed a true endpoint");
                ++certified;
            }
            line_slots=old;
            if(edges!=164||!certified||!line_tests)throw domain_error("incomplete edge control");
            check(joined,"missing endpoints");
            cout<<"TWO_ENDS_LIFT "<<certified<<"/"<<edges<<" comparisons "<<line_tests
                <<" cuts "<<line_gaps<<endl;
        }
        int oldSharing=enforce_sharing;enforce_sharing=2;
        int represented=0;
        auto oldTests=opposite_tests;
        opposite_tests=3;
        int confirmed=0;
        auto previous=all_hits;
        for(size_t mask=0;mask+1<(size_t(1)<<ws.size());++mask){
            List selected;
            for(size_t j=0;j<ws.size();++j)if(mask&bit(j))selected.push_back(ws[j]);
            Star reduced(selected);
            Corners sample=spherical_subsets(reduced,xi);
            for(size_t j=0;j<ws.size();++j)if(!(mask&bit(j))){
                ExtraChoice a(ws[j],Data{});
                AXIS(i)a.contacts[i]=a.b[i];
                for(int k=n;k<reduced.total;++k)
                    a.contacts[k]=pos(contact(ws[j],selected[k-n]));
                {
                    ExtraChoice w=a;
                    if(!outside_chart(reduced,w.z,w.b,w.v,w.s,w.contacts))
                        throw domain_error("actual wall outside Schur chart");
                    AXIS(i)if(!cross_interval(w.b[i],a.b[i])||!cross_interval(w.v[i],a.v[i]))
                        throw domain_error("actual spatial vector outside chart");
                    if(!cross_interval(w.s,a.s))throw domain_error("actual time outside chart");
                    ++confirmed;
                }
                for(auto& vertex:sample){
                    if(!vertex.project(a))throw domain_error("inconsistent projection of hidden wall");
                    ++represented;
                }
                check(a.add,"hidden wall over actual vertices");
            }
            if(mask){
                Data retained=d;
                if(corner_support(retained,selected))
                    throw domain_error("lost real wall in joint vertex tests");
                check(retained,"joint vertex subset");
                extra_levels=2;extra_count=10;extra_axes=3;extra_limit=12;
                if(deeper_walk(retained,selected))
                    throw domain_error("no path through actual vertices");
                extra_levels=0;
            }
        }
        if(!confirmed||!opposite_tries)throw domain_error("untested exterior chart");
        if(!further_trials||!further_nodes)throw domain_error("untested longer path");
        cout<<"FARTHER_LIFT "<<further_trials<<" completed "<<further_calls<<" choices "<<further_nodes<<endl;
        cout<<"OUTSIDE_LIFT "<<confirmed<<" checked "<<opposite_tries<<" tightened "<<opposite_pivots<<endl;
        if(!link_lengths||!forced_pairs)throw domain_error("unexercised mandatory incidence");
        cout<<"REQUIRED_EDGE_LIFT "<<forced_pairs<<"/"<<count_incidence<<" shared lengths "
            <<link_lengths<<" rows "<<link_rows<<endl;
        enforce_sharing=oldSharing;
        opposite_tests=oldTests;
        if(all_hits==previous||!represented)throw domain_error("missing joint projection test");
        cout<<"ALL_CORNERS_LIFT "<<real.size()<<" projections "<<represented
            <<" complete "<<all_hits-previous<<" pruned "<<all_prunes<<endl;
        cout<<"WINDOW_CONTROL_LIFT "<<window_cuts<<"/"<<window_tests<<" pruned "<<window_cases
            <<" trims "<<window_trims<<" replay "<<recalled_vertices-prior<<endl;
        if(!window_cuts||!window_cases||!window_trims)throw domain_error("unexercised edge window");
        all_depth=0;all_rows=1;all_price=0;
        if(!external_checks||!external_shifts)throw domain_error("no original reference test");
        cout<<"SECOND_LIFT "<<external_checks<<" unscreened "<<external_shifts<<endl;
    }
    {
        const int oldFast=fast,oldSpend=spend;
        spend=0; // price every axis, including all multi-axis walls
        tilts=2;fast=11;secants=3;share=3;mutual=3;vector_steps=3;memo=4;
        I norm=dotI(xi,matvec(C,xi));
        prior=int(i128(norm.l)*10000/unit);
        if(prior<9000||prior>=10000)throw domain_error("wrong actual energy floor");
        Data test=d;Vec X{},normal{};
        if(test.exclude(nullptr,nullptr,&X,nullptr,&normal))throw domain_error("prior pressure at p");
        int frame_saved=frames;frames=4;
        long long before_frames=frame_count;
        at_origin(test,X,&normal,&xi);
        Vec actual_X=matvec(U,xi);
        frame_rows(test,actual_X,xi,fracI(prior,10000));
        frame_rows(test,actual_X,normal,fracI(prior,10000));
        if(frame_count-before_frames!=12)throw domain_error("missing orthogonal coordinates");
        check(test,"upper energy in every frame");
        cout<<"FRAME_LIFT "<<frame_count-before_frames<<" upper rows "<<frame_tighter<<" tightened"<<endl;
        {
            int previous=multiply;
            long long calls_before=mul_calls,paid_before=mul_paid,terms_before=mul_terms;
            for(int mode=1;mode<=3;++mode){
                multiply=mode;
                Vec trial=fracI(mode,4)*xi;
                ProductUpper cert(trial,normal);
                cert.prepare(test,X);
                cert.fit(0);
                cert.impose(test,fracI(prior,10000),true);
                check(test,"product certificate at an approximate trial");
                // Any nonnegative weights still give necessary inequalities.
                // Exercise an unbalanced residual and an arbitrary square.
                Vec v{};v[0]=1;v[1]=-1;
                int last=cert.lines.size();
                cert.insert(v,fracI(1,7),true);
                cert.basis[0]={last,last};cert.weight[0]=.137;
                cert.weight[1]=-.002;cert.weight[2]=0;
                cert.impose(test,fracI(prior,10000),true);
                check(test,"perturbed products including a square");
            }
            // Sum f_i <= a implies f'C f <= D a^2 for D >= max C_ii.
            // The product f_i(a-sum f_j) gives the complete majorant.
            Vec bounds{},wide{},unit_row{},zero{};
            bounds.fill(I::raw(0,unit/32));wide.fill(I::raw(0,unit));unit_row.fill(1);
            Data box;
            box.add(-unit_row,-fracI(1,32));
            int D=1;
            AXIS(i)D=max(D,int((C[i][i].h+unit-1)/unit));
            ProductUpper impossible(zero,bounds);
            impossible.prepare(box,wide);
            impossible.weight.fill(0);
            int last=impossible.lines.size();
            impossible.insert(-unit_row,-fracI(1,32));
            AXIS(i){impossible.weight[i]=D;impossible.basis[i]={2*i,last};}
            impossible.impose(box,fracI(2*D,1024),true);
            if(!box.exclude())throw domain_error("lost contradictory upper bound");
            cout<<"PRODUCT_LIFT "<<mul_calls-calls_before<<" trials "<<mul_paid-paid_before
                <<" sums "<<mul_terms-terms_before<<" terms with empty simplex"<<endl;
            multiply=previous;
        }
        frames=frame_saved;
        int old=all_depth;all_depth=3;
        sparse_shift=1;
        Star star(ws);
        Corners actual=spherical_subsets(star,xi);
        {
            Data rows,original;
            initial_e8_rows(original,ws);
            if(!original.size())throw domain_error("no original E8 tube price");
            check(original,"original E8 tube");
            Data fork;
            int fork_rows=fork_edge_rows(fork,ws,true);
            if(fork.impossible)throw domain_error("actual D7 exterior wall rejected by cost floor");
            if(fork_rows<2)throw domain_error("actual D7 perpendicular end yielded too few displacement rows");
            check(fork,"D7 edge and original end wall");
            I k=4*square(cosines[5]);
            if((fracI(79,30)-k).l<=0)throw domain_error("D8 sole long-tip cost");
            if((2+root(fracI(1,2))-k).l<=0)throw domain_error("D8 mixed-contact cost");
            if((3*(root(79)-8)/7).h>=unit/2)throw domain_error("D8 contact with the new end");
            for(auto [c,u]:{pair{fracI(1,2),fracI(1,2)},pair{fracI(1,4),fracI(7,8)}}){
                auto ratio=[&](I g){
                    I p2=2*square(g+c);
                    return 2*(p2+u-1)/(2*p2+u-1);
                };
                if(ratio(cosines[4]).l<=square(fracI(19,20)).h)throw domain_error("D8 finite opening lower endpoint");
                if(ratio(1).h>=square(fracI(99,100)).l)throw domain_error("D8 finite opening upper endpoint");
                if(c.l==unit/2?ratio(1).h>=square(fracI(971,1000)).l:
                     ratio(cosines[4]).l<=square(fracI(98,100)).h)
                    throw domain_error("D8 attachment gap");
            }
            cout<<"FORK_EDGE_LIFT "<<fork_rows<<" D7 rows 9 D8 comparisons"<<endl;
            int found=0,contacts=0,perpendicular=0,measured_lengths=0;
            for(const auto& corner:actual){
                const Shift& q=corner.q;
                if(q.e8_mask){
                    ++found;
                    Mat undecided=q.B;
                    undecided[0][1]=undecided[1][0]=I::raw(-unit/2,0);
                    if(e8_component(undecided,q.CC))throw domain_error("uncertain E8 bond");
                    for(const auto& w:q.ext){
                        I cost=dotI(w.b,matvec(q.CC,w.b));
                        if(cost.h<(4*square(cosines[5])*square(w.z)).l)
                            throw domain_error("E8 contact cost on actual chamber");
                        ++contacts;
                    }
                    tube_rows(q,rows,Vec{},nullptr);
                }
                // The two disjoint walls of the actual chamber bound a
                // perpendicular edge on a seven-node retaining diagram.
                AXIS(i){
                    I floor=perpendicular_edge_floor(q,i);
                    if(floor.l<=unit)continue;
                    for(const auto& w:q.ext){
                        Vec b=w.b;b[i]=0;
                        I cost=dotI(b,matvec(q.CC,b));
                        if(cost.l<=square(w.z).h)continue;
                        if(cost.h<(floor*square(w.z)).l)
                            throw domain_error("short perpendicular edge on actual chamber");
                        ++perpendicular;
                        if(w.b[i].h>=(w.z/2).l)continue;
                        for(const auto& end:q.ext){
                            if(end.id==w.id||end.s.l<=0)continue;
                            I slope=end.v[i]/q.length[i];
                            if(slope.l<=end.s.h)continue;
                            bool pure=true;
                            AXIS(j)if(j!=i&&end.b[j].h>=(end.z/2).l)pure=false;
                            if(!pure)continue;
                            I g=snap(star.angles[end.id][w.id]/(star.z[end.id]*star.z[w.id]));
                            if(g.l<=0)continue;
                            I parameter=perpendicular_edge_parameter(cost/square(w.z),g);
                            I measured=root(pos(1-square(end.s/slope)));
                            if(!cross_interval(parameter,measured))
                                throw domain_error("wrong length at actual perpendicular edge");
                            ++measured_lengths;
                        }
                    }
                }
            }
            if(found!=2||contacts!=6||!rows.size()||!perpendicular)
                throw domain_error("incomplete E8 tube control");
            check(rows,"E8 tube at both actual vertices");
            cout<<"E8_TUBE_LIFT "<<found<<" vertices "<<contacts<<" exterior walls "
                <<rows.size()<<" rows "<<perpendicular<<" short-edge checks "
                <<original.size()<<" original rows"<<endl;
            I label_cost=4*square(cosines[8]),threshold=fracI(15155,16384);
            I g2=(label_cost-1)*(1/square(threshold)-1);
            if(!measured_lengths||g2.h>=unit/2)
                throw domain_error("unverified E8 singleton length or label gap");
            I exact=perpendicular_edge_parameter(label_cost,fracI(1,2));
            if(exact.l<=threshold.h||exact.h>=unit)
                throw domain_error("empty E8 parameter control");
            I h=9/(label_cost-1)-3,alpha=3*root(label_cost)/(2*(label_cost-1));
            I beta=root((label_cost-fracI(3,4))/(label_cost-1));
            if((fracI(5,3)*pos(alpha-beta*root(h+fracI(3,25)))).h>=unit/2)
                throw domain_error("E8 second-end contact gap");
            I v0=root((label_cost-fracI(3,4))/(9*(label_cost-3)));
            if(v0.l<=fracI(5,6).h||v0.h>=fracI(9,10).l||h.l<=fracI(3,8).h)
                throw domain_error("E8 second-end finite labels");
            cout<<"E8_EDGE_LIFT "<<measured_lengths<<" measured lengths 1 label gap 2 second-end comparisons"<<endl;
        }
        {
            Index seed{};AXIS(j)seed[j]=j;
            KnownCorners full(star,seed);
            if(full.vertices.size()!=41||!full.boundary.empty())
                throw domain_error("incomplete Bugaenko corner reconstruction");
            {
                // Use measured enclosures for this chamber, including
                // its own scale and an unrestricted ridge price.
                I reach=1,ht=0;
                int checks=0;
                for(auto& corner:actual){
                    const auto& q=corner.q;
                    if(q.time.l>reach.l)reach=q.time.lo();
                    for(auto& w:q.ext){
                        I s=w.s/w.z;
                        if(s.h>ht.h)ht=s.hi();
                        ++checks;
                    }
                }
                I bound=(ht/reach).hi();
                DiameterFloor rule(bound);rule.initial(ws,1);
                I delta=I(1)/square(reach);
                if(rule.gap.h<delta.h||rule.floor()<=0||checks!=123)
                    throw domain_error("false diameter bound at the initial vertex");
                for(auto& corner:actual){
                    const auto& q=corner.q;
                    DiameterFloor shifted(bound);
                    shifted.bound(q.time,1);
                    for(auto& w:q.ext)shifted.wall(w.s,w.z);
                    if(shifted.gap.h<delta.h)
                        throw domain_error("false diameter bound after a move");
                }
                cout<<"DIAMETER_LIFT 41 vertices "<<checks<<" distances floor "<<rule.floor()<<endl;
            }
            int retained=0,exposed=0,locked=0,prices=0;
            for(int hidden=0;hidden<star.total;++hidden){
                Star partial=star;partial.omit[hidden]=true;
                int expected=0;
                for(auto& v:full.vertices)if(!(v.mask&bit(hidden))){++expected;seed=v.ids;}
                KnownCorners known(partial,seed);
                if(int(known.vertices.size())!=expected||known.boundary.empty()||
                    known.excludes(star,hidden))throw domain_error("lost a hidden H8 wall");
                retained+=expected;exposed+=known.boundary.size();
                for(int a=0;a<star.total;++a)if(a!=hidden&&known.closed(bit(a))){
                    bool witness=false;
                    for(auto& v:known.vertices)witness|=bool(v.mask&bit(a));
                    if(witness){
                        if(star.angles[hidden][a].l<=(star.z[hidden]*star.z[a]).h)
                            throw domain_error("saturated facet still meets the hidden wall");
                        ++locked;
                    }
                }
                Data d;auto trials=known.requests(d,xi);
                check(d,"all measured corners after hiding a wall");
                prices+=d.size();
                for(auto& e:trials){
                    auto& v=known.vertices[e.corner];
                    int next=(v.mask^bit(v.ids[e.axis]))|bit(hidden);
                    if(!full.contains(next))throw domain_error("incorrect unseen corner");
                }
            }
            if(!prices||!locked||!retained||!exposed)
                throw domain_error("missing tests on the boundaries of known faces");
            cout<<"FRONTIER_LIFT "<<full.vertices.size()<<" vertices "<<retained<<" kept "
                <<exposed<<" edges "<<locked<<" saturated "<<prices<<" rows"<<endl;
        }
        for(const auto& a:actual)a.q.prior_energy(test);
        if(secant_other!=41||secant_mixed!=1)throw domain_error("incomplete energy test");
        check(test,"inherited energy at all 41 vertices");
        {
            int before=memo;memo=5;
            long long initial=table_reuse;
            int checked=0;
            for(auto& a:actual)for(size_t j=0;j<a.q.ext.size();++j){
                Shift q=a.q;
                External other=q.ext[j];
                int mask=0;
                i64 largest=0;
                AXIS(i){
                    I v=other.v[i]/q.length[i];
                    if(v.l<=other.s.h)continue;
                    mask|=bit(i);
                    largest=max(largest,(other.s/v).h);
                }
                if(countbits(mask)<2)continue;
                q.ext.erase(q.ext.begin()+j);
                Index fixed{};fixed.fill(-1);Vec tie{};
                for(int retry=0;retry<2;++retry){
                    I predicted=1;
                    q.threshold(first(mask),0,tie,fixed,mask,&predicted);
                    if(predicted.l>largest)throw domain_error("lost a shared opposite");
                    ++checked;
                }
            }
            memo=before;
            if(!checked||table_reuse==initial)throw domain_error("contact cache untested");
            cout<<"COMMON_TABLE_CONTROL "<<checked<<" hidden opposites "<<table_reuse-initial
                <<" repeated "<<table_giveup<<" incomplete"<<endl;
        }
        {
            int old_clip=ray_clip;ray_clip=1;
            auto initial_credits=ry_credits,initial_lower=ry_lower;
            {
                // Orthogonal axes, the first opposite has two
                // positive spatial coefficients. The old coordinate
                // rectangle has a corner cut off by C_1 V_1+C_2 V_2.
                RayPrice p;
                p.mask=3;p.metric[0][0]=p.metric[1][1]=1;
                p.ceiling[0]=fracI(4,5).hi();p.ceiling[1]=fracI(3,4);
                Vec B{};B[0]=fracI(5,4);B[1]=fracI(1,2);
                p.remember(1,1,B);p.discount();
                if(p.cuts.size()!=1)throw domain_error("missing oblique row");
                Vec dir{};dir[0]=2;dir[1]=1;
                I value=p.unseen(dir,3);
                // The corner (1/2,3/4) attains 7/4.
                if(value.h<fracI(7,4).l||value.h>fracI(17501,10000).h)
                    throw domain_error("missed angular maximum");
                if(!p.unseen(Vec{},3).zero())throw domain_error("zero direction");
            }
            auto initial=ry_keep;int tested=0;

            // Use every exterior wall in the complete H8 fixture in turn.
            // For an exterior wall missing every edge, solve directly for
            // it, charging the remaining actual opposites as known rows.
            long long unseen_walls=0, unseen_rays=0,first_rays=0;
            auto start_lp=gp_prices, start_pivots=gp_pivots, start_gains=gp_gains;
            for(const auto& corner:actual){
                const auto& q=corner.q;
                RayPrice a;
                AXIS(i)AXIS(j)a.metric[i][j]=i==j?I(1):pos(q.K[i][j]);
                Vec fc{},xc{};
                AXIS(j){
                    int l=q.ids[j];
                    fc[j]=(star.s[l]-dotI(star.v[l],xi))/star.z[l];
                }
                AXIS(j)xc[j]=dotI(q.UU[j],fc);
                I hc=(1+dotI(q.mult,fc))/q.time;
                // Measure this example's own cap. No dimension-nine
                // bound is assumed in this test.
                I cap=0;
                for(int l=0;l<star.total;++l){
                    I h=(star.s[l]-dotI(star.v[l],xi))/star.z[l];
                    if(h.h>cap.h)cap=h.hi();
                }
                vector<pair<Vec,Vec>> missed;
                for(const auto& w:q.ext){
                    Vec A{};
                    int group=0;
                    AXIS(i){
                        A[i]=pos(w.v[i]/q.length[i]);
                        if(A[i].l>w.s.h)group|=bit(i);
                        else if(A[i].h>=w.s.l)throw domain_error("ambiguous actual edge");
                    }
                    if(group){
                        a.witness(group,w.s,A);a.remember(group,w.s,A,w.z);
                    }else{
                        AXIS(i)A[i]=A[i]/w.s;
                        Vec dir{};double total=0;
                        AXIS(i)if(w.b[i].l>0)total+=(q.length[i]*w.b[i]).mid();
                        if(!(total>0))throw domain_error("missing foot");
                        AXIS(i)if(w.b[i].l>0)
                            dir[i]=I::exact(i64(unit*(q.length[i]*w.b[i]).mid()/total));
                        missed.push_back({A,dir});
                    }
                }
                a.init();
                if(a.mask!=all)throw domain_error("incomplete H8 chart");
                for(const auto& [slope,foot]:missed){
                    ++unseen_walls;
                    Mat skip{};
                    // The tentative foot direction is dyadic. Check
                    // directly that this wall is first at that direction.
                    I high=dotI(foot,slope);
                    bool wins=true;
                    for(auto& a1:a.assigned)
                        if(dotI(foot,a1.A).h>=(high*a1.s).l)wins=false;
                    for(auto& w1:missed)
                        if(&w1.first!=&slope&&dotI(foot,w1.first).h>=high.l)wins=false;
                    if(wins){
                        auto start=gp_faces;
                        I cost=dotI(foot,matvec(a.metric,foot));
                        GalePrice gp;
                        I bound=gp.strengthen(a.metric,q.length,a.ceiling,foot,skip,a.assigned,cost,I(2),4,&q.B,&xc,hc,cap);
                        if(bound.h<high.l)throw domain_error("lost actual first cutter");
                        if(gp_faces>start)++first_rays;
                    }
                    AXIS(i)for(int j=0;j<i;++j){
                        Vec dir{};dir[i]=dir[j]=fracI(1,2);
                        I cost=dotI(dir,matvec(a.metric,dir));
                        GalePrice gp;
                        I top=gp.strengthen(a.metric,q.length,a.ceiling,dir,skip,a.assigned,cost,I(2),2,nullptr,&xc,hc,cap);
                        if(top.h<dotI(dir,slope).l)throw domain_error("Gale price rejected a real H8 wall");
                        ++unseen_rays;
                    }
                }
            }
            if(!gp_heights)throw domain_error("missing Gale height control");
            if(!gp_project||!gp_threshold)throw domain_error("missing projected spatial comparison");
            cout<<"GALE_PROJECTED_LIFT "<<gp_project<<" projections "<<gp_threshold<<" contact bounds"<<endl;
            cout<<"GALE_HEIGHT_LIFT "<<gp_heights<<" prices"<<endl;
            if(!first_rays||!unseen_rays||start_lp==gp_prices||start_pivots==gp_pivots||start_gains==gp_gains)
                throw domain_error("missing unseen-wall price regression");
            cout<<"GALE_LIFT 41 corners "<<unseen_walls<<" missing "<<unseen_rays<<" rays "
                <<gp_prices-start_lp<<" LPs "<<gp_pivots-start_pivots<<" pivots "
                <<gp_gains-start_gains<<" prices "<<first_rays<<" first"<<endl;
            // Hide the true opposite at each oriented edge in turn.
            // Reconstruct the new end from just the retained contacts
            // and the length and check the old vector in every LP row.
            int orientations=0,kept_tests=0;
            int observed=0,projected=0,priced_bands=0;
            int controls10=0,lifts10=0,prices10=0,joint11=0,prices11=0;
            long long rows_before=ct_rows;
            for(auto& corner:actual){
                const auto& q=corner.q;
                for(size_t h=0;h<q.ext.size();++h){
                    const auto& w=q.ext[h];
                    AXIS(i){
                        I A=w.v[i]/q.length[i];
                        if(A.l<=w.s.h)continue;
                        Shift other=q;
                        other.ext.erase(other.ext.begin()+h);
                        TurnPrice step(other,i);
                        Vec beta{};
                        AXIS(j)if(i!=j)beta[j]=pos(w.b[j]/w.z);
                        I k=pos(1-dotI(beta,matvec(step.D,beta)));
                        I z=both(w.z*root(k)/A,I::raw(0,unit));
                        I range=I::raw(0,unit);
                        if(!step.narrow(beta,range)||range.h<z.l||range.l>z.h||
                           !step.narrow(beta,z))
                            throw domain_error("true step lost by contact narrowing");
                        Star added=q.r;
                        int index=added.total;
                        step.transport(beta,z,added);
                        auto verify=[&](I proposed,I orig){
                            I a=proposed*q.r.z[w.id],b=z*orig;
                            if(a.h<b.l||b.h<a.l)throw domain_error("new wall in the original basis");
                        };
                        verify(added.s[index],q.r.s[w.id]);
                        AXIS(j)verify(added.v[index][j],q.r.v[w.id][j]);
                        for(int l=0;l<index;++l)if(l!=w.id)
                            verify(added.angles[index][l],q.r.angles[w.id][l]);
                        Data rows;rows.basics(false);
                        if(!step.impose(beta,z,rows,true))
                            throw domain_error("second endpoint contact lost");
                        check(rows,"second endpoint rows");
                        {
                            Data extra;
                            auto count=jr11_finite;
                            if(!JointReturns(step).extend(beta,z,extra,xi,0,w.id))
                                throw domain_error("joint vertex rows excluded a measured edge");
                            if(jr11_finite>count)++joint11;
                            prices11+=extra.size();
                            check(extra,"common magnitudes after restoring an opposite");
                        }
                        {
                            // Hide the true wall from the entire chamber and
                            // re-use that same lifted wall at the other corners.
                            Star remaining=q.r;
                            remaining.omit[w.id]=true;
                            AcrossCorners peers;
                            peers.hidden=w.id;
                            for(auto& test:actual){
                                const Index& ids=test.q.ids;
                                if(find(ids.begin(),ids.begin()+n,w.id)==ids.begin()+n)
                                    peers.add_frame(remaining,ids);
                            }
                            Data side;
                            if(!peers.lift(step,beta,z,side,true))
                                throw domain_error("lost real opposite across corners");
                            check(side,"return at another corner");
                        }
                        Data seed;seed.basics(false);
                        // The benchmark knows a tiny interval containing
                        // each original coordinate. Price the projected
                        // union against those rows with a zero proposal.
                        AXIS(k){
                            Vec e{};e[k]=1;
                            seed.add(e,xi[k].lo());
                            seed.add(-e,-xi[k].hi());
                        }
                        Data cuts;
                        TurnEnvelope support(step);
                        auto before=te_unions;
                        support.apply(cuts,seed,Vec{},true,2,5000,true);
                        if(te_unions!=before){
                            ++observed;
                            bool hit=false;
                            StepList full;full.build(other.CC,other.B,i,n);
                            for(auto& c:support.bands)if(c.z.l<=z.h&&c.z.h>=z.l){
                                auto u=TurnEnvelope::contacts(full.patterns.at(c.pattern));
                                bool match=true;
                                AXIS(l)if(u[l].h<beta[l].l||u[l].l>beta[l].h)match=false;
                                if(!match)continue;
                                check(c.rows,"one genuine projected band");
                                hit=true;++priced_bands;
                            }
                            if(!hit||cuts.impossible)throw domain_error("true opposite lost in projected LP");
                            check(cuts,"band projection for next edge");
                            {
                                ReturnSupport joint;
                                Data test=seed;
                                Vec full{};full.fill(I::raw(0,unit));
                                if(joint.project(test,Vec{},full,full,support,true)||!joint.live)
                                    throw domain_error("actual projected return not covered");
                                check(test,"common return caps");
                                ++controls10;lifts10+=joint.live;
                                prices10+=test.size()-seed.size();
                            }
                            projected+=cuts.size();
                        }
                        ++orientations;
                        int key=w.id;
                        I hnew=(q.r.s[key]-dotI(q.r.v[key],xi))/q.r.z[key];
                        if(q.ids[i]==i&&xi[i].l>=hnew.h&&xi[i].l>=unit/128){
                            Data crossed;crossed.basics(false);
                            I b=xi[i].lo();
                            if(!TurnPrice(other,i,i,b).impose(beta,z,crossed,false))
                                throw domain_error("released mark contact lost");
                            check(crossed,"off-facet endpoint");
                        }
                        AXIS(j)if(j!=i&&q.ids[j]==j&&xi[j].l>=hnew.h){
                            Data sub;sub.basics(false);
                            if(!TurnPrice(other,i,j).impose(beta,z,sub,false))
                                throw domain_error("retained facet contact lost");
                            check(sub,"retained facet endpoint");
                            ++kept_tests;
                            break;
                        }
                    }
                }
            }
            if(!joint11||!prices11)throw domain_error("absent restored joint comparison");
            cout<<"JOINT_STEP_LIFT "<<joint11<<" edges "<<prices11<<" rows"<<endl;
            if(!cs8_axis||!cs8_visits||!cs8_bands)throw domain_error("absent shared return rays");
            for(size_t k=0;k<ws.size();++k){
                List partial=ws;
                partial.erase(partial.begin()+k);
                Data row;
                if(!check_first_opposite(row,ws[k],partial,true))
                    throw domain_error("lost first replacement");
                check(row,"first replacement from a partial assignment");
            }
            if(!cs8_marginal)throw domain_error("first replacement untested");
            {
                int pairs=0;long long start=ct_chords;
                for(size_t h=0;h<ws.size();++h){
                    auto& w=ws[h];
                    if(!w.p->dotted||w.y.l<unit/50)continue;
                    i64 low=w.y.l-unit/100,high=min(w.p->zmax.h,w.y.h+unit/100);
                    List range{Wall(*w.p,I::raw(low,high))};
                    if(!range[0].possible)throw domain_error("missing test interval");
                    for(size_t j=0;j<ws.size();++j)if(j!=h){
                        range.push_back(ws[j]);
                        Star test(range);
                        ReverseContact back(test,n+1);
                        Range kept=back.support(n);
                        if(!back.ready||kept.empty()||kept.hi<w.y.l||kept.lo>w.y.h)
                            throw domain_error("changed closing wall after contact recovery");
                        Data extra;
                        if(!back.apply(extra,-1,true))
                            throw domain_error("lost a measured earlier opposite");
                        check(extra,"earlier wall rows");
                        ++pairs;
                        range.pop_back();
                    }
                    Index ids{};AXIS(j)ids[j]=j;
                    int i=w.anchor;ids[i]=n;
                    Star trial(range);Shift q(trial,ids);
                    if(!q.valid||!q.edge.valid||q.released!=i)continue;
                    TurnPrice chart(q,i);
                    I f=(w.s-dotI(w.v,xi))/w.z;
                    I rho=w.y*root(pos(1-w.p->q))/roots[i];
                    I H=(1-root(pos(1-square(rho)))*dotI(U[i],xi))/rho;
                    Data proof;
                    for(int sign:{1,-1})for(int cost:{-2,0,1}){
                        Vec b{};b[i]=cost;
                        chart.upper(proof,{sign,b},sign*H+cost*f);
                    }
                    check(proof,"dotted change of origin on a second edge");
                }
                if(!pairs||ct_chords==start||!rc9_clean)
                    throw domain_error("untested reverse contractions");
                cout<<"REVERSE_TURN_LIFT "<<pairs<<" pairs "<<ct_chords-start
                    <<" chords "<<rc9_clean<<" original intervals"<<endl;
            }
            cout<<"SHARED_RETURN_LIFT "<<cs8_bands<<" lifts "<<cs8_visits<<" frames "
                <<cs8_axis<<" rows "<<cs8_marginal<<" original"<<endl;
            if(orientations!=41*n||ct_rows==rows_before||!kept_tests)
                throw domain_error("missing second endpoint rows");
            cout<<"TURN_LIFT "<<orientations<<" axes "<<ct_rows-rows_before<<" rows "
                <<kept_tests<<" retained"<<endl;
            if(!af15_tested||!af15_prices||!af15_disjoint)throw domain_error("missing contact comparison");
            cout<<"EXIT_CONTACT_LIFT "<<af15_tested<<" diagrams "<<af15_prices<<" rows "
                <<af15_disjoint<<" disjoint intervals"<<endl;
            if(!rp14_pairs||!rp14_main)throw domain_error("missing unscaled contacts");
            cout<<"RETAINED_PAIR_LIFT "<<rp14_pairs<<" prices "<<rp14_main<<" multiple"<<endl;
            if(!ct_lateral||!ct_leave)throw domain_error("absent cross-facet comparison");
            cout<<"RELEASE_LIFT "<<ct_leave<<" tested "<<ct_lateral<<" shadows"<<endl;
            if(!ct_forests)throw domain_error("absent finite comparison");
            cout<<"TURN_FOREST_LIFT "<<ct_forests<<" tests "<<ct_lost<<" rejected"<<endl;
            cout<<"HULL_LIFT "<<observed<<" axes "<<priced_bands<<" bands "<<projected<<" rows"<<endl;
            if(!observed||!projected||!priced_bands)throw domain_error("missing projected LP controls");
            if(!controls10||lifts10<controls10||!prices10)throw domain_error("missing return prices");
            cout<<"DIRECTION_SUPPORT_LIFT "<<controls10<<" tests "<<lifts10
                <<" choices "<<prices10<<" common rows"<<endl;
            {
                auto called=ve14_tried;auto split=ve14_parts;
                Data fixed;fixed.basics(false);
                AXIS(k){
                    Vec e{};e[k]=1;
                    fixed.add(e,xi[k].lo());fixed.add(-e,-xi[k].hi());
                }
                for(size_t h=0;h<ws.size();++h){
                    const auto& wall=ws[h];
                    if(!wall.p->dotted||wall.y.l<unit/50)continue;
                    List range=ws;
                    range[h]=Wall(*wall.p,I::raw(wall.y.l-unit/100,min(wall.p->zmax.h,wall.y.h+unit/100)));
                    AXIS(i)if(i!=wall.anchor&&EarlierTurn{wall.anchor,i}.test(range,fixed,2))
                        throw domain_error("lost an actual wall after subdividing a return");
                }
                if(ve14_tried==called||ve14_parts==split)throw domain_error("untested early disjunction");
                cout<<"EARLIER_TURN_LIFT "<<ve14_tried-called<<" frames "<<ve14_parts-split<<" splits"<<endl;
                auto start=cr13_complete;
                int checked=0;
                for(size_t a=0;a<ws.size();++a){
                    List before=ws;before.erase(before.begin()+a);
                    Data seed;seed.basics(false);
                    AXIS(k){
                        Vec e{};e[k]=1;
                        seed.add(e,xi[k].lo());seed.add(-e,-xi[k].hi());
                    }
                    if(corner_exits(seed,before,true))
                        throw domain_error("lost a genuine corner exit");
                    check(seed,"several simultaneous replacements");
                    ++checked;
                }
                if(!checked||start==cr13_complete)throw domain_error("untested joint exit");
                if(!ce15_asked)throw domain_error("untested simultaneous LP");
                cout<<"FRAME_PRICE_LIFT "<<ce15_asked<<" tests"<<endl;
                cout<<"CORNER_EXIT_LIFT "<<checked<<" sets "<<cr13_complete-start<<" trials"<<endl;
            }
            Vec at=matvec(U,xi);
            for(size_t m=0;m<=ws.size();++m){
                List fixed(ws.begin(),ws.begin()+m),pool(ws.begin()+m,ws.end());
                Data fast;
                ray_prices(fast,fixed,pool,xi,at,true);
                if(!fast.size())throw domain_error("no common ray");
                check(fast,"directions at the maximum");
                ++tested;
            }
            {
                auto before=pd10_rows,views=pd10_trials;
                int checks=0;
                for(unsigned mask=1;mask+1<(1u<<ws.size());++mask){
                    List fixed,left;
                    int remaining=0;
                    for(int k=0;k<int(ws.size());++k){
                        if(mask&bit(k))fixed.push_back(ws[k]);
                        else {left.push_back(ws[k]);remaining|=ws[k].mask;}
                    }
                    Data rows;
                    if(!pending_supports(rows,fixed,left,remaining,true)||left.size()+fixed.size()!=ws.size())
                        throw domain_error("real unassigned opposite removed");
                    check(rows,"second frame envelope for a pending axis");
                    ++checks;
                }
                if(pd10_rows==before||pd10_trials==views)throw domain_error("pending steps untested");
                cout<<"PENDING_STEP_LIFT "<<checks<<" sets "<<pd10_trials-views
                    <<" frames "<<pd10_rows-before<<" rows"<<endl;
            }
            auto middle=ry_keep;
            for(auto& e:actual){
                auto& q=e.q;Data fast;
                Index close{};close.fill(-1);
                for(auto& w:q.ext)AXIS(i)if((w.v[i]/q.length[i]).l>w.s.h)close[i]=w.id;
                q.rays_at(fast,close,xi,true);
                check(fast,"directions at the other vertices");
            }
            if(ry_keep==middle)throw domain_error("no moved rays");
            int before_scale=scale_rows;scale_rows=1;
            int measured=0,checked_old=0;
            for(int j=n;j<star.total;++j){
                if(!star.source[j]||!star.source[j]->p||star.z[j].l<=unit/512)continue;
                I h=star.s[j]-dotI(star.v[j],xi);
                if(h.h<0)throw domain_error("negative actual wall height");
                I z=star.z[j]*I::raw(7*unit/8,9*unit/8);
                for(int s:{-1,1}){
                    I a=priced_scale(s,z)*h;
                    I b=s*h/star.z[j];
                    if(a.l>b.h)throw domain_error("lost wall after scale");
                    ++measured;
                }
                AXIS(i){
                    I a=star.angles[j][i]/star.z[j];
                    I b=fixed_angle(star,i,j,I::raw(0,128*unit));
                    if(a.l>b.h||a.h<b.l)throw domain_error("lost fixed contact");
                    ++checked_old;
                }
            }
            if(!measured||!checked_old)throw domain_error("no scale measurements");
            cout<<"SCALE_LIFT "<<measured<<" signs "<<checked_old<<" old contacts"<<endl;
            scale_rows=before_scale;
            {
                int before_scale=scale_rows;scale_rows=1;
                auto was_ranged=star.ranged;
                auto original=star.band;
                auto start=me_normalized,end=me_tangent;
                for(int k=0;k<star.total;++k){
                    I f=(star.s[k]-dotI(star.v[k],xi))/star.z[k];
                    star.band[k]=both(f+I::raw(-unit/16,unit/16),I::raw(0,unit));
                }
                star.ranged=true;
                int calls=0;
                for(auto& item:actual){
                    auto& q=item.q;
                    if(!q.valid)continue;
                    Vec lower{};
                    for(auto& w:q.ext)AXIS(i){
                        I a=w.v[i]/q.length[i];
                        if(a.l<=0||w.s.l<=0)continue;
                        I b=I::exact(min((a.lo()/w.s.hi()).l,(w.s.lo()/a.hi()).l));
                        if(b.l>lower[i].l)lower[i]=b;
                    }
                    Data extra;
                    energy_at(q,extra,xi,lower,fracI(prior,10000),true);
                    if(extra.size())++calls;
                    check(extra,"norm at another vertex");
                }
                if(!calls||start==me_normalized||end==me_tangent)
                    throw domain_error("no moved energy rows");
                cout<<"ENERGY_LIFT "<<calls<<" vertices "<<me_normalized-start
                    <<" normalized "<<me_tangent-end<<" tangents"<<endl;
                star.band=original;star.ranged=was_ranged;
                scale_rows=before_scale;
            }
            {
                int old_steps=projected_steps,old_scale=scale_rows;
                projected_steps=2;scale_rows=1;
                int steps=0,opens=0,shadows=0,gains=0;
                for(auto& item:actual){
                    auto& q=item.q;if(!q.valid)continue;
                    Shift fresh(star,q.ids);
                    if(fresh.valid){
                        Index fixed{};Vec floor{};Data extra;
                        fresh.shadow(extra,fixed,floor);
                        check(extra,"projected squares at measured vertices");
                    }
                    Vec f{};
                    AXIS(i){
                        int j=q.ids[i];
                        f[i]=(q.r.s[j]-dotI(q.r.v[j],xi))/q.r.z[j];
                    }
                    I H=(1+dotI(q.mult,f))/q.time;
                    for(auto& w:q.ext){
                        External broad=w;
                        I scale=I::raw(7*unit/8,9*unit/8);
                        broad.s=w.s*scale;broad.v=scale*w.v;
                        auto& a=broad.projected;
                        a.enclose(q.CC,q.length,broad);
                        EACH(i,a.valid)if(w.z.l>=unit/512){
                            I y=w.v[i]/q.length[i],u=w.s;
                            if(y.l<=unit/4096||u.l<=unit/4096)continue;
                            I k=(square(y)-square(u))/square(w.z);
                            I t=y/u,g=u/y;
                            I real=I::raw(min(t.l,g.l),min(t.h,g.h));
                            I z=a.step[i];
                            if(k.l>a.pivot[i].h||k.h<a.pivot[i].l||
                               z.l>real.h||z.h<real.l)
                                throw domain_error("lost projected step");
                            if(z.l>0&&(H-z.lo()*dotI(q.UU[i],f)).l>
                               root(pos(1-square(z.lo()))).h)
                                throw domain_error("lost projected height");
                            I b=y*scale;
                            if(z.l>min((b/broad.s).l,(broad.s/b).l)+unit/64)++gains;
                            ++steps;opens+=a.pivot[i].l>0;shadows+=a.pivot[i].h<0;
                        }
                    }
                }
                projected_steps=old_steps;scale_rows=old_scale;
                if(!opens||!shadows||!gains)throw domain_error("missing step calibration");
                cout<<"PIVOT_LIFT "<<steps<<" steps "<<opens<<" openings "
                    <<shadows<<" shadows "<<gains<<" gains"<<endl;
            }
            auto joined0=sr_joined;
            int vertices=0,coefficients=0,enclosed=0;
            // Widen each positive time entry independently around
            // the true point. Keep a fixed incident Gram matrix.
            for(auto& item:actual){
                auto& q=item.q;
                if(!q.valid||q.time.h>=16*unit)continue;
                int active=0;Vec h{},f{};
                AXIS(i){
                    int j=q.ids[i];h[i]=q.heights[i];
                    if(h[i].h){
                        ++active;h[i]=h[i]*I::raw(unit*7/8,unit*9/8);
                    }
                    f[i]=(q.r.s[j]-dotI(q.r.v[j],xi))/q.r.z[j];
                }
                if(!active||active>3)continue;
                VertexRatios v;VertexRatios::Grid grid;
                Vec multi=matvec(q.CC,h);
                I time=root(1+pos(dotI(h,multi)));
                Vec wider{};
                AXIS(i)wider[i]=I::raw(max<i64>(0,f[i].l-unit/10),f[i].h+unit/10);
                v.init(grid,h,q.CC,multi,time,&wider,true);
                if(!v.ok)throw domain_error("lost ratio grid");
                I H=(1+dotI(q.mult,f))/q.time;
                I low=v.intercept;
                AXIS(i){
                    I t=q.mult[i]/q.time;
                    if(v.weights[i].l>t.h||v.weights[i].h<t.l)
                        throw domain_error("lost normalized vertex coefficient");
                    low+=v.weights[i].lo()*pos(f[i]);++coefficients;
                }
                if(low.l>H.h)throw domain_error("lost normalized height");
                if((v.offset+dotI(v.slopes,f)).l>H.h)
                    throw domain_error("lost joint height");
                for(auto& w:q.ext){
                    // The known plane can be stored with a new scale.
                    if(w.z.l<unit/4096||q.r.z[w.id].l<unit/4096)continue;
                    I s=q.r.s[w.id]*w.z/q.r.z[w.id];
                    I test=grid.range(s,w.b,I::raw(0,10000*unit));
                    if(test.l>w.s.h||test.h<w.s.l)
                        throw domain_error("lost normalized exterior time");
                    ++enclosed;
                }
                ++vertices;
            }
            if(!vertices||!enclosed)throw domain_error("no normalized measurements");
            if(sr_joined==joined0)throw domain_error("no joint height gains");
            cout<<"JOINT_HEIGHT "<<sr_joined-joined0<<" gains"<<endl;
            cout<<"RATIO_LIFT "<<vertices<<" vertices "<<coefficients<<" coefficients "
                <<enclosed<<" exterior walls"<<endl;
            ray_clip=old_clip;
            cout<<"RAY_CUTS 1 rectangle "<<ry_credits-initial_credits<<" directions "
                <<ry_lower-initial_lower<<" gains"<<endl;
            cout<<"RAY_LIFT "<<tested<<" splits "<<middle-initial
                <<" original "<<ry_keep-middle<<" shifted"<<endl;
        }
        {
            int saved=moving_faces;moving_faces=2;
            auto count=mf_rows,copies=mf_copied,universal=mf_extra;
            star.ranges(xi,matvec(U,xi),Plane{});
            int remaps=0,identities=0,partial=0;
            for(auto& a:actual){
                auto& q=a.q;
                MovingFace t(q,xi);
                I H=(1+dotI(q.mult,t.f))/q.time;
                I projected=square(H)-dotI(t.f,matvec(q.CC,t.f));
                if(projected.h<(1-norm).l||projected.l>(1-norm).h)
                    throw domain_error("timelike square changed");
                auto old_size=through.size();
                for(int S=1;S<all;++S)if(countbits(S)<=3){
                    I m=norm-dotI(xi,matvec(res[S].C,xi,S),S);
                    int floor=int(i128(m.l)*10000/unit);
                    if(floor<=0)continue;
                    int T=t.remap(S);
                    if(!T)continue;
                    if(countbits(T)<countbits(S))++partial;
                    if(T!=S&&countbits(T)==countbits(S))++remaps;
                    EACH(i,T)if(t.f[i].h<xi[q.ids[i]].l||t.f[i].l>xi[q.ids[i]].h)
                        throw domain_error("normal changed on common face");
                    through.emplace_back(S,floor);
                    ++identities;
                }
                Data fast=d;
                t.compare(fast,true);
                while(through.size()>old_size)through.pop_back();
                check(fast,"height after clearing common normals");
            }
            moving_faces=saved;
            if(!partial||!identities||mf_copied==copies||mf_extra==universal)
                throw domain_error("common faces untested");
            cout<<"MOVED_FACE_LIFT "<<actual.size()<<" vertices "<<mf_rows-count
                <<" chords "<<mf_copied-copies<<" inherited "<<mf_extra-universal
                <<" universal "<<partial<<" partial "<<remaps<<" permuted"<<endl;
        }
        {
            int before=moved_strips;
            auto initial=st_issued;
            moved_strips=2;
            for(auto& a:actual){
                auto& q=a.q;
                Data fast=d;
                Index close{};close.fill(-1);
                for(auto& w:q.ext)AXIS(i)if((w.v[i]/q.length[i]).l>w.s.h)close[i]=w.id;
                q.strips_at(fast,close,xi,true);
                check(fast,"strips at moved vertices");
            }
            int tested=0;
            for(I c:{I(0),fracI(1,2),fracI(4,5)})
            for(I t:{fracI(1,3),fracI(3,4),fracI(19,20)}){
                if(c.h>=t.l)continue;
                I lo=(t*fracI(9,10)).lo(),hi=t.hi();
                for(int pass=0;pass<2;++pass){
                    BasePlane p(c,lo,hi,pass);
                    if(!p.valid)throw domain_error("moved strip plane");
                    auto weigh=[&](I H,I x){
                        I h=(H-c*x)/root(1-square(c));
                        if(x.h>=(c*H).l)h=root(pos(square(H)-square(x)));
                        if((p.a*H-p.b*x-p.d).l>h.h)
                            throw domain_error("perspective chord");
                        ++tested;
                    };
                    weigh(0,0);weigh(root(pos(1-square(lo))),0);
                    weigh(1,j_lower(lo));weigh(1,hi);
                }
            }
            cout<<"MOVED_STRIP_CONTROL "<<actual.size()<<" vertices "<<st_issued-initial
                <<" supports "<<tested<<" corners"<<endl;
            moved_strips=before;
        }
        {
            int before=moved_parts;moved_parts=1;
            for(auto& a:actual){
                Data fast=d;
                a.q.rows(fast,nullptr,&xi);
                check(fast,"shifted component pressure");
            }
            moved_parts=before;
            cout<<"LIGHT_LIFT "<<actual.size()<<" transverse "<<known_groups<<"/"<<cap_groups
                <<" short "<<early_groups<<"/"<<pivots_seen<<endl;
            sparse_shift=2;
        }
        {
            Data demo;
            Vec a{};a[0]=1;
            for(int k=0;k<50;++k)demo.add(a,fracI(1,10));
            if(demo.exclude()||demo.exclude()||!bypassed)throw domain_error("proposal order");
            demo.add(a,2);
            if(!demo.exclude())throw domain_error("simple price lost after skip");
            cout<<"QUIET_LIFT "<<bypassed<<" checked "<<compared<<endl;
        }
        Data duplicate=test;
        duplicate.append(test);
        duplicate.append(test);
        vector<i64> weight(duplicate.size());
        if(!duplicate.packed_proposal(weight)||duplicate.verify(weight))
            throw domain_error("incorrect repeated-row test");
        Data copy=duplicate;
        copy.add(U[0],0);
        vector<i64> tmp(copy.size());
        if(copy.try_active(duplicate.rows,weight,tmp)&&copy.verify(tmp))
            throw domain_error("bad proposal with appended rows");
        cout<<"PACK_LIFT "<<compressed_calls<<" removed "<<compressed_rows<<" reused "<<matched_support<<endl;
        vector<Wall> assigned{ws[0]},alternatives{ws[1],ws[2]};
        Data result;
        if(!condition(assigned,alternatives,all^ws[0].mask,result))throw domain_error("lost example after secants");
        check(result,"energy after propagation");
        cout<<"SECANT_LIFT "<<prior<<"/10000 "<<secant_original<<"/"<<secant_mixed<<"/"<<secant_other<<endl;
        for(int i=0;i<3;++i){
            List first{broad[i]},rest;
            for(int j=0;j<3;++j)if(i!=j)rest.push_back(broad[j]);
            Data reduced;
            if(first[0].p->dotted){
                vector<Plane> trial(rest.size());
                vector<Vec> cells(rest.size(),matvec(U,xi));
                auto u=first.front().y;
                vector<Range> ranges{{u.l,u.h}};
                bool changed=false;
                CommonSupport m(rest,first,trial,all^first[0].mask,&cells);
                if(!m.reduce(reduced,xi,changed,&ranges)||ranges[0].hi<ws[i].y.l||ranges[0].lo>ws[i].y.h)
                    throw domain_error("known geometric wall outside reverse band");
            }
            if(!condition(first,rest,all^first[0].mask,reduced))throw domain_error("joint band lost");
            check(reduced,"reverse conditional geometry");
            for(auto& w:first)if(w.y.h<ws[i].y.l||w.y.l>ws[i].y.h)
                throw domain_error("lost first interval");
            for(auto& z:ws)if(z.mask!=first[0].mask){
                bool have=false;
                for(auto& w:rest)if(z.mask==w.mask&&w.y.h>=z.y.l&&w.y.l<=z.y.h)have=true;
                if(!have)throw domain_error("lost remaining interval");
            }
        }
        if(!shared_seen)throw domain_error("untried reverse geometry");
        cout<<"SHARED_LIFT "<<shared_seen<<" own "<<shared_own<<" reverse "<<shared_reverse<<endl;
        if(!tilt_tries||!tilt_totals)throw domain_error("no new tilted caps");
        cout<<"TILTED_LIFT "<<tilt_direct<<"/"<<tilt_cross<<"/"<<tilt_totals<<"/"<<tilt_tries<<endl;
        tilts=0;secants=0;prior=0;fast=oldFast;spend=oldSpend;all_depth=old;share=mutual=vector_steps=0;
    }
    {
        vector_steps=8;
        int known=0,left=0,right=0;
        AXIS(i)AXIS(j)if(j!=i&&res[all^bit(i)].C[j][j].h<3*unit){
            Profile p{};p.mask=bit(i);p.contact=bit(i)|bit(j);p.anchor=i;p.dotted=true;
            p.b[j]=fracI(1,2);
            p.residual=matvec(res[all^bit(i)].C,p.b,all^bit(i));
            p.rho=dotI(C[i],p.b)/C[i][i];p.q=dotI(p.residual,p.b);
            p.zmax=I(1)/(1+p.rho);
            I k=pos(1-p.q),h=fracI(999,1000);
            for(int m=1;m<=12;++m){
                Vec v=U[i]+fracI(m,5)*U[j];
                v=(I(1)/root(dotI(v,matvec(G,v))))*v;
                Plane plane{v,matvec(G,v),h.lo(),root(pos(1-square(h.lo()))).hi()};
                for(int r=1;r<=15;++r){
                    I y=p.zmax*fracI(r,16);
                    I s=root(pos(C[i][i]-k*square(y)));
                    I f=(s-h*dotI(plane.image,C[i]+y*p.residual))/y;
                    if(f.l<0||f.h>root(k).l)continue;
                    Wall w(p,I::raw(0,p.zmax.h));
                    if(!w.possible)continue;
                    if(!spatial_bound(w,plane)||w.y.l>y.h||w.y.h<y.l)
                        throw domain_error("lost geometric opening");
                    ++known;
                    left+=w.y.l>0;right+=w.y.h<p.zmax.h;
                }
            }
        }
        if(!known||!left||!right)throw domain_error("spatial contraction untested");
        cout<<"SPATIAL_LIFT "<<known<<" left "<<left<<" right "<<right<<endl;
        vector_steps=0;
    }
    if(trees>=3)assert(tree_rows>0);
    {
        // Synthetic product of two rigid dihedrals. Its centre is
        // checked against these rows alone, using its own Gram.
        int mode=tubes;
        tubes=3;
        Star s(List{});
        s.angles={};
        s.angles[0][1]=s.angles[1][0]=s.angles[2][3]=s.angles[3][2]=cos_label(8);
        Index ids{};
        AXIS(i)ids[i]=i;
        Shift corner(s,ids);
        if(!corner.valid)throw domain_error("missing two-pair corner");
        Vec f{},steps{};f.fill(fracI(1,10));steps.fill(fracI(1,5));
        if(dotI(f,matvec(corner.CC,f)).h>=unit)throw domain_error("product centre");
        Data rows;
        tube_rows(corner,rows,steps,&f);
        FixedFaces fixed(s);
        auto old=double_price;
        joint_faces(fixed,rows);
        if(!tube_two||!tube_steps||double_price==old)throw domain_error("absent two-pair tests");
        TurnAside step(cos_label(8),cos_label(8));
        I cap=combined_cap(step,fracI(715,1000));
        if(cap.l<fracI(45,100).l||cap.h>fracI(46,100).h)
            throw domain_error("projection over two dihedrals");
        cout<<"PAIR_LIFT arithmetic check at 715/1000 "<<cap<<endl;
        if(!turned_one||!turned_two||!turned_pairs||step.a.l<fracI(63,100).h||
           step.h.h>fracI(45,100).l)throw domain_error("no extended step");
        cout<<"ASIDE_LIFT "<<turned_one<<"/"<<turned_two<<"/"<<turned_pairs
            <<" lengths "<<step.a<<" "<<step.b<<" slack "<<step.h<<endl;
        for(int i=0;i<rows.size();++i){
            auto r=rows.rows.data()+i*(n+1);
            I h=0;
            AXIS(j)h+=f[j]*I::exact(r[j]);
            if(rows.impossible||h.l<r[n])throw domain_error("two-pair row");
        }
        cout<<"TUBE_LIFT "<<tube_one<<"/"<<tube_two<<" displacements "<<tube_steps
            <<" pairs "<<double_price<<" checked "<<rows.size()<<endl;
        Star test(List{});
        test.angles={};
        for(int i=1;i<4;++i)test.angles[i-1][i]=test.angles[i][i-1]=cos_label(i==1?5:3);
        Shift rigidCorner(test,ids);
        Vec check{},floor{};check.fill(fracI(3,100));floor.fill(fracI(1,8));
        Data imposed;
        auto prior=turned_group;
        tube_rows(rigidCorner,imposed,floor,&check);
        if(!rigidCorner.valid||turned_group==prior||!imposed.size()||imposed.impossible||
           dotI(check,matvec(rigidCorner.CC,check)).h>=unit)
            throw domain_error("missing H4 exit");
        for(int i=0;i<imposed.size();++i){
            I h=0;
            auto r=imposed.rows.data()+i*(n+1);
            AXIS(j)h+=check[j]*I::exact(r[j]);
            if(h.l<r[n])throw domain_error("H4 exit");
        }
        cout<<"H4_LIFT "<<turned_group-prior<<" longer steps "<<imposed.size()<<" rows"<<endl;
        tubes=mode;
    }
    {
        Mat c{};
        AXIS(i)c[i][i]=1;
        Vec v{};
        v[1]=1;
        I t=length_jump(0,0,c,1,v,1,1);
        if(t.l<unit/3||t.l>=unit/2)throw domain_error("no contact jump");
        cout<<"BAND_LIFT "<<discrete_close<<" links "<<discrete_link
            <<" tests "<<discrete_tests<<" forced "<<discrete_force<<endl;
        cout<<"JUMP_LIFT "<<jump_cuts<<" tests "<<jump_windows<<" right "<<t<<endl;
    }
    {
        Data trial=d;
        cross_depth=6;cross_limit=200;
        Star r(ws);ConePoints c(r,xi);
        CrossSector(c,trial,xi).impose();
        if(!cross_full||!cross_dirs||!cross_cones)throw domain_error("no transverse checks");
        check(trial,"cone displacement");
        cout<<"CROSS_LIFT "<<cross_full<<" directions "<<cross_dirs<<" narrow "
            <<cross_narrow<<" gaps "<<cross_gaps<<" caps "<<cross_cones<<endl;
        cross_depth=0;
    }
    rescue=1;recap=2;polish=1;
    List verify_ws=ws;
    if(active_contract(verify_ws,d)<0||final_test(d,ws))
        throw domain_error("real refinement lost");
    check(d,"refinement");
    Data staged=d;
    I total=dotI(xi,matvec(C,xi));
    for(int k=1;k<n;++k){
        int S=all^(bit(k)-1);
        I outside=dotI(xi,matvec(res[S].C,xi,S),S);
        I inside=pos(total-outside);
        auto ceil_energy=[](I v){return int(cdiv(i128(v.h)*10000,unit))+1;};
        split_budget(staged,k,ceil_energy(inside),true);
        split_budget(staged,k,10000-ceil_energy(outside),false);
    }
    for(auto& b:regions){
        b.price(staged,matvec(C,xi));
        AXIS(i)b.price(staged,U[i]);
    }
    assert(ellipsoid_rows>0);
    if(!separate_budgets(staged))throw domain_error("projected costs reject a real chamber");
    check(staged,"energy subspaces");
    cout<<"SUBSPACE_LIFT budgets "<<regions.size()<<" rows "<<ellipsoid_rows<<endl;
    facet_control(ws,xi);
    cout<<"POSITIVE_LIFT rows "<<d.size()<<" displaced "<<boosted<<" bound updates "<<propagated<<" continuations "<<looking<<"/"<<look_attempts<<" opposites "<<amount
        <<" moves "<<shifted_vertices<<" tree rows "<<tree_rows<<" polygon "<<polygons<<" tested "<<middle_tested
        <<" possible "<<middle_live<<" feet "<<feet_tested<<endl;
}
