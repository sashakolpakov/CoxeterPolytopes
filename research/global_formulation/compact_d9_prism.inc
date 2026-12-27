// Inserted in initial(), after the unmodified old-wall and lift rows.
// Input is supplied only by check_compact_d9_prism.py for the fixed region.
{
    assert((n==9&&family=='D'&&rank_main==9&&!fold) ||
           (n==5&&family=='B'&&rank_main==5&&fold==1));
    assert(side==0&&near_diameter&&selection.find("2L41")!=string::npos);
    using H=Form; // Evaluates h-v.xi.
    int prior5=0; cin>>prior5;
    assert(cin&&prior5>=8900&&prior5<=10000);
    const int before_prism=base.size();
    const I r2=root(2),q=1+r2,h=root(square(q)-fracI(1,2));
    const I t=q/(r2*h),s=root(1-square(t)),c=root(3+r2)/2,sh=1/(2*root(q));
    const I a=2+r2,b=root(square(a)-1);
    Vec e{};e[0]=-1;
    const H X1{0,-U[0]},X2{0,-U[1]},X3{0,-U[2]},f1{0,e};
    const H z0=H{a,{}}-b*X2, z1=c*z0-sh*f1;
    const H Z=H{(2*r2+3)/r2,{}}-(h*root(3))*X3;
    const H W1=(I(1)/s)*(H{t,{}}-X1),Y=s*Z+t*W1;
    const H H8=fracI(1,2)*(z0+z1),H6=fracI(1,2)*(Z+Y);
    X2.at_most(base,fracI(917,1000));
    W1.at_least(base,0);
    W1.at_most(base,fracI(420,1000));
    for(const H& z:{z0,z1,Z,Y})z.at_most(base,1);
    I R=fracI(27,20),l=root(1+square(R));
    // i is the original one-based D9 axis. At a spin node both
    // adjusted prefixes use the signed ninth coordinate in H9.
    for(int i=4;i<=9;++i){
        int lo0=0,lo1=0,prod=0,loss=0;
        cin>>lo0>>lo1>>prod>>loss;
        assert(cin&&lo0>700000&&lo0<1000000&&lo1>700000&&lo1<1000000);
        assert(prod>708000&&prod<1000000&&loss>=161000&&loss<1000000);
        const int length=i<=7?i:9;
        H prefix{};
        if(n==9||i<=5)prefix=H{0,-root(length)*U[i-1]};
        else {
            // For the two spin directions the input bounds must agree
            // before averaging. Dropping their opposite e9 components
            // leaves the same upper bound for the mean on either side.
            int hidden=min(i,8)-5;
            prefix=H{root(I(hidden)*fracI(10000-prior5,10000)),-root(5)*U[4]};
        }
        const H D8=(I(1)/root(length-1))*(H{b,{}}+prefix-(a+r2)*X2);
        const H D6=(I(1)/root(length-3))*(prefix-root(3)*X3);
        auto directed=[&](const H& z,int lo){
            I v=fracI(lo,1000000);
            (z-root(v)*D8).at_most(base,root(1-v));
        };
        directed(z0,lo0);directed(z1,lo1);
        I p=fracI(prod,1000000);
        (H8-root(p)*D8).at_most(base,root(1-p));
        (H8-D8).at_most(base,fracI(loss,1000000));
        (H6-D6).at_most(base,fracI(507,1000));
        (l*Y-R*D6).at_most(base,1);
        if(i==6||i==7)(l*Z-R*D6).at_most(base,1);
    }
    cout<<"D9 prism floor "<<prior5<<" rows "<<base.size()-before_prism<<endl;
}
