// Inserted inside the order-four block, after all simultaneous comparisons.
{
    assert(n==9);
    int start_rows=base.size();
    const H w1=X1,w2=r2*X2-X1,w3=root(3)*X3-r2*X2;
    const I mu=h*r2/(2*r2+3);
    auto support=[&](int i,int j,int k){
        I M=mu*(i+j+k);
        I cost=M+root(fracI(285,1000)*(I(i*i+j*j+k*k)-square(M)));
        (I(i)*w1+I(j)*w2+I(k)*w3).at_most(base,cost);
    };
    support(-1,-1,-1);
    for(int l:{2,4,8,16}){
        support(2-l,-1-l,-1-l);
        support(1-l,1-l,-2-l);
        support(1-l,-l,-1-l);
    }
    Vec f2row{};f2row[1]=-1;
    const H f{0,f2row}, g=r2*fracI(1,2)*(H{b,{}}-a*X2-w3);
    g.at_least(base,0);
    for(int i=0;i<=4;++i)
        (I(i)*f+I(4)*(r2*g+f)).at_most(base,root(fracI(16+i*i,5)));
    cout<<"D9 radius rows "<<base.size()-start_rows<<endl;
}
