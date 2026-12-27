// Outward bounds on a dyadic grid. No floating point acceptance tests.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using i64 = int64_t;
using i128 = __int128_t;
constexpr int shift_bits = 36;
constexpr i64 unit = i64(1) << shift_bits;
inline i64 small(i128 x) {
    if (x < -i128(1LL<<62) || x > i128(1LL<<62))
        throw overflow_error("interval range");
    return i64(x);
}
inline i128 fdiv(i128 a,i128 b) {
    assert(b>0);
    return a>=0 ? a/b : -((-a+b-1)/b);
}
inline i128 cdiv(i128 a,i128 b) {return -fdiv(-a,b);}
struct I {
    i64 l,h;
    constexpr I(int a=0):l(i64(a)*unit),h(l){}
    static I raw(i64 a,i64 b,const char* file=__builtin_FILE(),int line=__builtin_LINE()) {
        if(a>b)throw domain_error(string("empty interval ")+file+":"+to_string(line)+
                                 " "+to_string(a)+">"+to_string(b));
        I r;r.l=a; r.h=b; return r;
    }
    static I exact(i64 a){return raw(a,a);}
    I lo()const{return exact(l);}
    I hi()const{return exact(h);}
    double mid()const{return (double(l)+double(h))/(2*unit);}
    bool zero()const{return l==0&&h==0;}
    friend ostream& operator<<(ostream& o,I a){
        o<<double(a.l)/unit;
        if(a.h-a.l>unit/100000000)o<<":"<<double(a.h)/unit;
        return o;
    }
};
inline I operator-(I a){return I::raw(-a.h,-a.l);}
inline I operator+(I a,I b){
    return I::raw(small(i128(a.l)+b.l),small(i128(a.h)+b.h));
}
inline I operator-(I a,I b){return a+(-b);}
inline I& operator+=(I& a,I b){return a=a+b;}
inline I& operator-=(I& a,I b){return a=a-b;}
inline I operator*(I a,I b) {
    if(a.zero()||b.zero())return 0;
    i128 l,h;
    if(a.l>=0&&b.l>=0){l=i128(a.l)*b.l; h=i128(a.h)*b.h;}
    else{
        i128 x=i128(a.l)*b.l, y=i128(a.l)*b.h;
        i128 z=i128(a.h)*b.l, w=i128(a.h)*b.h;
        l=min(min(x,y),min(z,w)); h=max(max(x,y),max(z,w));
    }
    return I::raw(small(l>>shift_bits),small(-((-h)>>shift_bits)));
}
// A quotient estimate is used only if the exact signed remainder
// puts the floor at that integer or its immediate predecessor.
inline i64 grid_floor(i64 a,i64 b){
    if(!a)return 0;
    if(b==unit)return a;
    i128 z=i128(a)*unit;
    double t=(double(a)*unit)/double(b);
    if(t>=-0x1p60&&t<=0x1p60){
        i64 k=i64(t);
        i128 r=z-i128(k)*b;
        if(r>=0&&r<b)return k;
        if(r<0&&r>=-b)return k-1;
    }
    return small(fdiv(z,b));
}
inline I operator/(I a,I b){
    if(b.l<=0)throw domain_error("nonpositive divisor");
    i64 u=a.l<0?b.l:b.h,v=a.h<0?b.h:b.l;
    return I::raw(grid_floor(a.l,u),-grid_floor(-a.h,v));
}
inline I pos(I a){return I::raw(max<i64>(0,a.l),max<i64>(0,a.h));}
inline I square(I a){return a.l>=0||a.h<=0 ? a*a : pos(a*a);}
inline i64 root_floor(i64 a) {
    if(a<0)throw domain_error("negative root");
    i128 z=i128(a)*unit;
    i64 y=i64(sqrt(double(a)*unit));
    while(i128(y)*y>z)--y;
    while(i128(y+1)*(y+1)<=z)++y;
    return y;
}
inline I root(I a){
    i64 h=root_floor(a.h);
    return I::raw(root_floor(a.l),h+(i128(h)*h!=i128(a.h)*unit));
}
inline I absI(I a){return I::raw(max<i64>({0,a.l,-a.h}),max(-a.l,a.h));}
inline I either(I a,I b){return I::raw(min(a.l,b.l),max(a.h,b.h));}
inline I both(I a,I b,const char* file=__builtin_FILE(),int line=__builtin_LINE()){
    return I::raw(max(a.l,b.l),min(a.h,b.h),file,line);
}
inline I fracI(int a,int b){return I(a)/I(b);}
inline I j_lower(I t){
    I v=I::exact(min(unit,max<i64>(t.l,0)));
    return (v/(1+root(pos(1-square(v))))).lo();
}
inline I atan_inverse(int a) {
    I x=fracI(1,a), h=square(x), t=x, sum=0;
    for(int k=0;k<22;++k){sum+=t/(2*k+1);t=-t*h;}
    return either(sum,sum+t/45);
}
// The two endpoints bracket the sum of each alternating series.
inline I compute_cos_label(int m) {
    if(m<=2)return 0;
    if(m==3)return fracI(1,2);
    if(m==4)return root(2)/2;
    if(m==5)return (1+root(5))/4;
    if(m==6)return root(3)/2;
    static const I pi=16*atan_inverse(5)-4*atan_inverse(239);
    I h=square(pi/m), t=1, sum=1;
    for(int k=1;k<=12;++k){t=-t*h/(2*k*(2*k-1));sum+=t;}
    return either(sum,sum-t*h/650);
}
inline I cos_label(int m){
    if(m<=2)return 0;
    if(m==3)return I::exact(unit/2);
    struct Entry{int key=0;I value;};
    static array<Entry,512> memo;
    auto& slot=memo[m%512];
    if(slot.key!=m)slot={m,compute_cos_label(m)};
    return slot.value;
}
constexpr int N=12;
using Vec=array<I,N>;
using Mat=array<Vec,N>;
using Marks=array<int,N>;
inline int n=0, rank_main=0, all=0, native=0;
#define AXIS(i) for(int i=0;i<n;++i)
#define EACH(j,m) for(int m_##j=(m),j; m_##j&&((j=countr_zero(unsigned(m_##j))),1);m_##j&=m_##j-1)
inline int bit(int i){return 1<<i;}
inline int first(int s){assert(s>0);return countr_zero(unsigned(s));}
inline int countbits(int s){return popcount(unsigned(s));}
inline Vec operator*(I a,Vec b){AXIS(i)b[i]=a*b[i];return b;}
inline Vec operator+(Vec a,const Vec& b){AXIS(i)a[i]+=b[i];return a;}
inline Vec operator-(Vec a,const Vec& b){AXIS(i)a[i]-=b[i];return a;}
inline Vec operator-(Vec a){AXIS(i)a[i]=-a[i];return a;}
inline I dotI(const Vec& a,const Vec& b,int mask=-1){
    I z=0;EACH(i,mask&all)z+=a[i]*b[i];return z;
}
inline Vec matvec(const Mat& a,const Vec& b,int mask=-1){
    Vec r{}; AXIS(i)r[i]=dotI(a[i],b,mask);return r;
}
inline ostream& operator<<(ostream& o,const Vec& v){
    AXIS(i)o<<(i?",":"")<<v[i];return o;
}
