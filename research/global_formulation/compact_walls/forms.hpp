#pragma once
// Affine expressions h-v.xi in the original wall heights.
struct Form{
    I h;Vec v;
    friend Form operator*(I a,const Form& b){return {a*b.h,a*b.v};}
    friend Form operator+(Form a,const Form& b){return {a.h+b.h,a.v+b.v};}
    friend Form operator-(Form a,const Form& b){return {a.h-b.h,a.v-b.v};}
    I eval(const Vec& xi)const{return h-dotI(v,xi);}
    void at_most(Data& d,I rhs)const{d.add(v,h-rhs);}
    void at_least(Data& d,I rhs)const{d.add(-v,rhs-h);}
};
