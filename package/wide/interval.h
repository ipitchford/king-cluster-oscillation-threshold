// Interval arithmetic in binary64, King's density and one enclosed step of the profile equation.
// Assumes IEEE arithmetic, rounding to nearest, no reordering of operations.
#pragma once
#include "range.h"
#include <algorithm>
#include <cmath>
#include <cfenv>
#include <cstring>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
using std::min;using std::max;
void check(bool b,int line=__builtin_LINE()){if(!b){std::fprintf(stderr,"invalid arithmetic or precondition line %d\n",line);std::exit(2);}}
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
inline double bump(double x,bool pos){
    if(x==0) return pos?std::numeric_limits<double>::denorm_min():-std::numeric_limits<double>::denorm_min();
    uint64_t b;std::memcpy(&b,&x,8); b+=((x>0)==pos)?1:-1;std::memcpy(&x,&b,8);return x;
}
double lo(double x){return bump(x,false);} double hi(double x){return bump(x,true);}
struct I {
 double a,b;
 I(double x=0):a(x),b(x){}
 I(double a,double b):a(a),b(b){check(a<=b&&std::isfinite(a)&&std::isfinite(b));}
};
I operator+(I x,I y){return {lo(x.a+y.a),hi(x.b+y.b)};}
I operator-(I x,I y){return {lo(x.a-y.b),hi(x.b-y.a)};}
I operator-(I x){return {-x.b,-x.a};}
I operator*(I x,I y){
 if(x.a>=0 && y.a>=0)return {lo(x.a*y.a),hi(x.b*y.b)};
 double a=x.a*y.a,b=x.a*y.b,c=x.b*y.a,d=x.b*y.b;
 return {lo(min(min(a,b),min(c,d))),hi(max(max(a,b),max(c,d)))};
}
I operator/(I x,I y){check(y.a>0);return x*I(lo(1/y.b),hi(1/y.a));}
I sq(I x){if(x.a>=0||x.b<=0)return x*x;return {0,hi(max(x.a*x.a,x.b*x.b))};}
I intersect(I x,I y){return {max(x.a,y.a),min(x.b,y.b)};}
I hull(I x,I y){return {min(x.a,y.a),max(x.b,y.b)};}
I pm(I x){double r=max(std::abs(x.a),std::abs(x.b));return {-r,r};}
I positive(I x){return {max(0.,x.a),max(0.,x.b)};}
I root(I x){check(x.a>=0);return {max(0.,lo(std::sqrt(x.a))),hi(std::sqrt(x.b))};}
I coeff[DEGREE+1];
I series(I x){
 // Positive part of x. Bound the terms after the last one.
 x=positive(x);check(x.b<=SERIES);
 I v=coeff[DEGREE]*I(1,SERIES_TAIL);
 for(int i=DEGREE-1;i>=0;--i)v=coeff[i]+v*x;
 return v;
}
struct Density{
 I k,m;
 Density(I k):k(k),m(I(1)/series(k)){}
 void eval(I Y,I &F,I &G,I &J)const{
    Y=positive(Y);I r=root(Y);
    I s=2.5*m*Y*r;
    F=m*sq(Y)*r*series(k*Y);
    G=k*F+s;
    J=k*G+3.75*m*r;
 }
};
struct W{I w,v;};

// W=xY, W''= -x F. Centre step and Taylor inclusion via fourth derivative.
void step(double x,double h,W &w,const Density& dot){
 I y=x==0?I(1):w.w/I(x);
 I F,G,J;dot.eval(y,F,G,J);
 I yx=x==0?I(0):(w.v-y)/x;
 I T=I(x,x+h),Y=intersect(y+I(-h,0)*T/3,I(-32,1));
 I f,g,j;dot.eval(Y,f,g,j);
 I A0=x==0?I(1)/3:-yx/x;
 I U=-T*intersect(I(0,(I(1)/3).b),A0-I(0,h)*(2*I(x)+h)*(dot.k+2.5*dot.m)/30);
 // W''''=x(GF-J Yx^2), also at Y=0 by continuity
 I v4=T*(g*f-j*sq(U));
 I v2=-I(x)*F,v3=-F-x*G*yx;
 w={w.w+h*(w.v+h*(v2/2+h*(v3/6+h*v4/24))), w.v+h*(v2+h*(v3/2+h*v4/6))};
}
