// Phases, radial blocks and the three nonnegative matrices of the block test.
#pragma once
#include "geometry.h"
struct Angles{
 static constexpr int N=32;
 Tables tab{128};
 I v[N];
 Angles(){for(int i=0;i<N;i++)v[i]=sq(tab.S[(2*i+1)*(tab.res/(2*N))]);}
 I sn(I a)const{
    // sin(pi*a), 0<=a<=100
    if(a.b-a.a>=1||a.a<0||a.b>100)return I(-1,1);
    int i=int(a.a),j=int(a.b);
    if(j==i){I u=tab.sinfast(a-i);return i%2?-u:u;}
    if(j>i+1)return I(-1,1);
    I u=tab.sinfast(limit01(a-i)),v=tab.sinfast(limit01(a-j));
    return i%2?hull(-u,v):hull(u,-v);
 }
};
struct Phase{
 static constexpr int N=Angles::N;
 const Angles &tab;
 const Orbit&o;
 I pl[N+1],pr[N+1],z[N];
 double d;
 Phase(const Angles &tab,const Orbit&o):tab(tab),o(o){
   auto &p=o.g.p;I g0=p.g0.b,g1=p.g1.b,g2=pm(p.g2).b,g3=pm(p.g3).b;
   I l=o.f*g2/6,m=o.f*g3/12;
   I k1=g1+.5*g0*l,k2=g2+g1*l+g0*(.5*m+.75*sq(l));
   I e=sq(pi)*(.5*o.h*k1+.25*sq(o.h)*k2)/(24*N*N);
   d=(o.h*k1*pi/(4*N)).b;
   I E0=pm(o.g.e1+.25*g0*o.f*o.g.e2);

   for(int i=0;i<N;i++){
      I t=o.pt(tab.v[i]);
      I v=o.g.y(t);
      I G=hull(o.g.inv.poly(v.a,0),o.g.inv.poly(v.b,0));
      z[i]=G/root(1+o.f*o.eval(t))+pm(e)+E0;
      pl[i+1]=pl[i]+z[i];
   }
   for(int i=N-1;i>=0;i--)pr[i]=pr[i+1]+z[i];
 }
 I point(double x)const{
   if(x<=0)return 0;
   if(x>=1)return 1;
   int i=int(x*N);I f=limit01(I(x*N)-i);
   I delta=pm(d*f*(1-f)); // 2d >= derivative in one bin
   I left=pos(pl[i]+f*z[i]+delta);
   I right=pos(pr[i+1]+(1-f)*z[i]+delta);
   return limit01(I((left.a/(I(left.a)+right.b)).a,(left.b/(I(left.b)+right.a)).b));
 }
 I phase(double t)const{
    if(t<=o.a.a)return 0;
    if(t>=o.b.b)return 1;
    if(o.h.a<=0)return I(0,1);
    I v=limit01((t-o.a)/o.h);
    v=intersect(v,limit01(1-(o.b-t)/o.h));
    I w=tab.tab.angle(v);
    return I(point(w.a).a,point(w.b).b);
 }
};
struct Radial{
 int B,D,m;vector<double> t,w2;const Geometry &g;
 Radial(int B,int D,const Geometry&g):B(B),D(D),m(B*D),t(m+1),w2(m),g(g){
    check(B>=4&&B<=128&&D>=1&&D<=64);
    // t[0]=0. t[1] used as inner cut
    for(int i=0;i<=m;i++)t[i]=sq(I(double(i)/m)).a;
    t[0]=0;t[m]=1;
    for(int i=1;i<m;i++){
       I a=t[i],b=t[i+1],R=root(g.P(a)),T=root(g.P(b));
       I v=(b-a)*g.slope(a,b)/(R*T*(R+T));
       // Use reference measure with this mass. Actual to reference ratio <=1.
       w2[i]=v.b;
    }
 }
};
struct Span{
 int i,j;
 vector<I> edges;
 double s;
 Span(const Radial&r,const Phase &p,double s):s(s){
    i=max(1,int(std::upper_bound(r.t.begin(),r.t.end(),p.o.a.a)-r.t.begin())-1);
    j=min(r.m,int(std::lower_bound(r.t.begin(),r.t.end(),p.o.b.b)-r.t.begin()));
    if(j<=i){i=j=0;return;}
    edges.reserve(j-i+1);
    for(int k=i;k<=j;k++)edges.push_back(p.phase(r.t[k]));
 }
};
struct Array{
 static constexpr int K=128;
 double v[K]={},e[K]={},r[K]={};
 double loss=0;
 int lo=K,hi=0;
 double proj(const Array &o)const{
    double xy=0,yy=0;
    for(int i=o.lo;i<o.hi;i++){
       if(i>=lo&&i<hi)xy+=v[i]*o.v[i];
       yy+=o.v[i]*o.v[i]+o.r[i]*o.r[i]+o.e[i]*o.e[i];
    }
    return yy>1e-40?xy/yy:0.;
 }
 void combine(const Array&o,double p){
    if(p==0)return;
    for(int i=min(lo,o.lo);i<max(hi,o.hi);i++){
       if(i<lo||i>=hi)v[i]=e[i]=r[i]=0;
       if(i>=o.lo&&i<o.hi){
          double z=v[i]-p*o.v[i];
          e[i]+=std::abs(p)*o.e[i]+1e-13*(1+std::abs(v[i])+std::abs(p*o.v[i]));
          v[i]=z;r[i]+=std::abs(p)*o.r[i];
       }
    }
    lo=min(lo,o.lo);hi=max(hi,o.hi);
    double u=std::sqrt(loss)+std::abs(p)*std::sqrt(o.loss);loss=u*u;
 }
 double cost()const{
    double c=loss;
    for(int k=lo;k<hi;k++)c+=std::pow(std::abs(v[k])+e[k],2)+r[k]*r[k];
    return c;
 }
};
struct Sines{
 const Radial &r;const Angles &ang;vector<I> val;
 double inner=0;
 int i,j;
 Sines(const Radial&r,const Angles &ang):r(r),ang(ang),val(r.m),i(0),j(0){}
 void fill(const Span &p,int mode,double s){
    i=p.i;j=p.j;
    // s is upper bound of common measure multiplier, stored separately
    for(int k=i;k<j;k++){
       I a=I(p.edges[k-i].a,p.edges[k-i+1].b);
       val[k]=ang.sn(pos(limit01(a)*mode));
    }
    inner=(s>0&&.5*sq(I(s)).a>=r.t[1])?0:1;
 }
 I value(int k)const{return k<i||k>=j?I(0):val[k];}
 Array vec(double s)const{
    // Inner cell is kept separate.
    Array A;
    int start=i,end=j;

    A.lo=start/r.D;A.hi=(end+r.D-1)/r.D;
    for(int h=A.lo;h<A.hi;h++){
       I a=0,w=0,e=0;
       double vec[64],err[64];
       int k0=max(1,h*r.D),k1=(h+1)*r.D;
       for(int k=k0;k<k1;k++){
          I x=value(k);

          double z=.5*(x.a+x.b),b=pm(x-z).b;
          vec[k-k0]=z;err[k-k0]=b;
          w=w+I(r.w2[k]);a=a+z*I(r.w2[k]);e=e+b*I(r.w2[k]);
       }
       if(w.a<=0){A.v[h]=A.e[h]=A.r[h]=0;continue;}
       I mean=a/w,f=root(w*s);
       I centre=f*mean;
       double z=.5*(centre.a+centre.b);
       A.v[h]=z;A.e[h]=(pm(centre-z)+e/w*f).b;
       I ss=0;
       for(int k=k0;k<k1;k++){
          ss=ss+r.w2[k]*sq(I(vec[k-k0])-mean+pm(err[k-k0]));
       }
       A.r[h]=root(pos(ss*s)).b;
    }
    return A;
 }
};
struct Mat {
 int b; vector<double>C,E,R;
 double loss=0,diag=0;
 Mat(int b):b(b),C(b*b),E(b*b),R(b*b){}
 void add(const Array &a,double w){
    check(w>=0&&w<1e12&&a.loss>=0&&a.loss<1e12);
    loss+=a.loss*w;
    for(int i=a.lo;i<a.hi;i++){
       double v=w*a.v[i],t=w*std::abs(a.v[i]),e=w*a.e[i],r=w*a.r[i];
       for(int j=a.lo;j<=i;j++){
          int k=i*b+j;
          C[k]+=v*a.v[j];
          E[k]+=(t+e)*a.e[j]+e*std::abs(a.v[j]);
          R[k]+=r*a.r[j];
       }
    }
 }
 double norm(const vector<double>&M)const{
   vector<double> v(b,1),w(b);
   double z=0;
   for(int l=0;l<14;l++){
      double q=0;
      for(int i=0;i<b;i++){
         double s=0;
         for(int j=0;j<b;j++)s+=v[j]*M[max(i,j)*b+min(i,j)];
         w[i]=s;q=max(q,s);
      }
      z=0;
      for(int i=0;i<b;i++){z=max(z,w[i]/v[i]);v[i]=max(1e-10,w[i]/max(1e-20,q));}
   }
   return z;
 }
 std::array<double,4> cost(){
   vector<double>S=E;diag=0;
   // Compensation for signed summation, and a uniform positive floor.
   for(int i=0;i<b;i++)for(int j=0;j<=i;j++){
      int k=i*b+j;
      S[k]+=std::abs(C[k])+1e-8*(1+C[i*b+i]+C[j*b+j]);
      check(S[k]>0&&S[k]<1e9&&R[k]>=0&&R[k]<1e9);
   }
   for(int i=0;i<b;i++)diag+=S[i*b+i]+R[i*b+i];
   check(loss>=0&&loss<1e12);return {norm(S),norm(R),loss,diag+loss};
 }
};
