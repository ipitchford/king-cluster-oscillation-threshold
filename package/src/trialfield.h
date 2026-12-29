// Trial fields at the depths 2.03 and 2.07 (ordinary fits, no property of them is assumed).
#pragma once
constexpr double fielddata[2][14]={
{1,1,11,1.0,0.6248004972681462,0.10405464019422335,0.015493809954816948,0.0194784486122969,0.3422660797076279,-0.18359177365518042,-0.6101304121108589,0.23468232978438294,0.5066451434722666,-0.16242328052693664},
{1,1,11,1.0,0.6351603636465345,0.11505173211798889,0.018833554333752358,0.020031877109505228,0.3399813969224486,-0.1846087985524599,-0.6056814362076562,0.23673326772224723,0.5030140970006881,-0.1635148798956303},
};
// W=v*g. The trial field is W/v in the t space.
struct Trial{
 const double *c;int a,b,n;I norm;
 Trial(int id,const Poly &p):c(fielddata[id-1]+3),a(fielddata[id-1][0]),b(fielddata[id-1][1]),n(fielddata[id-1][2]){
   check(a>=1&&a<=2&&b>=1&&b<=32&&n>=1&&n<=11);
   norm=0;
   const int N=262144;
   for(int i=0;i<N;++i){
      I t(double(i)/N,double(i+1)/N);
      I w=weight(t);
      norm=norm+sq(w)*v2inv(t,p)/N;
   }
   std::printf("trial a=%d b=%d n=%d norm2=[%.12g,%.12g]\n",a,b,n,norm.a,norm.b);
 }
 I weight(I t)const{
    I r=hull((1-I(t.a))/(1+b*I(t.a)),(1-I(t.b))/(1+b*I(t.b)));
    I x=2*r-1,v=c[n-1];
    for(int j=n-2;j>=0;--j)v=v*x+c[j];
    check(v.a>0);
    I w=positive(v*r);return a==1?w:positive(w*(1-t));
 }
 static I v2inv(I t,const Poly &p){
    I mean=hull(p.mean(-1,2*I(t.a)-1),p.mean(-1,2*I(t.b)-1))+pm(p.p.e1);
    I g=hull(p.p.poly(2*I(t.a)-1,0),p.p.poly(2*I(t.b)-1,0))+pm(p.p.e1);
    I P=positive(t*mean);
    return positive(2*P*root(P)/g);
 }
};
