// All depths of a group of slabs together: profile, periods, phase estimate, high frequencies.
#pragma once
#include "orbits.h"
#include <array>
#include <string>
#include <numeric>
#include <utility>
I pos(I v){return positive(v);}
I power3(I x){return sq(x)*x;}
double now(){return double(std::clock())/CLOCKS_PER_SEC;}
I logarithm(I x){
 check(x.a>0);
 auto f=[](double u){
   int e;double m=std::frexp(u,&e);
   auto l=[](I u){
     I z=(u-1)/(1+u);
     I s=I(0,1);
     for(int i=12;i>=0;--i)s=I(1)/(2*i+1)+sq(z)*s;
     return 2*z*s;
   };
   return l(2*m)+(e-1)*I(.693147180559944,.693147180559947);
 };
 return hull(f(x.a),f(x.b));
}
#include "polynomials.h"
#include "profiles.h"
struct Geometry {
 static const Inv &change(Inv &v,int row){
    v.p=trials[row]+1;v.e1=info[row][0];v.e2=info[row][1]; return v;
 }
 Inv inv;Poly p;I H,k,M,U,cap,dil=1,em1,em2;
 double e1,e2;
 int l,r;
 static const Inv& init(){static const Inv start(depth(3),fits[3],8192);return start;}
 Geometry(int l,int r):inv(init()),p(change(inv,(l+r)/2)),l(l),r(r){
   check(l>=0&&r<128&&r>=l);
   double mc=trials[(l+r)/2][1];
   e1=0;e2=0;
   k=I(1.5+l/128.,1.5+(r+1)/128.);
   for(int j=l;j<=r;j++){
      double scale=trials[j][1]/mc;
      I h=I(info[j][2],info[j][3])/scale,d=scale*hull(1-pm(I(trials[j][0])/256),1/(1-pm(I(trials[j][0])/256)));
      if(j==l)H=h,dil=d;else H=hull(H,h),dil=hull(dil,d);
      double v1=0,v2=0;
      for(int z=0;z<256;z++){
         I w(z/128.-1,(z+1)/128.-1),f=0,f2=0;
         for(int t=10;t>=0;t--){
            I a=I(trials[j][1+t])/scale-inv.p[t];
            f=f*w+a;if(t)f2=f2*w+2*t*a;
         }
         v1=max(v1,pm(f).b);v2=max(v2,pm(f2).b);
      }
      e1=max(e1,(I(v1)+(I(info[j][0])+I(3)/256)/scale).b);
      e2=max(e2,(I(v2)+(I(info[j][1])+I(8)/256)/scale).b);
   }
   M=p.M+pm(e1);
   em1=pm(e1);em2=pm(e2);
   U=15*H*root(H)*M/(pi*series(k))*dil;
   cap=sq(M)/(32*H)*dil;
   check(p.g0.a>e1&&p.g1.a>e2);
   printf("shape e1 %.7g e2 %.7g cap %.7g M %.7g %.7g U %.7g %.7g\n",e1,e2,cap.b,M.a,M.b,U.a,U.b);
 }
 I y(I t)const{return intersect(2*t-1,I(-1,1));}
 I g(I t)const{I z=y(t);return hull(inv.poly(z.a,0),inv.poly(z.b,0))+em1;}
 I gp(I t)const{return inv.poly(y(t),1)+em2;}
 I slope(I a,I b)const{
    return hull(p.mean(y(a.a),y(b.a)),p.mean(y(a.b),y(b.b)))+em1;
 }
 I P(I t)const{return pos(t*slope(0,t));}
 I J(I a,I t,I b)const{
    I s,j;p.div(y(a),y(b),y(t),s,j);
    return (intersect(j,p.g1/2)+em2/2);
 }
 // P''' near the maximum via a first-order differential inequality
 I central(I t)const{
   I z=P(t)*dil,r=g(t)*dil,r2=gp(t)*dil;
   I v=H*dil;
   I h=4*v*t*(1-t),hp=4*v*(1-2*t)/r;
   I Y=h/z,A=2*(Y-hp)/z;
   I F,G,J2;Density(k).eval(Y,F,G,J2);
   I q=(A+F)/4,D=(3*A-F)/(2*z),L=G*A/2;
   I d=(D+L)/4,B=J2*sq(A)/4+G*D/2;
   I q2=((5*D-L)/(2*z)+B)/4;
   return (-3*q*sq(r2)+6*d*sq(r)*r2-q2*sq(sq(r)))/(4*q*r*dil);
 }
 // Lower period slope in b near diagonal, using physical divided differences.
 double small(I a,I b)const{
    check(b.b<.61);
    auto calc=[&](I t,bool low){
       I Y=4*H*(1-t)/slope(0,t);
       I F,G,J2;Density(k).eval(Y,F,G,J2);
       I A=I(1)/3;
       if(t.a>0)A=intersect(hull(F/3,I(1)/3),2*(Y-4*H*(1-2*t)/g(t))/(dil*P(t)));
       else A=hull(F/3,I(1)/3);
       return low?G*A*(I(3)/20):(F+A)/8;
    };
    I L=calc(a.a,false);
    return (root(H*dil)/M/dil*g(b)*dil*calc(b.b,true)/(4*L*root(L))).a;
 }
 double corner()const{
    if(l!=r){
      double c=1;
      for(int i=l;i<=r;i++){Geometry b(i,i);c=min(c,b.corner());}
      return c;
    }
    I r;
    for(int i=-512;i<512;i++){
       I t(.5+i/16384.,.5+(i+1)/16384.);
       r=i==-512?central(t):hull(r,central(t));
    }
    printf("central average %.5f %.5f\n",r.a,r.b);
    // P''(1/2+z)-P''(1/2-z) >= 2 z c
    double c=r.a;
    for(int i=512;i<8192;i++){
       I z(i/16384.,(i+1)/16384.);
       c=min(c,((gp(.5+z)-gp(.5-z))/(2*z)).a);
    }
    printf("paired c %.6g, cutoff %.6g\n",c,(I(c)/(4*M)).a);
    check(c>0);
    return (I(c)/(4*M)).a;
 }
};
struct Grid{
 const Geometry &g;
 Tables tab{16};
 static constexpr int n=16;
 I bins[n],v[n];
 Grid(const Geometry &g):g(g){
    for(int i=0;i<n;i++){
       bins[i]=limit01(sq(hull(tab.S[i*(tab.res/n)],tab.S[(i+1)*(tab.res/n)])));
       v[i]=tab.u[i];
    }
 }
};
struct Orbit{
 const Geometry &g;const Grid &gr;
 I s,a,b,L,u,h,c,S,Ja,Jb,Fa,Fb,f,raw,Q;
 I poly[10],db[10];
 // s=sqrt(2a), h=b-a=u*L, L=1-2a
 Orbit(const Grid&r,I s,I u):g(r.g),gr(r),s(s),u(u){
   a=pos(.5*sq(s)); L=limit01(1-sq(s));
   h=limit01(u*L); c=limit01((1-u)*L);
   b=limit01(hull(a.a+(1-2*I(a.a))*u,a.b+(1-2*I(a.b))*u));
   S=g.slope(a,b); f=c/S;
   // J(t)=P[a,t,b] and derivative w.r.t. b with t fixed, polynomial part
   I A=g.y(a),B=g.y(b),p=g.p.agg[11],l=0,d=0;
   for(int i=10;i>=1;i--){
      d=d*B+2*l;l=l*B+p;p=p*A+g.p.agg[i];
      poly[i-1]=4*l;db[i-1]=4*d;
   }
   Ja=eval(a)+g.em2/2;Jb=eval(b)+g.em2/2;
   Fa=1+f*Ja;Fb=1+f*Jb;
   raw=g.U/S*h*Fa*Fb*exp0(4*g.k*g.H*f);
   check(raw.b>=0);
 }
 I eval(I t)const{
   I Y=g.y(t),r=poly[9];
   for(int i=8;i>=0;--i)r=r*Y+poly[i];
   return intersect(r,g.p.g1/2);
 }
 I pt(I v)const{return limit01(hull(a.a+(I(b.a)-a.a)*v,a.b+(I(b.b)-a.b)*v));}
 // mean by 16 Gauss nodes. Compare to quadratic in J around mid-orbit.
 I mean()const{
    I sum=0;
    for(int i=0;i<Grid::n;i++){
       I t=pt(gr.v[i]);sum=sum+g.g(t)/root(1+f*(eval(t)+g.em2/2));
    }
    // polynomial part expansion: bound range normalized by least F.
    I dev=pm(g.p.g2).b*h/12;
    I d=f*dev/(1+f*(I(max(g.p.g1.a*.5,lo(eval(pt(.5)).a-dev.b)))-g.e2/2));
    I err=2*(I(5)/16)*power3(d)*g.g(b).b;
    return limit01((sum/Grid::n+pm(err))/g.M);
 }
 // s times radial mass and s times period derivative norm
 double sbound(I t)const{
   I top=root(2/g.slope(0,a));
   if(t.a<=0)return top.b;
   return min(top.b,(s/root(g.P(t))).b);
 }
 double vol()const{
    if(b.a<=0)return sbound(a);
    return min(sbound(a),pos(sbound(a)-s/root(g.P(b))).b);
 }
 // At fixed a, lower Q_b. At fixed radius, integrated phase change / Q change.
 std::pair<double,double> deriv(I q)const{
   I tot=0,z1=0,z2=0;
   for(int i=0;i<Grid::n;i++){
      I v=gr.bins[i],t=pt(v),Y=g.y(t);
      I p=poly[9],d=db[9];
      for(int j=8;j>=0;j--){
         d=d*Y+db[j]+2*v*p;p=p*Y+poly[j];
      }
      I j=intersect(p,g.p.g1/2)+g.em2/2,F=1+f*j;
      I K=g.g(t)/root(F);
      if(h.a>0){
         I dJ=d+pm(g.e2*(1+v)/h);
         tot=tot+v*g.gp(t)/root(F)+.5*K*(Fb*j/S-f*dJ)/F;
      }
      // s*(1/r(t)-1/r(b))/(b-t)
      I W;
      if(b.a>0){
         I R=root(g.P(b)),T=root(g.P(t));
         W=I(0,sbound(t))*g.slope(t,b)/g.slope(0,b)*R/(R+T);
      }else W=I(0,(sbound(t)*(I(g.p.g0.b)+g.e1)/g.slope(0,b)).b); // bound for b times the difference quotient
      I dif=I(0,sbound(t));
      if(b.a>0)dif=intersect(dif,W*(h/b)*(1-v));
      z1=z1+K*dif;
      z2=z2+K*W*Fb*g.slope(a,t)/(2*S*F);
   }
   double lower=(tot/(Grid::n*g.M)).a;
   if(h.a<=0||lower<.3){
      if(b.b<.61)lower=max(lower,g.small(a,b));
   }
   if(!(lower>0)){printf("Fail s %.6g u %.6g lower %.7g\n",s.a,u.a,lower);check(false);}

   return {lower,(pi*(b*z1/q+z2/lower)/(Grid::n*g.M*q)).b};
 }
};
struct Cell{ I q;double W,V,dq,A,WA; };
struct Mesh{
 const Grid &r;int n,m;
 vector<Cell> all;
 vector<I> top;
 double c,qfloor=1;
 I gauge(Orbit &o){
   return o.g.U/o.S*limit01(o.b.a>0?o.h/o.b:I(0,1))*o.Fa*o.Fb*exp0(4*o.g.k*o.g.H*o.f);
 }
 Cell &at(int i,int j){return all[i*m+j];}
 I s(int i)const{return I(double(i)/n,double(i+1)/n);}
 I u(int j)const{return I(double(j)/m,double(j+1)/m);}
 Mesh(const Grid &r,int n,int m,double c):r(r),n(n),m(m),all(n*m),top(n),c(c){
   check(n>=8&&m>=8&&n<=1024&&m<=1024);
   double qmin=1,dmin=2;
   for(int i=0;i<n;i++){
      I a=s(i);
      top[i]=Orbit(r,a,1).mean();
      double amax=0,bmax=0;
      for(int j=m-1;j>=0;j--){
         Orbit o(r,a,u(j));
         I q=o.mean();check(q.a>0);
         auto [d,A]=o.deriv(q);
         double local=o.b.a>0?(I(A)/o.b).b:0;
         amax=max(amax,local);bmax=max(bmax,A);
         double W=(o.raw*q).b;
         double wa=(gauge(o)*q*bmax).b;if(o.b.a>0)wa=min(wa,(I(W)*amax).b);
         at(i,j)={q,W,o.vol(),d,o.b.a>0?amax:1.e100,wa};
         qmin=min(qmin,q.a);dmin=min(dmin,d);
      }
   }
   qfloor=qmin;printf("grid %d x %d minQ %.6g minQb %.6g cpu %.3f\n",n,m,qmin,dmin,now());fflush(stdout);
 }
 double tail(double x){
   I hit=0,far=0,miss=0,base=0;
   double mx=0;
   for(int i=0;i<n;i++){
      I L=limit01(1-sq(s(i))),ds=I(s(i).b)-s(i).a;
      for(int j=0;j<m;j++){
         Cell t=at(i,j);
         I wt=t.W*L*ds*(I(u(j).b)-u(j).a),q=t.q;
         I z=I(x)*q.a;
         // 1st matched, min of raw and derivative
         I B=1.46*I(t.WA)/x*(1+z)/(1+2*z);
         hit=hit+L*ds*(I(u(j).b)-u(j).a)*B;
         // all subsequent
         I D=1/(1+2*z)+logarithm(1+2*z)/(2*z);
         far=far+wt*t.V*D;
         if((x*(top[i]-q)).a<=1)mx=max(mx,(I(t.W)*t.V/(t.dq*(q+top[i]))).b);
         base=base+wt*t.V;
      }
   }
   I N=1+I(x);
   // N intervals, sum integrals of log+(1/(x*gap))
   I H=2*N/root(I(c)*x);
   I budget=2*(I(1)+logarithm(hull(I(1),H)));
   miss=mx*budget/sq(I(x));
   printf("x>=%.5g mass %.5g hit %.6g rest %.6g X %.6g (mx %.6g) sum %.7g\n",x,base.b,hit.b,far.b,miss.b,mx,(hit+far+miss).b);
   printf("exact tail %a %a\n",x,(hit+far+miss).b);
   return (hit+far+miss).b;
 }
};
