// Orbits in the fixed triangle: periods, angles and the kernel of M.
#pragma once
#include "profile.h"
#include <ctime>
constexpr int MAXM=4096, MAXQ=256, SUB=256;
I pi(3.141592653589792,3.141592653589794);
I exp0(I x){
 check(x.a> -1&&x.b<EXPO);
 I r(1,EXPO_TAIL); // tail ratio at most EXPO/25
 for(int i=24;i>=1;--i)r=1+x*r/i;
 return r;
}
I sin0(I x){
 // radians in [-2,2]
 check(x.a>=-2&&x.b<=2);
 I r(0,1);
 for(int j=11;j>=1;--j)r=1-sq(x)*r/((2*j)*(2*j+1));
 return x*r;
}
I cos0(I x){
 check(x.a>=-2&&x.b<=2);
 I r(0,1);
 for(int j=11;j>=1;--j)r=1-sq(x)*r/((2*j)*(2*j-1));
 return r;
}
I limit01(I x){return intersect(x,I(0,1));}
I sine(I y){
 // sin(pi*y), y in [0,1]
 y=limit01(y);
 auto si=[](double x){return sin0((x>.5?(1-I(x)):I(x))*pi);};
 I r=hull(si(y.a),si(y.b));
 return limit01(I(r.a,(y.a<=.5&&y.b>=.5)?1:r.b));
}
struct Tables{
 static constexpr int res=65536;
 I S[res+1];double grid[MAXQ*SUB+1];
 int q;
 I w[MAXQ],u[MAXQ]; // Gauss nodes centred at w=2xi-1
 Tables(int n):q(n){
   check(q>=16&&q<=MAXQ&&!(q&(q-1)));
   for(int j=0;j<=res;++j)S[j]=sin0(pi*(.5*j/res));
   for(int j=0;j<=SUB*q;++j)grid[j]=sq(S[j*(res/(SUB*q))]).a;
   for(int j=1;j<=SUB*q;++j)check(grid[j]>sq(S[(j-1)*(res/(SUB*q))]).b);
   for(int j=0;j<q;++j){
     I a=pi*I((j+.5)/q-.5);
     w[j]=sin0(a);u[j]=(1+w[j])/2;
   }
 }
 I sinfast(I t)const{
   t=limit01(t);
   
   I s=1-t;double low=min(t.a,s.a),high=(t.a<=.5&&t.b>=.5)?.5:min(t.b,s.b);
   int a=max(0,(int)(2*res*low)),b=min(res,1+(int)(2*res*high));
   return {max(0.,S[a].a),min(1.,S[b].b)};
 }
 // normalized eta in [0,1]. grid lower endpoints plus an adjacent point enclosure.
 I angle(I t)const{
    t=limit01(t);
    auto idx=[&](double x){
       int i=std::upper_bound(grid,grid+SUB*q+1,x)-grid-1;
       return min(SUB*q,max(0,i));
    };
    int l=idx(t.a),r=idx(t.b);
    return {max(0,l-1)/double(SUB*q),min(SUB*q,r+1)/double(SUB*q)};
 }
};
struct Poly{
 const Inv &p;
 I agg[12],M,g0,g1,g2,g3;
 Poly(const Inv &p):p(p){
    M=0;agg[0]=0;
    I m=1;
    for(int i=0;i<=10;++i){
      agg[i+1]=I(p.p[i])/(2*i+2);
      if(i%2==0){if(i)m=m*(i-1)/i; M=M+p.p[i]*m;}
    }
    M=M+pm(p.e1);
    for(int j=0;j<4096;++j){
      I x(-1.+j/2048.,-1.+(j+1)/2048.);
      I a=p.poly(x,0),b=p.poly(x,1),c=p.poly(x,2),d=p.poly(x,3);
      if(!j)g0=a,g1=b,g2=c,g3=d;
      else g0=hull(g0,a),g1=hull(g1,b),g2=hull(g2,c),g3=hull(g3,d);
    }
    // P' and P'' of every profile concerned are positive.
    check(g0.a>10&&g0.a-p.e1>9&&g1.a>10&&g1.a>p.e2&&(g0+pm(p.e1)).b<PRIME);
 }
 // Slope P[a,b], second divided difference P[a,b,t]. Centered coordinate in [-1,1].
 void div(I A,I B,I T,I &L,I &J)const{
    I v=agg[11],l=0,j=0;
    for(int i=10;i>=0;--i){
      j=j*T+l;
      l=l*B+v;
      v=v*A+agg[i];
    }
    L=l*2; J=j*4;
 }
 I mean(I A,I B)const{
    I v=agg[11],l=0;
    for(int i=10;i>=0;--i){l=l*B+v;v=v*A+agg[i];}
    return 2*l;
 }
 I pair(I A,I B)const{ // derivative polynomial and its first divided difference
    I v=p.p[10],l=0;
    for(int i=9;i>=0;--i){l=l*B+v;v=v*A+p.p[i];}
    return l;
 }
};
struct Bin{double a,b; I norm;};
#ifdef GROUPED
constexpr int RATIO=16384;I table[RATIO+1];
struct Solve{
 const Poly &p;const Tables &tab;int q,m;vector<Bin>bins;bool upper;
 double worst=100.;
 Solve(const Poly&p,const Tables&tab,int m,bool up):p(p),tab(tab),q(tab.q),m(m),upper(up){
   check(m>=4&&m<=MAXM);
   for(int i=0;i<m;++i){
      double a=sq(I(1.*i/m)).a,b=sq(I(1.*(i+1)/m)).a;
      if(!i)a=0;
      if(i+1==m)b=1;
      auto P=[&](double t){return t*(p.mean(-1,2*I(t)-1)+pm(p.p.e1));};
      I A=root(positive(P(a))),B=root(P(b));
      I diff=(I(b)-a)*(p.mean(2*I(a)-1,2*I(b)-1)+pm(p.p.e1));
      bins.push_back({a,b,i==0?I(0):root(diff/(A*B*(A+B)))});
   }
 }
 void cell(I r,I s){
    I d=limit01(sq(r)),f=limit01(sq(s)),a=.5*d*f,h=limit01(1-d),z=limit01(1-f),c=d*z;
    I b=limit01(1-d*(1-.5*f)),A=intersect(2*a-1,I(-1,1)),B=intersect(2*b-1,I(-1,1));
    I L,Ja,Jb;
    p.div(A,B,A,L,Ja);p.div(A,B,B,L,Jb);
    // monotone first slope L, exploit monotonicity of P', use endpoints
    I le=pm(p.p.e1),je=pm(p.p.e2/2);
    L=hull(p.mean(A.a,B.a),p.mean(A.b,B.b))+le;
    I Ja0=intersect(Ja,p.g1/2),Jb0=intersect(Jb,p.g1/2);
    I Fa=1+c*(Ja0+je)/L,Fb=1+c*(Jb0+je)/L;
    I K[MAXQ],D=0,DA=0,G=0;
    // Variance correction for U(J), polynomial degree <=28 integrated exactly.
    
    I Jlim=pm(p.g2)*h/12; // distance of J from value at midpoint
    I var=(I(3)/8)*c/sq(L)*sq(Jlim); // upper on half 2nd derivative times spread^2
    for(int j=0;j<q;++j){
       I w=tab.w[j];
       // y = 2(a+h*x)-1 = w - d(w+z)
       I y=intersect(w-d*(w+z),I(-1,1));
       I g=hull(p.p.poly(y.a,0),p.p.poly(y.b,0)),l,J;
       p.div(A,B,y,l,J);
       J=intersect(J,p.g1/2);
       I F=1+c*J/L;
       I R=root(F);
       I term=J/(L*R*(1+R));
       DA=DA+(w+z)*p.pair(w,y);
       D=D+g*term;
       G=G+g;
       K[j]=(g+le)/root(1+c*(J+je)/L);
    }
    DA=DA/q+pm(I(p.p.e2)/2); // the mean of |w+z| is at most 1
    G=G/q;D=D/q+pm(G*var)+pm((p.g0*je+le*(p.g1/2+je))/(2*L));
    I deficit=DA+z*D;
    // Direct mean period from actual deficit. Later intersect with midpoint rule
    I k1=pm(p.g1),k2=pm(p.g2),k3=pm(p.g3);
    I fl=c*k2/(6*L),fll=c*k3/(12*L);
    I first=k1+(p.g0+le)*fl/2, second=k2+k1*fl+(p.g0+le)*(.75*sq(fl)+pm(fll)/2);
    I pitch=pi/q;
    I miderr=pm((h*first/2+sq(h)*second/4)*sq(pitch)/24);
    // The error of the fit needs no further term: K lies between two smooth functions, see Appendix A.
    I KL[MAXQ+1],KR[MAXQ+1];
    KL[0]=KR[0]=0;
    for(int j=0;j<q;++j){
       KL[j+1]=KL[j]+(K[j]+miderr)/q;
       KR[j+1]=KR[j]+(K[q-1-j]+miderr)/q;
    }
    if(d.a>0)deficit=intersect(deficit,(p.M-KL[q])/d);
    if(deficit.a<=0){
       std::printf("failed gap r %.7g s %.7g gap %.7g %.7g DA %.6g D %.7g\n",r.a,s.a,deficit.a,deficit.b,DA.a,D.a);std::exit(1);
    }
    worst=min(worst,deficit.a);
    I gap=intersect(d*deficit/p.M,1-KL[q]/p.M);
    gap=limit01(gap);
    check(gap.b<1.0);
    // sin(pi*gap)/d
    I den;
    if(gap.b<.25){
       I x=pi*gap,sc=1-sq(x)/6+sq(sq(x))/120-sq(sq(x))*sq(x)*I(0,(I(1)/5040).b);
       den=pi*deficit/p.M*sc;
    }else den=sine(gap)/d;
    I area=(I(r.b)-r.a)*(I(s.b)-s.a);
    // The factor increases with c/L. Take the entries of the table on either side.
    I pos=positive(c/L)*8*RATIO;
    int i0=int(pos.a),i1=1+int(pos.b);check(i0>=0&&i0<=i1&&i1<=RATIO*TABLE/16);
    I factor=I(table[i0].a,table[i1].b)*Fa*Fb*h/L*2*area/den;
    I common=root(positive(factor));
    // angular partial integrals bounded by chord error for polynomial model
    I chord=pm(h*first*pi/(16*q*q));
    group(r,s,d,f,a,b,common,KL,KR,chord);
 }
 #include "grouped.h"
};
#endif
