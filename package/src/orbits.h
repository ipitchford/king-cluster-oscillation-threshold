// Orbits in the fixed triangle: periods, angles and the kernel of M.
#pragma once
#include "profile.h"
#include <ctime>
constexpr int MAXM=4096, MAXQ=256, SUB=256;
I pi(3.141592653589792,3.141592653589794);
I exp0(I x){
 check(x.a> -1&&x.b<4);
 I r(1,1.25); // tail ratio <=4/25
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
 I agg[12],M,g0,g1,g2,g3,U;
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
    check(g0.a>10&&g1.a>20&&p.e1<.03&&p.e2<.12);
    U=I(7.5)*p.H*root(p.H)*M/series(p.k);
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
#ifdef RESIDUAL
#include "trialfield.h"
#endif
struct Bin{double a,b; I norm;};
struct Entry{float left,right;};
struct Row{int i,j;size_t start;};
struct Result{
 vector<Entry> el; vector<Row> row;
 int m; bool upper;
 Result(int m,bool up):m(m),upper(up){}
 float save(double y){
    check(y>=0&&y<1e15);
    static_assert(sizeof(float)==4 && std::numeric_limits<float>::is_iec559);
    float x=(float)y;uint32_t b;std::memcpy(&b,&x,4);
    if(upper)b++;else if(b)b--;std::memcpy(&x,&b,4);return x;
 }
 void add(I l,I r){el.push_back({save(upper?l.b:l.a),save(upper?r.b:r.a)});}
 vector<double> mul(const vector<double>&v)const{
   vector<double> w(m,0.);
   for(auto &a:row){
     const Entry *e=el.data()+a.start;
     double z=0;
     for(int i=a.i;i<a.j;++i){w[i]+=z*e[i-a.i].right;z+=e[i-a.i].left*v[i];}
     z=0;
     for(int i=a.j-1;i>=a.i;--i){z+=e[i-a.i].right*v[i];w[i]+=z*e[i-a.i].left;}
   }
   return w;
 }
 void report(){
   vector<double>v(m,1.),w;
   for(int i=0;i<8;++i){
     w=mul(v);double a=*std::max_element(w.begin(),w.end());
     for(int j=0;j<m;++j)v[j]=max(1.e-14,w[j]/a);
   }
   for(auto x:v)check(x>=1.e-14&&x<=1.1);
   check(row.size()<10000000 && m<=MAXM);
   w=mul(v);double upperratio=0;I low=0.,norm=0.;int idx=0;
   for(int i=0;i<m;++i){
     check(std::isfinite(w[i]));
     I z=I(w[i])*(I(1)+I(-.0000001,.0000001))+I(-1e-100,1e-100);
     if((z/v[i]).b>upperratio)upperratio=(z/v[i]).b,idx=i;
     low=low+v[i]*z;norm=norm+sq(I(v[i]));
   }
   std::printf("%s orbits=%zu entries=%zu Schur=%.10g i=%d Rayleigh=%.10g\n",upper?"upper":"lower",row.size(),el.size(),upperratio,idx,(low/norm).a);
 }
};
struct Solve{
 const Poly &p;const Tables &tab;int q,m;vector<Bin>bins;Result res;
 double worst=100.,minG=1.,maxG=0.;
 Solve(const Poly&p,const Tables&tab,int m,bool up):p(p),tab(tab),q(tab.q),m(m),res(m,up){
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
#ifdef TANGENT
 #include "slope.h"
#endif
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
#ifdef TANGENT
    Jet jet(*this,A,B,L,c,h,z,Ja0+je,Jb0+je,Fa,Fb);
#endif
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
#ifdef TANGENT
       jet.point(j,w,y,g,J,term);
#endif
    }
    DA=DA/q+pm(p.p.e2);
    G=G/q;D=D/q+pm(G*var)+pm((p.g0*je+le*(p.g1/2+je))/(2*L));
    I deficit=DA+z*D;
    // Direct mean period from actual deficit. Later intersect with midpoint rule
    I k1=pm(p.g1),k2=pm(p.g2),k3=pm(p.g3);
    I fl=c*k2/(6*L),fll=c*k3/(12*L);
    I first=k1+p.g0*fl/2, second=k2+k1*fl+p.g0*(.75*sq(fl)+pm(fll)/2);
    I pitch=pi/q;
    I miderr=pm((h*first/2+sq(h)*second/4)*sq(pitch)/24);
    I uniform=pm(le+p.g0*c*je/(2*L));
    I KL[MAXQ+1],KR[MAXQ+1];
    KL[0]=KR[0]=0;
    for(int j=0;j<q;++j){
       KL[j+1]=KL[j]+(K[j]+miderr+2*uniform)/q;
       KR[j+1]=KR[j]+(K[q-1-j]+miderr+2*uniform)/q;
    }
    if(d.a>0)deficit=intersect(deficit,(p.M-KL[q])/d);
    if(deficit.a<=0){
       std::printf("failed gap r %.7g s %.7g gap %.7g %.7g DA %.6g D %.7g\n",r.a,s.a,deficit.a,deficit.b,DA.a,D.a);std::exit(1);
    }
    worst=min(worst,deficit.a);
    I gap=intersect(d*deficit/p.M,1-KL[q]/p.M);
    gap=limit01(gap);
    minG=min(minG,gap.a);maxG=max(maxG,gap.b);
    check(gap.b<1.0);
    // sin(pi*gap)/d
    I den;
    if(gap.b<.25){
       I x=pi*gap,sc=1-sq(x)/6+sq(sq(x))/120-sq(sq(x))*sq(x)*I(0,(I(1)/5040).b);
       den=pi*deficit/p.M*sc;
    }else den=sine(gap)/d;
    I area=(I(r.b)-r.a)*(I(s.b)-s.a);
    I factor=p.U*exp0(4*p.p.k*p.p.H*c/L)*Fa*Fb*h/L*2*area/den;
    I common=root(positive(factor));
    // angular partial integrals bounded by chord error for polynomial model
    I chord=pm(h*first*pi/(16*q*q))+pm(2*uniform/q);
    auto timeat=[&](I *pre,double x){
       int i=min(q-1,max(0,int(q*x)));
       I frac=q*I(x)-i;
       return ((1-frac)*pre[i]+frac*pre[i+1]+chord)/p.M;
    };
    auto range=[&](I* pre,double x,double y){
       return tab.sinfast(limit01(I(timeat(pre,x).a,timeat(pre,y).b)));
    };
#ifdef GROUPED
#ifdef RESIDUAL
    residual(f,d,a,b,common,KL,KR,chord,(I(r.a)+r.b)*(I(s.a)+s.b)/4);
#else
    group(r,s,d,f,a,b,common,KL,KR,chord);
#endif
    return;
#endif
#ifdef TANGENT
    jet.finish(deficit,gap,KL,KR,chord);
#endif
    int i=0;
    while(i<m&&bins[i].b<=a.a)++i;
    Row row{i,i,res.el.size()};
    for(;i<m&&bins[i].a<b.b;++i){
       auto &bin=bins[i];
       bool full=bin.a>=a.b&&bin.b<=b.a;
       I weight=i==0?I(0,(1/root(root((I(p.g0.a)-le.b)*I(.5)))).b):root(positive(r*s))*bin.norm;
       I t=I(bin.a,bin.b);
       I xu=h.a<=0?I(0,1):limit01((t-a)/h);
       I eta=tab.angle(xu);
       I l=range(KL,eta.a,eta.b),rr=range(KR,1-eta.b,1-eta.a);
       if(!full)l.a=rr.a=0;
       I scale=positive(weight*common);
#ifdef TANGENT
       jet.push(i,eta,scale,l,rr,KL,KR,chord);
#else
       res.add(positive(scale*l),positive(scale*rr));
#endif
       row.j++;
    }
    if(row.j>row.i)res.row.push_back(row);
#ifdef TANGENT
    if(row.j>row.i)other.row.push_back(row);
#endif
 }
#ifdef GROUPED
 #include "grouped.h"
#ifdef RESIDUAL
 #include "residual.h"
#endif
#endif
 void run(int n,int ns){
   check(n>=4&&ns>=4&&n<=4096&&ns<=4096);
   res.el.reserve((size_t)n*ns*m*2/3);
   for(int i=0;i<n;++i){
     for(int j=0;j<ns;++j)cell(I(double(i)/n,double(i+1)/n),I(double(j)/ns,double(j+1)/ns));
   }
   std::printf("gap quotient min %.7g max gap %.7g\n",worst,maxG);res.report();
 }
};
