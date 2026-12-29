// Profile at one depth. Encloses H and C and the errors of a polynomial for P' and P''.
#pragma once
#include "interval.h"
#include <vector>
#include <array>
using std::vector;
// Fitted polynomials for P' at the depths 1.5, 2.03, 2.07 and 2.05. Their errors are enclosed below.
const double fits[4][11]={
{37.099949587129395,33.95469600970221,9.218095627879286,-2.524454105831617,-2.229241446667506,0.06359182550507839,0.5584297897217332,0.11962369632260823,-0.09182309189390893,-0.015189091097573375,0.01826337087133878},
{43.54750449061299,40.60534699224891,9.894428213851548,-3.2730143163309857,-2.1948997144273013,0.30597619170489837,0.5634558661366182,0.04687910344202497,-0.1027314375982561,-0.002672627262480933,0.02157771426759848},
{44.122795480509424,41.19564298271741,9.950977874885618,-3.3341538171912397,-2.189930750906995,0.324315759422244,0.5623910680431495,0.04146167448876522,-0.1029328620022832,-0.0017374946307126668,0.021717487578903433},
{43.833374016244335,40.89872846855294,9.922592785378027,-3.303498730783886,-2.1924555553160903,0.3151483781192028,0.562947744729477,0.04416724121047526,-0.1028429955435803,-0.002204252704642284,0.021649457175076686}};
struct Node{I z,y,h,hp,q,d;};
inline I depth(int id){check(id>=0&&id<4);return id==0?I(15)/10:id==1?I(203)/100:id==2?I(207)/100:I(41)/20;}
struct Inv{
 I k,H,C; double e1=0,e2=0; const double *p;
 I poly(I w,int order)const{
   I a=0;
   for(int i=10;i>=order;--i){
     I c=p[i];for(int j=0;j<order;++j)c=c*(2*(i-j));
     a=a*w+c;
   }
   return a;
 }
 Inv(I k0,const double *fit,int mesh):k(k0),p(fit){
   check(mesh>=1024 && mesh<=131072 && !(mesh&(mesh-1)));
   for(int i=0;i<=24;++i)coeff[i]=i?coeff[i-1]/(i+2.5):I(1);
   Density dot(k);
   double h=1./mesh; W W0{0,1};vector<Node>v;
   int core=-1;
   for(int j=0;j<=8*mesh;++j){
     double x=j*h; I z=I(x)*x,Y=j==0?I(1):W0.w/x;
     I F,G,J;dot.eval(Y,F,G,J);
     I A=j==0?I(1)/3:(Y-W0.v)/z;
     I D=j==0?G/30:(3*A-F)/(2*z);
     D=intersect(D,hull(G*A/10,(k+2.5*dot.m)/30));
     v.push_back({z,Y,z*Y,(Y+W0.v)/2,(A+F)/4,(D+G*A/2)/4});
     if(v.back().hp.b<0&&core<0)core=j;
     if(Y.b<0)break;
     step(x,h,W0,dot);
   }
   check(core>1 && v.back().y.b<0);
   while(core>1 && v[core-1].hp.a<=0)--core;
   check(core>1&&core+1<int(v.size()));
   Node n=v[core-1],m=v[core+1];check(m.hp.b<0);
   I Q=hull(n.q,m.q);
   C=n.z+n.hp/Q;
   H=n.h+n.hp*(C-n.z)-Q*sq(C-n.z)/2;
   // x nodes bracket arbitrary z. Near c use integral expressions by monotone endpoint values.
   int N=(int)v.size();
   auto locate=[&](double z){
     int a=0,b=N-1;
     while(b-a>1){int i=(a+b)/2;if(v[i].z.b<z)a=i;else b=i;}return a;
   };
   auto lookup=[&](I z){
      int a=locate(z.a),b=min(N-1,locate(z.b)+2);
      check(v[a].z.b<=z.a && v[b].z.a>=z.b);
      I D=hull(v[a].d,v[b].d),M=I(.5)*(z.a+I(z.b));
      I Q=v[a].q-D*(M-v[a].z);
      I F,G,J;dot.eval(hull(v[a].y,v[b].y),F,G,J);
      I Z=hull(v[a].z,v[b].z),A=2*(hull(v[a].y,v[b].y)-hull(v[a].hp,v[b].hp))/Z;
      I Dl=(3*A-F)/(2*Z);
      I eq=(J*sq(A)/4+G*Dl/2+(5*Dl-G*A/2)/(2*Z))/4;
      I dd=v[a].d-eq*(M-v[a].z);
      // enclose values at midpoint of input interval
      return std::array<I,4>{Q,dd,D,eq};
   };
   I prev,preverr;
   double pe=0;
   for(int j=0;j<N;++j){
     auto f=v[j]; I Z=f.z-C,w,pr,prr;
     if(Z.a>1.25||Z.b< -1.25){
       I V=H-f.h;
       w=root(V/H);if(Z.b<0)w=-w;
       I hp=Z.a>0?-f.hp:f.hp; pr=4*H*(Z.a>0?w:-w)/hp;
       // f.hp is negative on right; division below corrected by switching orientation
       prr=8*H*(sq(f.hp)-2*V*f.q)/(hp*sq(hp));if(Z.b<0)prr=-prr;
     }else{
       // Composite range enclosure, moments of q and d.
       I a=0,b=0,u=0,l=0;
       const int bins=64;
       for(int i=0;i<bins;++i){
          double x=double(i)/bins,y=double(i+1)/bins;
          I T(x,y);
          I zz=C+T*Z,zc=C+((x+y)*.5)*Z,mid=(I(zz.a)+zz.b)*.5;
          auto [q,d,D,eq]=lookup(zz);
          q=q-D*(zc-mid);d=d-eq*(zc-mid);
          I off1=zz-zc;
          I c1=I(y-x),c2=(sq(I(y))-sq(I(x)))/2,c3=(I(y)*y*y-I(x)*x*x)/3;
          I j1=c1*c1*c1/12,tm=.5*(x+y);
          
          double ds=(D.a+D.b)/2, es=(eq.a+eq.b)/2;
          q=q+pm((D-ds)*off1);d=d+pm((eq-es)*off1);
          a=a+c1*q;b=b+(c1-c2)*q+ds*j1*Z;u=u+c2*d-es*j1*Z;l=l+(c2-c3)*d-es*j1*(1-2*tm)*Z;
       }
       w=Z*root(b/H);
       pr=4*root(H*b)/a;
       prr=8*H*(2*b*u-a*l)/(sq(a)*a);
     }
     I er=pr-poly(w,0);
     if(j){
       I wbox=hull(prev,w);
       auto left=v[j-1];
       // On either side away from centre bound N'' directly, near centre use Schaaf positivity.
       I pbox=hull(preverr,prr);
       if((left.z-C).a>6){
         I hp=hull(left.hp,f.hp),q=hull(left.q,f.q),d=hull(left.d,f.d),V=H-hull(left.h,f.h);
         I np2=(V*(6*sq(q)-2*hp*d)-3*sq(hp)*q)/sq(sq(hp));
         pbox=pbox+pm(8*H*np2*(f.z-left.z)/2);
       }else{
         // monotonicity certified separately by the same q test, use local bounds for q''
      
         // derivative-free upper using monotonicity of q'' and its value on the left
         I F,G,J;dot.eval(left.y,F,G,J);
         I Al=(j==1)?I(1)/3:2*(left.y-left.hp)/left.z;
         I Dl=(j==1)?G/30:(3*Al-F)/(2*left.z);
         Dl=intersect(Dl,hull(G*Al/10,(k+2.5*dot.m)/30));
         I el=J*sq(Al)/4+G*Dl/2, E=(j==1)?el/7:(5*Dl-G*Al/2)/(2*left.z);
         I eq=hull((E+el)/4,I(0));
         if(left.z.b<.25){
            I g=dot.k+2.5*dot.m;
            eq=intersect(eq,I(0,(((dot.k*g+3.75*dot.m)/36+g*g/60)*2/7).b));
         }
         if((5*sq(f.d)-3*left.q*eq).a<=0){fprintf(stderr,"fail x=%g q=%g d=%g eq=%g\n",j*h,left.q.b,f.d.a,eq.b);std::exit(1);}
       }
       I err2=pbox-poly(wbox,1); double e=pm(err2).b;
       if(e>e2){e2=e;pe=w.a;}
       e1=max(e1,(pm(er)+I(e)*(w-prev)/2).b);
     }
     prev=w;preverr=prr;
   }
   std::printf("depth %a %a H=[%.11g,%.11g] c=[%.11g,%.11g] errors %.9g %.9g (w near %.6g)\n",k.a,k.b,H.a,H.b,C.a,C.b,e1,e2,pe);std::fflush(stdout);
 }
};
