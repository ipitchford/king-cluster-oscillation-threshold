// Profile at one depth. Encloses H and C and the errors of a polynomial for P' and P''.
#pragma once
#include "interval.h"
#include <vector>
#include <array>
using std::vector;
struct Node{I z,y,h,hp,q,d;};
inline void coefficients(){coeff[0]=1;for(int i=1;i<=DEGREE;++i)coeff[i]=coeff[i-1]/(i+2.5);}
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
 // Only the coefficients of B and the polynomial; k, H and the errors are set by the caller.
 explicit Inv(const double *fit):p(fit){
   coefficients();
 }
 Inv(I k0,const double *fit,int mesh):k(k0),p(fit){
   check(mesh>=1024 && mesh<=131072 && !(mesh&(mesh-1)));
   coefficients();
   Density dot(k);
   double h=1./mesh; W W0{0,1};vector<Node>v;
   int core=-1;
   for(int j=0;j<=RADIUS*mesh;++j){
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
   constexpr double NEAR=RANGE==4?10:1.25;
   I prev,preverr;
   double pe=0;
   for(int j=0;j<N;++j){
     auto f=v[j]; I Z=f.z-C,w,pr,prr;
     if(Z.a>NEAR||Z.b< -NEAR){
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
       // Away from the centre bound N'' directly. Near it use Schaaf's inequality, tested here, or,
       // in range 4, a bound for the derivative of P'' in z.
       I pbox=hull(preverr,prr);
       if((left.z-C).a>(RANGE==4?12:RANGE==0?3:6)||(RANGE==4&&(f.z-C).b< -12)){
         I hp=hull(left.hp,f.hp),q=hull(left.q,f.q),d=hull(left.d,f.d),V=H-hull(left.h,f.h);
         I np2=(V*(6*sq(q)-2*hp*d)-3*sq(hp)*q)/sq(sq(hp));
         pbox=pbox+pm(8*H*np2*(f.z-left.z)/2);
       }else if(RANGE==4){
         // The moments on every segment from C to a point of the cell.
         auto in=v[min(core-1,j-1)],out=v[max(core+1,j)];
         I R=hull(in.z,out.z);check(R.a>1&&R.a<=C.a&&R.b>=C.b);
         I q=hull(in.q,out.q),d=hull(in.d,out.d);
         I F,G,J;dot.eval(in.y,F,G,J);
         I A=2*(in.y-in.hp)/in.z,D=(3*A-F)/(2*in.z);
         I eq=hull(I(0),(J*sq(A)/4+G*D/2+(5*D-G*A/2)/(2*in.z))/4);
         I a=q,b=q/2,u=d/2,l=d/6,up=-eq/3,lp=-eq/12;
         I deriv=8*H*((-l*u+2*b*up-a*lp)*a+3*u*(2*b*u-a*l))/sq(sq(a));
         pbox=pbox+pm(deriv*(f.z-left.z)/2);
       }else{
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
