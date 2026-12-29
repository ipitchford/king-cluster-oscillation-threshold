// The profile on slab idx of a range: H, the errors of the polynomials for P' and P'', and of those for their
// derivatives in depth. Proves the bounds of profiles0.h to profiles4.h that gap, sweep and mid use.
#include "profile.h"
#include <ctime>
int idx;
I limit01(I x){return intersect(x,I(0,1));}
#if RANGE==0
// B'/B and its derivative, without a division by k. The last term is of degree 16.
std::array<I,2> logB(I t){
 t=positive(t);check(t.b<1.6);
 I p=0,d=0;
 for(int j=16;j>=1;j--){
    I c=j*coeff[j];if(j==16)c=c*I(1,1.125);
    p=p*t+c;if(j>=2)d=d*t+(j-1)*c;
 }
 I B=series(t),b=p/B;
 return {b,d/B-sq(b)};
}
#endif
struct Envelope{
 I z,Y,v,y,w,hp,hpk,q,d,dd,qk,dk;
};
struct Avg {
 I q,q1,q2,u,u1,u2,m;
 static I join(I a,I b,I h){
    auto f=[&](double c){return a*c+b*(1-I(c));};
    return hull(f(h.a),f(h.b));
 }
 Avg combine(Avg b,I h) const {
    h=limit01(h);
    I h2=limit01(sq(h)),h3=limit01(h*h2);
    return {join(q,b.q,h),join(q1,b.q1,h2),join(q2,b.q2,h3),join(u,b.u,h),join(u1,b.u1,h2),join(u2,b.u2,h3),join(m,b.m,h2)};
 }
 Avg merge(Avg b)const{return {hull(q,b.q),hull(q1,b.q1),hull(q2,b.q2),hull(u,b.u),hull(u1,b.u1),hull(u2,b.u2),hull(m,b.m)};}
};
struct Band{
 I eps,k,b,bp,tau,C,H,scale,wide;const Inv &inv;
 vector<Envelope> v;
 int m;
 double amax=0,bmax=0,ax=0,bx=0,near=0,far=0;
 Band(I shift,I rad,I width,const Inv &inv,int m):eps(rad),k(inv.k+shift+pm(eps)),wide(width),inv(inv),m(m){
   I kc=inv.k+shift;
   check(m>=1024&&m<=131072&&!(m&(m-1)));
   Density d0(kc),d(k);
#if RANGE==0
   check(kc.a>0);
   auto both=logB(k);b=both[0];bp=both[1];
   I b0=logB(kc)[0];
#else
   b=1-2.5*(1-d.m)/k;bp=2.5*((1-d.m)/sq(k)-b*d.m/k);
   I b0=1-2.5*(1-d0.m)/kc;
   b=intersect(b,b0+pm(bp*eps));
#endif
   check(b.a>0&&b.b<1);
   double h=1./m;
   I sec=0,daUpper=0;
   I a0=rate()*(shift+pm(eps));scale=intersect(hull(1+a0,1/(1-a0)),I(.99,1.01));
   check(pm(a0).b<.005);
   W W0{0,1},L{0,0};
   
   int li=-1,ri=-1;
   for(int i=0;i<RADIUS*m;++i){
     double x=i*h;
     I Y=i==0?I(1):W0.w/x,z0=I(x)*x;
     I F,G,J;d0.eval(Y,F,G,J);
     I fk=(Y*G-(2.5+kc*b0)*F)/kc;
     I A=i==0?I(1)/3:(Y-W0.v)/z0;
     W w=W0;step(x,h,w,d0);
     I X(x,x+h),z=sq(X),Yb=hull(Y,w.w/(x+h)),F0,G0,J0;d0.eval(Yb,F0,G0,J0);
     I Yx=-X*(A-I(0,h)*(2*I(x)+h)*(d0.k+2.5*d0.m)/30);
     I K=(Yb*G0-(2.5+kc*b0)*F0)/kc,KG=F0+kc*K-b0*(G0-kc*F0);
     I vb=pm(z/2),wb=pm(z*X/6),span(0,h);
     for(int j=0;j<3;++j){
        wb=intersect(wb,L.w+span*vb);
        vb=intersect(vb,L.v+span*(-G0*wb-X*K));
     }
     I h2=-G*L.w-x*fk,h3=-G0*vb-Yx*(J0*wb+X*KG)-K;
     W next{L.w+h*(L.v+h*(h2/2+h*h3/6)),L.v+h*(h2+h*h3/2)};
     I y0=i?wb/X:pm(z/6);
     I y=pm(z/6),v1=pm(z/2),f,g,j,df,dg,sc,Y1;
     for(int t=0;t<3;++t){
        Y1=intersect(Yb+pm(y*eps),I(-32,1));
        d.eval(Y1,f,g,j);
#if RANGE==0
        auto Z=logB(k*positive(Y1));I W=positive(Y1)*Z[0]-b;df=f*W;
        dg=f+k*df-b*(g-k*f);
        I ddf=f*(sq(W)+sq(positive(Y1))*Z[1]-bp);
#else
        df=(Y1*g-(2.5+k*b)*f)/k;
        dg=f+k*df-b*(g-k*f);
        I ddf=(Y1*dg-(b+k*bp)*f-(3.5+k*b)*df)/k;
#endif
        I src=j*sq(y)+2*dg*y+ddf;
        sc=sec+I(0,h)*X*pm(src);
        y=intersect(y,y0+pm(sc*eps));v1=intersect(v1,vb+pm(sc*eps));
     }
     sec=sc;
     I V=hull(W0.v,w.v)+pm(v1*eps);
     I dotF=df+g*y;
     daUpper=hull(daUpper,dotF/3);
     I da=i?intersect(daUpper,(y-v1)/z):daUpper;
     I A1=intersect(hull(f/3,I(1)/3),hull(A,(w.w/(x+h)-w.v)/sq(I(x+h)))+pm(da*eps));
     if(i)A1=intersect(A1,(Y1-V)/z);
     I D=hull(g*A1/10,(k+2.5*d.m)/30);
     if(i) D=intersect(D,(3*A1-f)/(2*z));
     I q=(A1+f)/4,dd=(D+g*A1/2)/4,qk=(da+dotF)/4,dk=0,d2=0;
     if(z.a>1.){
        dk=((3*da-dotF)/(2*z)+((dg+j*y)*A1+g*da)/2)/4;
        d2=((5*D-g*A1/2)/(2*z)+j*sq(A1)/4+g*D/2)/4;
     }
     I hp=(Y1+V)/2,hpk=(y+v1)/2;
     if(hp.a<=0&&hp.b>=0){if(li<0)li=i;ri=i;}
     v.push_back({z,Y1,V,y,v1,hp,hpk,q,dd,d2,qk,dk});
     if(Y1.b<0)break;
     L=next;W0=w;
   }
   check(li>0&&ri>=li&&v.back().Y.b<0);
   C=hull(v[li].z,v[ri].z);
   I hk=v[li].z*v[li].y,hh=v[li].z*v[li].Y;
   for(int i=li;i<=ri;++i){
      hk=hull(hk,v[i].z*v[i].y);hh=hull(hh,v[i].z*v[i].Y);
   }
   H=hh;
   tau=hk/H;
   std::printf("piece %a %a C=[%.10g,%.10g] H=[%.10g,%.10g] tau=[%.10g,%.10g] b=[%.10g,%.10g] variation %.7g\n",k.a,k.b,C.a,C.b,H.a,H.b,tau.a,tau.b,b.a,b.b,sec.b);
   check(tau.a>0&&tau.b<TAU);
   auto av=[&](int i){
      auto &p=v[i];check(p.z.a>1.);
      return Avg{p.q,-p.d,p.dd,p.hpk-tau*p.hp,-p.qk+tau*p.q,p.dk-tau*p.d,p.q};
   };
   Avg mid=av(li);
   for(int i=li;i<=ri;++i)mid=mid.merge(av(i));
   for(int i=li;i<=ri;++i)inspect(i,mid,true);
   for(int dir:{-1,1}){
      Avg prev=mid;
      for(int i=(dir>0?ri:li)+dir;i>=0&&i<(int)v.size();i+=dir){
         I z=v[i].z,Z=dir*(z-C);
         if(Z.a>(dir>0?OUTSIDE:INSIDE)){inspect(i,prev,false);continue;}
         double x0=double(i)/m,x1=double(i+1)/m;
         double a=dir>0?x0*x0:x1*x1,bx=dir>0?x1*x1:x0*x0;
         I dist=dir*(I(bx)-C);
         I l=dist.a<=0?I(0,1):limit01(1-dir*(I(bx)-a)/dist);
         Avg next=prev.combine(av(i),l);
         inspect(i,prev.merge(next),true);
         prev=next;
      }
   }
   std::printf("grid=%d errors %.8g at %.6g, %.8g at %.6g near=%.8g far=%.8g\n",m,amax,ax,bmax,this->bx,near,far);
 }
 static I rate(){return trials[idx][0];}
 void inspect(int i,Avg a,bool local){
   auto p=v[i];I x=p.z-C,w,r,rz,rzz;
   if(local){
      r=a.u/a.q;
      rz=(a.u1-a.q1*r)/(2*a.q);
      rzz=((a.u2-a.q2*r)/3-a.q1*rz)/a.q;
      w=x*root((a.q-a.m/2)/H);
   }else{
      I sig=x.a>0?1:-1,den=-sig*p.hp;
      r=sig*p.z*(p.y-tau*p.Y)/den;
      rz=sig*(p.hpk-tau*p.hp-p.q*r)/den;
      rzz=sig*(-p.qk+tau*p.q+p.d*r-2*p.q*rz)/den;
      w=sig*root((H-p.z*p.Y)/H);
   }
   if(w.a>1||w.b< -1)return;
   w=intersect(w,I(-1,1));
   I p1=inv.poly(w,0)+pm(inv.e1+CAP1*wide),p2=inv.poly(w,1)+pm(inv.e2+CAP2*wide);
   I f1=0,f2=0;
   for(int j=10;j>=0;--j){f1=f1*w+trials[idx][12+j];if(j)f2=f2*w+I(trials[idx][12+j])*(2*j);}
   I yp=(rz-rate())*p1, ypp=(rz-rate())*p2+rzz*scale*sq(p1);
   check(pm(yp).b<CAP1&&pm(ypp).b<CAP2);
   double e1=pm(yp-f1).b,e2=pm(ypp-f2).b;
   if(e1>amax)amax=e1,ax=w.a;
   if(e2>bmax)bmax=e2,bx=w.a;
   if(local)near=max(near,e2);else far=max(far,e2);
 }
};
int main(int argc,char**argv){
 check(argc==5&&std::atoi(argv[1])==RANGE&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 idx=std::atoi(argv[2]);int m=std::atoi(argv[3]),n=std::atoi(argv[4]);
 check(idx>=0&&idx<rows&&n>=1&&n<=1024&&!(n&(n-1)));
 Inv inv(I(ORIGIN+(idx+.5)*WIDTH),trials[idx]+1,8192);
 I wide=WIDTH/2,rad=wide/n,H;
 double e1=0,e2=0;
 for(int i=0;i<n;++i){
    Band test((2*i+1-n)*rad,rad,wide,inv,m);
    I h=test.H/test.scale;H=i?hull(H,h):h;
    e1=max(e1,test.amax);e2=max(e2,test.bmax);
 }
 const double *t=info[idx];
 std::printf("profile %d %a %a %a %a %a %a\n",idx,inv.e1,inv.e2,H.a,H.b,e1,e2);
 check(inv.e1>0&&inv.e1<=t[0]&&inv.e2>0&&inv.e2<=t[1]&&H.a>=t[2]&&H.b<=t[3]&&e1>0&&e1<=t[4]&&e2>0&&e2<=t[5]);
 I k=inv.k+pm(wide);
 std::printf("slab %d %a %a\nCPU seconds %.4f\n",idx,k.a,k.b,double(std::clock())/CLOCKS_PER_SEC);
}
