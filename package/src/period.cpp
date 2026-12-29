// (N1): the two curvature tests on every box of depth and radius.
#include "interval.h"
struct Stats{
 double margin=10, outer=10, zmin=100,zmax=0,rmax=0,err=0; long cells=0;
};
bool attempt(int n,int i,int m,Stats &st,bool verbose){
 double k=1.5+(i+.5)/n,h=1./m;
 I eps=.5/n;
 Density dot(k),all(I(k-eps.b,k+eps.b));
 W w{0,1};
 I Dc,Ec,cs,hs,cc;
 I moment1(0),moment2(0);
 bool crossed=false, hasC=false,started=false;
 I err=0;
 for(int l=0;l<9*m;l++){
    double x=l*h, b=x+h;
    I X(x,b),Z=sq(X);
    W next=w;step(x,h,next,dot);
    I y0=x==0?I(1):w.w/x,y1=next.w/b;
    I yr=hull(y0,y1);
    // Bound variation at fixed x using oscillator energy, |partial_k F|<=F<=1.
    I incr=(I(b)*b-I(x)*x)/2;
    I y=intersect(yr+pm(err+eps*incr),I(-32,1));
    I F,G,J;all.eval(y,F,G,J);
    err=err+eps*incr*I(0,F.b);
    I v=hull(w.v,next.v)+pm(err);
    // A=integral_0^1 F(Y(z*t^2)) t^2 dt, z=x^2
    I A=hull(F/3,I(1)/3);
    if(l>0)A=intersect(A,(y-v)/Z);
    I d=G*A/2;
    I e,D,E;
    // enclose -A' and A'' by monotone endpoint comparisons and running moments
    if(l==0){Dc=all.k+2.5*all.m;Dc=Dc/30;Ec=((all.k*(all.k+2.5*all.m)+3.75*all.m)/36+(all.k+2.5*all.m)*Dc/2)/7;}
    I b5=sq(sq(I(b)))*b,x5=sq(sq(I(x)))*x;
    I b7=b5*b*b,x7=x5*x*x;
    moment1=moment1+(b5-x5)*d/5;
    D=intersect(hull(d/5,Dc),l==0?hull(d/5,Dc):I((moment1/b5).a, min(Dc.b,(moment1/x5).b)));
    if(l>0) D=intersect(D,(3*A-F)/(2*Z));
    e=J*sq(A)/4+G*D/2;
    moment2=moment2+(b7-x7)*e/7;
    E=intersect(hull(e/7,Ec),l==0?hull(e/7,Ec):I((moment2/b7).a, min(Ec.b,(moment2/x7).b)));
    if(l>0) E=intersect(E,(5*D-d)/(2*Z));
    I q=(A+F)/4,dq=(D+d)/4,ddq=(E+e)/4;
    I hp=(y+v)/2;
    if(hp.a<=0 && !crossed){
        if(hp.b>=0){
           // h'=0 may occur anywhere in cell
           I c=dq/(3*sq(q)),H=Z*y;
           if(!hasC)cs=Z,hs=H,cc=c,hasC=true;
           else cs=hull(cs,Z),hs=hull(hs,H),cc=hull(cc,c);
        }else{
           check(hasC);crossed=true;
           st.zmin=min(st.zmin,cs.a);st.zmax=max(st.zmax,cs.b);
        }
    }
    I margin=5*sq(dq)-3*q*ddq;
    if(!started&&margin.a>0.02*sq(dq).b){
       st.margin=min(st.margin,(margin/sq(dq)).a);
    }else{
       if(!crossed||hp.b>=0){if(verbose)std::printf("Schaaf failed k=%.9f x=%g y=%g q=%.7g,%.7g d=%.7g,%.7g E=%.7g,%.7g\n",k,x,y.a,q.a,q.b,dq.a,dq.b,ddq.a,ddq.b);return false;}
       started=true;
       I np=(sq(hp)-2*(hs-Z*y)*q)/(-hp*sq(hp));
       if(!(np.a>cc.b)){
          if(verbose)std::printf("outer failed k=%.9f x=%g y=%g np=%.8g,%.8g cc=%.8g,%.8g err=%.7g H=%.8g,%.8g\n",k,x,y.a,np.a,np.b,cc.a,cc.b,err.b,hs.a,hs.b);
          return false;
       }
       st.outer=min(st.outer,(np/cc-1).a);
    }
    st.cells++;
    if(y.b<0){
      check(crossed);st.rmax=max(st.rmax,b);st.err=max(st.err,err.b);
      return true;
    }
    w=next;
 }
 if(verbose)std::printf("surface failed k=%.8g\n",k);
 return false;
}
int main(int argc,char**argv){
 check(std::fegetround()==FE_TONEAREST && lo(0)<0 && hi(0)>0 && hi(-1)>-1 && lo(1)<1);
 check(argc==3||argc==4);
 int n=std::atoi(argv[1]),m=std::atoi(argv[2]),stride=argc==4?std::atoi(argv[3]):1;
 check(n>0&&n<=65536&&m>0&&m<=65536&&!(n&(n-1))&&!(m&(m-1))&&stride>0);
 coeff[0]=1;for(int i=1;i<=24;++i)coeff[i]=coeff[i-1]/(i+2.5);
 Stats st;
 for(int i=0;i<n;i+=stride){if(!attempt(n,i,m,st,true))return 1;}
 std::printf("%s n=%d m=%d stride=%d boxes=%ld margin>=%.8g outer>=%.8g core=[%.9g,%.9g] R<=%.8g parameter_err<=%.8g\n",stride==1?"COVER":"SAMPLE",n,m,stride,st.cells,st.margin,st.outer,st.zmin,st.zmax,st.rmax,st.err);
 std::printf("exact margin %a outer %a\n",st.margin,st.outer);
 return 0;
}
