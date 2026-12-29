// Part of (N3): the quotient <g,Mg>/<g,g> of the trial field, enclosed on both sides.
#include "orbits.h"
#include "trialfield.h"
// Affine in the two square variables and in one normalized angular cell coordinate.
// Coefficients are inclusions and may depend on those variables.
struct Aff{
 I c,x,y,z;
 Aff(double a=0):c(a){}
 Aff(I a):c(a){}
 Aff(I a,I b,I d,I e):c(a),x(b),y(d),z(e){}
 I diam()const{return pm(x)+pm(y)+pm(z);}
 I range()const{return c+diam();}
 Aff mean()const{double v=z.a*.5+z.b*.5;return {c+pm(z-v),x,y,0};}
 I average()const{
    return c+pm(x-(.5*x.a+.5*x.b))+pm(y-(.5*y.a+.5*y.b))+pm(z-(.5*z.a+.5*z.b));
 }
};
Aff operator+(Aff a,Aff b){return {a.c+b.c,a.x+b.x,a.y+b.y,a.z+b.z};}
Aff operator-(Aff a,Aff b){return {a.c-b.c,a.x-b.x,a.y-b.y,a.z-b.z};}
Aff operator*(Aff a,Aff b){
    return {a.c*b.c+a.diam()*b.diam(),a.x*b.c+a.c*b.x,a.y*b.c+a.c*b.y,a.z*b.c+a.c*b.z};
}
Aff times(Aff a,I t){return {a.c*t,a.x*t,a.y*t,a.z*t};}
Aff invA(Aff a){
    I u=1/a.c;
    return {u+positive(sq(a.diam()))*sq(u)/a.range(),-a.x*sq(u),-a.y*sq(u),-a.z*sq(u)};
}
Aff rootA(Aff a){
    I r=root(a.c),v=.5/r;
    I t=a.range();
    return {r-positive(sq(a.diam()))/(8*t*root(t)),a.x*v,a.y*v,a.z*v};
}
Aff expA(Aff a){
    auto ex=[](I x){check(x.a>=-1&&x.b<=4);I r(.95,1.25);for(int i=24;i>=1;--i)r=1+x*r/i;return r;};
    I e=ex(a.c);return {e+.5*positive(sq(a.diam()))*ex(a.range()),a.x*e,a.y*e,a.z*e};
}
Aff sinA(Aff a){
    // Taylor about pi/2 shifted middle of the constant enclosure
    double v=.5*a.c.a+.5*a.c.b;
    I s=cos0(.5*pi-v),d=sin0(.5*pi-v);
    I err=pm(.5*sq(a.range()-v));
    return {s+(a.c-v)*d+err,a.x*d,a.y*d,a.z*d};
}
struct Scalar{
 const Poly&p;const Trial&t;int q;
 vector<Aff> sineA,wA,kA,yA,partial;
 Aff eta=Aff(0,0,0,1);
 Scalar(const Poly&p,const Trial&t,int q):p(p),t(t),q(q){
    check(q>=16&&q<=2048);
    I h=pi/(2*q);
    for(int i=0;i<q;++i){
       I a=pi*((I(i)+.5)/q-.5),s=cos0(a),w=sin0(a);
       sineA.emplace_back(s+pm((pm(s)+h)*sq(h)/2),0,0,-w*h);
       wA.emplace_back(w+pm((pm(w)+h)*sq(h)/2),0,0,s*h);
    }
    kA.resize(q);yA.resize(q);partial.resize(q);
 }
 Aff g(Aff w)const{
    Aff a=p.p.p[10];
    for(int i=9;i>=0;--i)a=a*w+p.p.p[i];
    a.c=a.c+pm(p.p.e1);
    return a;
 }
 Aff pair(Aff w,Aff y)const{
    Aff v=p.p.p[10],u=0;
    for(int i=9;i>=0;--i){u=u*y+v;v=v*w+p.p.p[i];}
    u.c=u.c+pm(p.p.e2/2);
    return u;
 }
 Aff slope(Aff a,Aff b)const{
    Aff v=p.agg[11],l=0;
    for(int i=10;i>=0;--i){l=l*b+v;v=v*a+p.agg[i];}
    l=times(l,2);l.c=l.c+pm(p.p.e1);return l;
 }
 Aff second(Aff a,Aff b,Aff y)const{
    Aff v=p.agg[11],l=0,u=0;
    for(int i=10;i>=0;--i){u=u*y+l;l=l*b+v;v=v*a+p.agg[i];}
    u=times(u,4);u.c=u.c+pm(p.p.e2/2);return u;
 }
 Aff W(Aff y)const{
    Aff u=times(1-y,.5),r=u*invA(1+times(1+y,I(t.b)/2));
    Aff x=times(r,2)-1,v=t.c[t.n-1];
    for(int i=t.n-2;i>=0;--i)v=v*x+t.c[i];
    v=v*r;
    return t.a==1?v:v*u;
 }
 // integrate K from -1 to the variable normalized angle, or the reverse
 Aff part(Aff K,bool reverse)const{
    Aff v=K.mean()*(reverse?1-eta:1+eta);
    v.c=v.c+K.z*(reverse?I(0,.5):I(-.5,0));
    return times(v,.5);
 }
 I cell(Aff r,Aff s){
    Aff d=r*r,f=s*s,z=1-f,h=1-d,c=d*z;
    Aff a=d*f-1,b=1-d*(2-f);
    Aff L=invA(slope(a,b));
    Aff Fa=1+c*second(a,b,a)*L,Fb=1+c*second(a,b,b)*L;
    Aff deficit=0,total=0;
    for(int j=0;j<q;++j){
       Aff w=wA[j],y=w-d*(w+z);
       Aff J=second(a,b,y)*L;
       Aff B=invA(rootA(1+c*J));
       Aff G=g(y),K=times(G*B,pi/(p.M*q));
       kA[j]=K;
       yA[j]=y;
       partial[j]=total+part(K,false);
       total=total+K.mean();
       deficit=deficit+((w+z)*pair(w,y)+z*G*J*B*B*invA(1+B)).mean();
    }
    // (1-Q) pi/d
    deficit=times(deficit,pi/(p.M*q));
    Aff x=d*deficit;
    Aff den;
    if(pm(x.range()).b<.7){
       Aff x2=x*x;
       Aff sc=1-times(x2,1/I(6))*(1-times(x2,1/I(20))*(1-times(x2,1/I(42))*(1-times(x2,I(0,(1/I(72)).b)))));
       den=invA(deficit*sc);
    }else{
       den=d*invA(sinA(x));
    }
    Aff factor=times(r*s*expA(times(c*L,4*p.p.k*p.p.H))*Fa*Fb*h*L*den,2*p.U);
    Aff suffix=0,running=0,acc=0;
    for(int j=q-1;j>=0;--j){
       Aff gamma=suffix+part(kA[j],true);suffix=suffix+kA[j].mean();
       Aff weight=times(h*sineA[j]*W(yA[j]),pi/(2*q));
       Aff l=weight*sinA(partial[j]),r=weight*sinA(gamma);
       Aff lc=l.mean(),rc=r.mean();
       acc=acc+lc*times(running,2)+(lc+pm(l.z))*(rc+pm(r.z));
       running=running+rc;
    }
    return (factor*acc).average();
 }
 void run(int n,int ns){
    check(n>=8&&n<=4096&&ns>=8&&ns<=4096);
    I v=0;
    for(int i=0;i<n;++i){
       Aff r((I(i)+.5)/n,I(.5)/n,0,0);
       for(int j=0;j<ns;++j){
          Aff s((I(j)+.5)/ns,0,I(.5)/ns,0);
          v=v+cell(r,s);
       }
    }
    I ans=v/(t.norm*n*ns);
    std::printf("scalar n=%d ns=%d q=%d R=[%.12g,%.12g] CPU %.5g\n",n,ns,q,ans.a,ans.b,double(std::clock())/CLOCKS_PER_SEC);
    std::printf("exact quotient %a %a\n",ans.a,ans.b);
 }
};
int main(int argc,char**argv){
 check(argc==5&&std::fegetround()==FE_TONEAREST);
 int id=std::atoi(argv[1]);check(id==1||id==2);
 Inv inv(depth(id),fits[id],16384);Poly p(inv);Trial t(id,p);
 Scalar test(p,t,std::atoi(argv[4]));
 test.run(std::atoi(argv[2]),std::atoi(argv[3]));
}
