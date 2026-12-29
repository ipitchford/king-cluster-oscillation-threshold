// Bounds for one harmonic on all orbits: matched, missed or without subtraction.
#pragma once
#include "radial.h"
struct Finite {
 Mesh &m;const Geometry &g;
 Radial r;Angles T;
 vector<Span> spans;
 vector<double> inner,near; vector<Array> arr; int index=0;
 Finite(Mesh&m,int b,int d):m(m),g(m.r.g),r(b,d,g){
    spans.reserve(m.n*m.m);
    for(int i=0;i<m.n;i++){
       I br=0;
       for(int j=m.m-1;j>=0;j--){
          auto &z=m.at(i,j);

          near.push_back(br.a);
          br=br+I(z.dq)*(I(m.u(j).b)-m.u(j).a);
       }
       for(int j=0;j<m.m;j++){
          Orbit o(m.r,m.s(i),m.u(j));Phase p(T,o);
          spans.emplace_back(r,p,m.s(i).b);
          inner.push_back(inside(o));
       }
    }
    printf("spans total CPU %.3f\n",now());fflush(stdout);
 }
 double inside(const Orbit&o)const{
    if(o.a.a>=r.t[1])return 0;
    if(o.h.a<=0)return -1;
    I lo=g.g(o.a)/root(1+o.f*(I(g.p.g1.b)+g.e2)/2);
    I ratio=g.g(I(0,r.t[1]))/lo;
    I q=o.mean();if(q.a>0)ratio=I(0,min(ratio.b,(g.g(I(0,r.t[1]))/(q*g.M)).b));
    I v=g.g(I(0,r.t[1])),p=g.g(0);
    return (sq(pi*ratio)/o.h*v*root(I(r.t[1])/p)/p).b;
 }
 // y = j/x. parameterize by s0 if on cutoff
 I target(I s0){
    I L=limit01(1-sq(s0)),J=0,c=1;
    I v=1;J=0;c=1;
    for(int i=2;i<=10;i+=2){v=v*sq(L);c=c*(i-1)/i;J=J+c*g.inv.p[i]*(1-v);}
    return limit01(1-(J+pm(g.e2*sq(s0)*.5))/g.M);
 }
 // bound integral du L/(1-(Q/y)^2) on missed part, after removing ds.
 double miss(int i,int j,I y,I s0,double extra){
    auto z=m.at(i,j);I s=m.s(i),u=m.u(j);
    I L=limit01(1-sq(s)),du=I(u.b)-u.a;
    I fac=sq(y.b)/(y.b+I(z.q.a));
    // y^2/(y+q) increasing y
    I k=I(.5)*(sq(I(s.a))+sq(I(s0.b)));
    I t=max(0.,(.5*(sq(I(s.a))-sq(I(s0.b)))).a);
    I gap=m.c*t*pos(1-k)+extra;
    I br=I(near[i*m.m+(m.m-1-j)]);

    double b=std::numeric_limits<double>::infinity();
    if(z.q.b<y.a){b=(fac*du*L/(I(y.a)-z.q.b)).b; if(y.a-z.q.b>.12)return b;}
    // increasing L and shrinking gap increase integral
    I d=gap+br*L.b;
    if(d.a>0){
       I val=fac/z.dq*logarithm(1+L.b*du*z.dq/d);
       b=min(b,val.b);
    }else{
       // y-Qtop >= (c/4)*(s-s0)^2. Integrate the log over length ds.
       I ds=I(s.b)-s.a;
       I val=fac/z.dq*(2+logarithm(1+4*L.b*du*z.dq/(m.c*sq(ds))));
       b=min(b,val.b);
    }
    return b;
 }
 Mat run(int mode,I y,I s0,bool cutoff,bool free=false){
    Mat out(r.B);
    Sines a(r,T),d(r,T);
    double strip=0,discard=0;
    if(index!=mode){
       arr.resize(m.n*m.m);
       for(int k=0;k<m.n*m.m;k++){
          I s=m.s(k/m.m);
          a.fill(spans[k],mode,s.a);
          arr[k]=a.vec(s.b);
          arr[k].loss=inner[k]<0?-1:(I(inner[k])*s.b*sq(I(mode))).b;
       }
       index=mode;
    }
    for(int i=0;i<m.n;i++){
       I s=m.s(i),L=limit01(1-sq(s)),ds=I(s.b)-s.a;
       bool hit=!free&&(!cutoff||s.a<s0.b);
       bool X=free||(cutoff&&s.b>s0.a);
       // over all active cells there is a common comparison orbit in this hull
       Array ref;
       if(!free){
          I ss=s,uu;
          if(cutoff) ss=I(min(s.a,s0.a),min(s.b,s0.b));
          double l=1,h=0;
          if(hit)for(int j=0;j<m.m;j++){
             auto z=m.at(i,j);
             if(z.q.b>=y.a&&z.q.a<=y.b){l=min(l,m.u(j).a);h=max(h,m.u(j).b);}
          }
          if(X)h=1;
          if(l>h)continue;
          uu=I(l,h);
          Orbit o(m.r,ss,uu);Phase p(T,o);
          Span sp(r,p,s.b);d.fill(sp,mode,ss.a);if(inside(o)>=0)ref=d.vec(s.b);ref.loss=(I(max(0.,inside(o)))*s.b*sq(I(mode))).b;
       }
       for(int j=0;j<m.m;j++){
          auto z=m.at(i,j);
          if(z.q.a>=y.b)continue;
          int k=i*m.m+j;
          I du=I(m.u(j).b)-m.u(j).a;
          double bx=0;
          if(X)bx=miss(i,j,y,s0,0);
          double den=0;
          if(z.q.b<y.a)den=pos((1-sq(z.q/I(y.a)))).a;
          I b=y.b*I(1.46)*mode/(1+z.q.a/I(y.b));
          double base=(ds/sq(I(mode))).b;
          double lim=(b*du*L*z.WA).b;
          double w=0;
          if(hit&&den<=0){
             strip+=base*lim;if(!X)continue;
          }
          w=base*z.W*max(bx,hit&&den>0?(du*L/den).b:0.);
          Array vec=arr[k];
          if(vec.loss<0){
             // No vector on the inner interval. The scalar bound of a mixed cell is still valid.
             discard+=hit&&den>0?min(w*z.V,base*(lim+bx*z.W*z.V)):w*z.V;
             continue;
          }
          double cost=vec.cost();
          if(!free){
             double p=vec.proj(ref);check(std::abs(p)<1e12);
             Array sub=vec;sub.combine(ref,p);
             double nc=sub.cost();
             if(nc<cost){vec=sub;cost=nc;}
          }
          double comp=w*min(cost,z.V);
          if(hit&&den>0&&comp>base*(lim+bx*z.W*z.V)){
             strip+=base*(lim+bx*z.W*z.V);continue;
          }
          if(cost>1.25*z.V){discard+=w*z.V;continue;}

          out.add(vec,w);
       }
    }
    out.loss+=strip+discard;
    return out;
 }
};
