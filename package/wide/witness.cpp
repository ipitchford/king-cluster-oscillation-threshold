// (N9) An orbit on the energy cutoff that is slower than the plunge. Arguments: 5, depth, points per unit of x, intervals
// of the angle, turning point a in units of 1/4096, minus the binary logarithm of the half-width in depth, stride.
#include "interval.h"
#include <vector>
#include <ctime>
struct Node{I z,Y,hp;};
struct Pair{double x,y;};
I cosine(I x){
 // |x| <= pi/2
 check(pm(x).b<1.58);
 I v(0,1);
 for(int i=12;i>=1;--i)v=1-sq(x)*v/((2*i)*(2*i-1));
 return v;
}
int main(int argc,char**argv){
 check(argc==8&&std::atoi(argv[1])==RANGE&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 double k=std::atof(argv[2]);
 int m=std::atoi(argv[3]),n=std::atoi(argv[4]),ia=std::atoi(argv[5]),bits=std::atoi(argv[6]),stride=std::atoi(argv[7]);
 check(k>=5&&k<=12&&m>=256&&m<=65536&&!(m&(m-1))&&n>=64&&n<=4194304&&!(n&(n-1)));
 check(ia>0&&ia<2048&&bits>=12&&bits<=50&&stride>=1&&stride<=16);
 coeff[0]=1;for(int j=1;j<=DEGREE;++j)coeff[j]=coeff[j-1]/(j+2.5);
 double h=1./m,eps=std::ldexp(1.,-bits);
 Density dot(k),all(I(k-eps,k+eps));
 std::vector<Node> nodes;
 W w{0,1},anchor=w;I err=0;
 int left=-1,right=-1;
 for(int i=0;i<6000000;i++){
   double x=i*h;
   I z=sq(I(x)),yc=i==0?I(1):w.w/x,Y=yc+pm(err),hp=(Y+w.v+pm(err))/2;
   nodes.push_back({z,Y,hp});
   if(hp.a>0)left=i;
   if(hp.b<0&&right<0)right=i;
   if(Y.b<0)break;
   // The change with depth, by the energy argument; F decreases outwards.
   I F,G,J;all.eval(intersect(Y,I(-32,1)),F,G,J);
   err=err+eps*h*(I(x)+h/2)*F;
   // Every point is computed by one Taylor step from the last anchor, which limits the growth of rounding.
   int rem=i%stride;
   if(rem==0)anchor=w;
   w=anchor;
   step((i-rem)*h,(rem+1)*h,w,dot);
 }
 check(nodes.back().Y.b<0&&left>0&&right>left);
 Node l=nodes[left],r=nodes[right];
 I H=l.z*l.Y+I(0,(l.hp*(r.z-l.z)).b);
 check(H.a>0);
 // P' at the points v=2t-1 of the grid. P' increases.
 std::vector<Pair> lowers,uppers;
 auto curvature=[&](Node p){
    I F,G,J;all.eval(intersect(p.Y,I(-32,1)),F,G,J);
    return (F+2*(p.Y-p.hp)/p.z)/4;
 };
 I qc=hull(curvature(l),curvature(r));
 for(auto &p:nodes){
    if(p.hp.a<=0&&p.hp.b>=0)continue;
    I v=positive(1-p.z*p.Y/H),u=root(v),g=4*H*u/(p.hp.a>0?p.hp:-p.hp);
    if(v.b<.001&&p.z.a>1){
       I q=hull(qc,curvature(p));
       g=intersect(g,4*root(H*q/2)/q);
    }
    I x=p.hp.a>0?-u:u;
    lowers.push_back({x.b,g.a});uppers.push_back({x.a,g.b});
 }
 auto prepare=[](std::vector<Pair>&v,bool lower){
    std::sort(v.begin(),v.end(),[](Pair a,Pair b){return a.x<b.x;});
    if(lower){for(size_t i=1;i<v.size();i++)v[i].y=max(v[i].y,v[i-1].y);}
    else for(size_t i=v.size()-1;i>0;--i)v[i-1].y=min(v[i-1].y,v[i].y);
 };
 prepare(lowers,true);prepare(uppers,false);
 auto value=[&](I t){
    auto u=std::upper_bound(lowers.begin(),lowers.end(),t.a,[](double a,Pair b){return a<b.x;});
    auto v=std::lower_bound(uppers.begin(),uppers.end(),t.b,[](Pair a,double b){return a.x<b;});
    check(v!=uppers.end());
    return I(u==lowers.begin()?(4*H).a:(u-1)->y,v->y);
 };
 auto mean=[&](double a){
    I sum=0,last=0;
    for(int i=0;i<=n;i++){
        I angle=I(3.141592653589792,3.141592653589794)*(double(min(i,n-i))/n);
        I g=value(intersect((i<=n/2?-1:1)*cosine(angle)*(1-2*a),I(-1,1)));
        if(i)sum=sum+I(last.a,g.b);
        last=g;
    }
    return sum/n;
 };
 I ratio=mean(ia/4096.)/mean(0);
 std::printf("points %zu H=[%.10g,%.10g] left %d right %d\n",nodes.size(),H.a,H.b,left,right);
 std::printf("exact depth %a %a a %a ratio %a %a\n",k-eps,k+eps,ia/4096.,ratio.a,ratio.b);
 std::printf("CPU seconds %.4f\n",double(std::clock())/CLOCKS_PER_SEC);
 check(ratio.a>1);
}
