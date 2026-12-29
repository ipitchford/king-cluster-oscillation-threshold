// (N6) and (N7) on a group of slabs: the plunge is the slowest orbit, and the count of modes in the gap and at its edge.
// Range 0: the norm of M exceeds 1 and the second eigenvalue is below 1. Ranges 1 to 4: the norm is below 1.
#include <vector>
#include <memory>
constexpr int RQ=262144,RX=524288,MAXG=256;
double il[RX+1],iu[RX+1],slo[RQ+1],shi[RQ+1];
#define GROUPED
#include "geometry.h"
void setup(){
 int p=0;
 for(int j=0;j<=RQ;++j){
   I s=sin0(pi*(.5*j/RQ));slo[j]=max(0.,s.a);shi[j]=min(1.,s.b);
   while(p<=RX&&double(p)/RX<=sq(s).b){
     il[p]=max(0.,double(j-1)/RQ);
     iu[p]=min(1.,double(j+1)/RQ);
     ++p;
   }
   if(j)check(sq(s).a>sq(I(shi[j-1])).b);
 }
 check(p==RX+1);
}
int main(int argc,char**argv){
 check(argc==8&&atoi(argv[1])==RANGE&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 int l=atoi(argv[2]),r=atoi(argv[3]),n=atoi(argv[4]),ns=atoi(argv[5]),m=atoi(argv[6]);
 Geometry g(l,r);Tables tab(atoi(argv[7]));setup();
 // The scalar factor at c/S = i/(8*RATIO), with its depth, H and dilation kept together on each slab.
 for(int j=l;j<=r;j++){
    double s=Geometry::scale(j,(l+r)/2);
    I h=I(info[j][2],info[j][3])/s,k=Geometry::depth(j);
    I Z=7.5*(s*Geometry::dilation(j))*h*root(h)*g.p.M/series(k),D=4*k*h;
    for(int i=0;i<=RATIO*TABLE/16;i++){
       I a=Z*exp0(D*(double(i)/RATIO/8));
       table[i]=j==l?a:hull(a,table[i]);
    }
 }
 auto test=[&](bool up){auto s=std::make_unique<Solve>(g.p,tab,m,up);s->grouped(n,ns,128);return s;};
 auto upper=test(true);
 if(RANGE==0){
    auto lower=test(false);
    double a=lower->rayleigh,b=(I(upper->square)-sq(I(a))).b;
    printf("exact first %a second %a\n",a,b);
    check(a>1&&b<1);
 }else{
    printf("exact norm %a\n",upper->schur);
    check(upper->schur<1);
 }
 printf("CPU seconds %.4f\n",now());
}
