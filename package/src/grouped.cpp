// (N2) and part of (N3). Arguments: depth index, cells, cells, radial intervals, nodes, direction, groups.
#include <vector>
#include <array>
#include <cstdio>
#include <cmath>
#include <cfenv>
#include <cstdlib>
#include <algorithm>
#include <ctime>
constexpr int RQ=262144, RX=524288, MAXG=256;
double il[RX+1],iu[RX+1],slo[RQ+1],shi[RQ+1];
#define GROUPED
#include "orbits.h"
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
 check(argc==8&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 int id=std::atoi(argv[1]);check(id>=0&&id<3);
 Inv inv(depth(id),fits[id],8192);Poly p(inv);Tables tab(std::atoi(argv[5]));setup();
 Solve sol(p,tab,std::atoi(argv[4]),std::atoi(argv[6])!=0);
 sol.grouped(std::atoi(argv[2]),std::atoi(argv[3]),std::atoi(argv[7]));
 std::printf("CPU seconds %.4f\n",double(std::clock())/CLOCKS_PER_SEC);
}
