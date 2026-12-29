// (N8) for 6 <= x <= X on intervals of width 1/128, and for x >= X.
#include "finite.h"
int main(int argc,char**argv){
 check(argc==13&&atoi(argv[1])==RANGE&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 int l=atoi(argv[2]),h=atoi(argv[3]),n=atoi(argv[4]),m=atoi(argv[5]),B=atoi(argv[6]),D=atoi(argv[7]);
 int first=atoi(argv[8]),end=atoi(argv[9]),J=atoi(argv[10]),div=atoi(argv[11]),dt=atoi(argv[12]);
 check(l>=0&&h<rows&&l<=h&&first>=1&&end>first&&end<=70&&J>=end&&J<=80&&div>=1&&div<=5000&&dt>=1&&dt<=2000);
 Geometry g(l,h);g.sizes();double c=g.corner();
 Grid t(g);Mesh mesh(t,n,m,c);double tail=mesh.tail(end);
 Finite f(mesh,B,D);
 double qmin=1;for(auto &z:mesh.all)qmin=min(qmin,z.q.a);
 int w=128;int K=(end-first)*w;
 vector<double> cum(K),best(K,100.);
 for(int j=1;j<=J;j++){
   vector<double> bound(K),free(K,100.);
   auto record=[&](Mat M,I y,bool un){
     auto [a,b,z,d]=M.cost();double val=(a+b+z)*1.0000001+1e-10;
     I x=j/y;
     for(int i=0;i<K;i++){
        double lo=first+i*1./w,hi=first+(i+1)*1./w;
        if(un){
          if(hi<=j&&(y.a<=(I(j)/hi).a||y.a==1))free[i]=min(free[i],val);
        }else if(lo>=j&&lo<=x.b&&hi>=x.a)bound[i]=max(bound[i],val);
     }
   };
   if(j>=first){
     for(double ratio:{.5,.75,.875,.9375,.984375,1.}){
        if(j*ratio<first)continue;
        double y=max(1.,(I(1)/ratio).a);
        record(f.run(j,y,0,true,true),y,true);
     }
   }
   if(j<end){
     if((I(j)/first).b>=f.target(1).a)
       for(int i=0;i<dt;i++){
         I s(double(i)/dt,double(i+1)/dt);
         I y=f.target(s);
         if((j/y).a<=end&&(j/y).b>=first)record(f.run(j,y,s,true),y,false);
       }
     double low=max(qmin,(I(j)/end).a);
     double up=min(f.target(1).b,(I(j)/first).b);
     int count=std::max(1,int((up-low)*div)+1);
     if(up>=low)for(int i=0;i<count;i++){
        double h=i+1==count?up:low+(up-low)/(count-i);
        record(f.run(j,I(low,h),1,false),I(low,h),false);low=h;
     }
   }
   for(int i=0;i<K;i++){
     double lo=first+i*1./w,hi=first+(i+1)*1./w;
     if(hi<=j)bound[i]=free[i];
     if((I(j)/lo).b>=qmin&&!(bound[i]>0&&bound[i]<90.)){printf("Bad %d i %d x %.8g y %.8g b %.6g\n",j,i,lo,j/lo,bound[i]);check(false);}
     cum[i]=(I(cum[i])+bound[i]).b;
     if(j+1>hi)best[i]=min(best[i],(cum[i]+g.cap/(sq(I(j+1))-sq(I(hi)))).b);
   }
   printf("mode %d cpu %.2f\n",j,now());fflush(stdout);
 }
 double mx=tail;
 for(int i=0;i<K;i++)printf("bin %d %a %a\n",i,first+i*1./w,best[i]);
 for(int j=first;j<end;j++){
    auto it=best.begin()+(j-first)*w,at=std::max_element(it,it+w);
    printf("band %d peak %.7g sum %.9g\n",j,j+(at-it)/double(w),*at);
    mx=max(mx,*at);
 }
 printf("total %.12g cpu %.3f\n",mx,now());check(mx>0&&mx<.99999);
}
