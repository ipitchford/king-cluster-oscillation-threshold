// (N8) for 1 <= x <= 6: every interval of x, all harmonics in one test.
#include "finite.h"
void merge(Mat &a,const Mat&b){
   a.loss+=b.loss;
   for(int i=0;i<a.b*a.b;i++){
      a.C[i]+=b.C[i];a.E[i]+=b.E[i];a.R[i]+=b.R[i];
   }
}
struct Job{
 int n; I x,top;
 bool on;
 Mat A;
 Job(int n,I x,I top,bool on,int b):n(n),x(x),top(top),on(on),A(b){}
};
int main(int argc,char**argv){
 check(argc==13&&atoi(argv[1])==RANGE&&std::fegetround()==FE_TONEAREST&&lo(0)<0&&hi(0)>0);
 int l=atoi(argv[2]),h=atoi(argv[3]),n=atoi(argv[4]),m=atoi(argv[5]),B=atoi(argv[6]),D=atoi(argv[7]);
 int first=atoi(argv[8]),end=atoi(argv[9]),J=atoi(argv[10]),div=atoi(argv[11]),dt=atoi(argv[12]);
 check(l>=0&&h<rows&&l<=h&&first>=1&&end>first&&end<=9&&J>=end&&J<=50&&div>=1&&div<=5000&&dt>=1&&dt<=2000);
 Geometry g(l,h);g.sizes();double c=g.corner();
 Grid t(g);Mesh mesh(t,n,m,c);
 Finite f(mesh,B,D);
 vector<Job>jobs;
 for(int j=first;j<end;j++){
   for(int i=0;i<dt;i++){
      I top(double(i)/dt,double(i+1)/dt);
      I x=j/f.target(top);
      x=intersect(x,I(j,j+1));
      jobs.emplace_back(j,x,top,true,B);
   }
   double mx=f.target(1).b;
   printf("cut %d %a %a %a\n",j,f.target(1).a,mx,(I(j)/(j+1)).a);
   check((I(j-1)/j).b<=f.target(1).a);
   // linear in inverse frequency
   double y=(I(j)/(j+1)).a;
   for(int i=0;i<div;i++){
       double z=i+1==div?mx: y+(mx-y)/(div-i);
       check(z>y);
       jobs.emplace_back(j,intersect(j/I(y,z),I(j,j+1)),I(y,z),false,B);y=z;
   }
 }
 printf("jobs %zu\n",jobs.size());
 for(int j=1;j<=J;j++){
   vector<Mat> cache;vector<I> cover;
   for(auto&v:jobs){
     if(j<=v.n){
        if(j==v.n&&v.on)merge(v.A,f.run(j,f.target(v.top),v.top,true));
        else {
           I y=j/v.x;
           if(y.b>=mesh.qfloor)merge(v.A,f.run(j,y,1,false));
        }
     }else{
        // free comparison is increasing, cache a few upper endpoints
        double z=v.n+1;
        if(j<end+2){
           int q=j==v.n+1?10:2;
           int ix=min(q,1+int((v.x.b-v.n)*q));
           z=(v.n+I(ix)/q).b;
           z=min(z,j*1.);
           check(z>=v.x.b);
        }
        size_t k=0;
        while(k<cover.size()&&cover[k].a!=z)k++;
        if(k==cover.size()){
           I u=j/I(z);
           cache.push_back(f.run(j,I(max(1.,u.a)),0,true,true));
           cover.push_back(z);
        }
        merge(v.A,cache[k]);
     }
   }
   printf("mode %d cpu %.2f\n",j,now());fflush(stdout);
 }
 double mx=0.;
 for(auto&v:jobs){
    auto [a,b,z,d]=v.A.cost();
    double tail=(g.cap/(sq(I(J+1))-sq(v.x))).b;
    double val=(a+b+z+tail)*1.0000001+1e-10;
    printf("band %d x %.8g %.8g %c %.6g %.6g mid %.6g resid %.6g rest %.6g Bessel %.6g sum %.8g\n",v.n,v.x.a,v.x.b,v.on?'s':'y',v.top.a,v.top.b,a,b,z,tail,val);
    printf("exact %d %c %a %a %a %a %a\n",v.n,v.on?'s':'y',v.x.a,v.x.b,v.top.a,v.top.b,val);
    mx=max(mx,val);
 }
 printf("total %.12g cpu %.3f\n",mx,now());check(mx>0&&mx<.99999);
}
