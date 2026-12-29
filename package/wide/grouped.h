// Member functions of Solve: bounds for M by a matrix on groups of radial intervals.
 int ng=0,bs=0;
 double mat[MAXG][MAXG]={},norm[MAXG]={};
 // Work on [0,1] fractions. Use explicit padding for monotone nonnegative linear interpolation.
 static inline double lerp(const double*u,double t,int q){
   double y=t*q;int i=std::min(q-1,(int)y);
   double a=y-i;return u[i]*(1-a)+u[i+1]*a;
 }
 static inline double sineBound(const double *l,const double *u,double loE,double hiE,int q,bool up){
   double a=std::max(0.,lerp(l,loE,q)-1.e-11),b=std::min(1.,lerp(u,hiE,q)+1.e-11);
   if(up){
     if(a<=.5&&b>=.5)return 1.;
     double z=b<.5?b:1-a;
     return shi[std::min(RQ,1+(int)((2*RQ)*z))];
   }
   double z=std::min(a,1-b);
   return slo[std::max(0,(int)((2*RQ)*z)-1)];
 }
 void group(I r,I s,I d,I f,I a,I b,I common,I*kl,I*kr,I chord){
   bool up=upper;
   double ll[MAXQ+1],lu[MAXQ+1],rl[MAXQ+1],ru[MAXQ+1];
   for(int j=0;j<=q;++j){
      I x=(kl[j]+chord)/p.M,y=(kr[j]+chord)/p.M;
      ll[j]=x.a;lu[j]=x.b;rl[j]=y.a;ru[j]=y.b;
      check(x.a>=-1&&x.b<=3&&y.a>=-1&&y.b<=3);
   }
   // x=(t-d*f/2)/(1-d) monotone in f. For fixed f derivative sign is sign(t-f/2).
   double f0=f.a*.5,f1=f.b*.5;
   double lowd[2]={d.b,d.a}, highd[2]={d.a,d.b};
   double ia[2],ib[2],mina[2],maxa[2];
   for(int h=0;h<2;++h){
      ia[h]=lowd[h]>=1?0:(I(1)/(1-I(lowd[h]))).a;
      ib[h]=highd[h]>=1?0:(I(1)/(1-I(highd[h]))).b;
      maxa[h]=(I(lowd[h])*f1).b;mina[h]=(I(highd[h])*f0).a;
   }
   double L[MAXG],R[MAXG],diag[MAXG];double centralLeft=1,centralRight=1;
   I avg=(I(r.a)+r.b)*(I(s.a)+s.b)/4;
   double v0=(1/root(root((I(p.g0.a)-p.p.e1)*.5))).b;
   I v=positive(positive(avg)*sq(common));
   int first=0,last=ng;
   while(first<last&&bins[first*bs+bs-1].b<=a.a)++first;
   while(last>first&&bins[(last-1)*bs].a>=b.b)--last;
   for(int j=first;j<last;++j){
      double sl=0,sr=0,dd=0;
      for(int i=j*bs;i<(j+1)*bs;++i){
         auto &bin=bins[i];double x=bin.a,y=bin.b;
         if(y<=a.a||x>=b.b)continue;
         if(!up&&(i==0||x<a.b||y>b.a))continue;
         int a1=x>=f1,b1=y>=f0;
         double xl=std::max(0.,(x-maxa[a1])*ia[a1]-1.e-12);
         double xu=ib[b1]==0?1:std::min(1.,(y-mina[b1])*ib[b1]+1.e-12);
         int lidx=std::min(RX,(int)(RX*xl)),uidx=std::max(0,std::min(RX,1+(int)(RX*xu)));
         double A=il[lidx],B=iu[uidx];
         double x1=sineBound(ll,lu,A,B,q,up);
         double x2=sineBound(rl,ru,1.-B,1.-A,q,up);
         if(up){
            if(!i){centralLeft=x1;centralRight=x2;}
            double h=bin.norm.b;
            sl+=(x1*h)*(x1*h);sr+=(x2*h)*(x2*h);
         }else{
            double h=bin.norm.a;
            double a1=x1*h*h,a2=x2*h*h;
            dd+=(2*sl+a1)*a2;sl+=a1;sr+=a2;
         }
      }
      if(up){
        // first bin handled separately below when it intersects an orbit
        L[j]=std::sqrt(sl); R[j]=std::sqrt(sr);
        diag[j]=L[j]*R[j];
      }else{
        L[j]=sl/norm[j];R[j]=sr/norm[j];diag[j]=dd/(norm[j]*norm[j]);
      }
   }
   if(up&&a.a<bins[0].b){
      // Integrate the constant upper bound for rs times the central squared norm.
      // Rewrite a single factor as sqrt(rs)*v. Cross terms need a Cauchy bound in r,s.
      L[0]=std::sqrt(L[0]*L[0]+centralLeft*centralLeft*v0*v0/avg.a);
      R[0]=std::sqrt(R[0]*R[0]+centralRight*centralRight*v0*v0/avg.a);
      diag[0]=L[0]*R[0];
   }
   double mass=up?v.b:std::max(0.,v.a);
   for(int i=first;i<last;++i){
      mat[i][i]+=mass*diag[i];double z=mass*L[i];
      for(int j=i+1;j<last;++j)mat[i][j]+=z*R[j];
   }
 }
 double schur=0,rayleigh=0,square=0;
 void grouped(int n,int ns,int groups){
    check(n>=4&&n<=8192&&ns>=4&&ns<=8192&&n*ns<10000000&&groups>1&&groups<=MAXG&&m%groups==0);
    ng=groups;bs=m/ng;check(bs>=2);
    for(int j=0;j<ng;++j){
      I h=0;for(int i=j*bs;i<(j+1)*bs;++i)if(i)h=h+sq(bins[i].norm);
      norm[j]=root(h).b;check(norm[j]>1.e-10&&norm[j]<1.e8);
    }
    for(int i=0;i<n;++i)for(int j=0;j<ns;++j)cell(I(double(i)/n,double(i+1)/n),I(double(j)/ns,double(j+1)/ns));
    double v[MAXG]={},w[MAXG]={};
    for(int i=0;i<ng;++i)v[i]=1.;
    for(int l=0;l<14;++l){
      for(int i=0;i<ng;++i){
        w[i]=0;
        for(int j=0;j<ng;++j)w[i]+=mat[std::min(i,j)][std::max(i,j)]*v[j];
      }
      for(int i=0;i<ng;++i)v[i]=max(1.e-12,w[i]);
    }
    I sv=0,nv=0,hs=0;double mx=0;
    for(int i=0;i<ng;++i){
      I z=0;
      for(int j=0;j<ng;++j){
        double t=mat[std::min(i,j)][std::max(i,j)];check(t>=0&&std::isfinite(t));
        I u=positive(I(t)*I(.99999990,1.00000010)+I(-1.e-100,1.e-100));
        z=z+v[j]*u;hs=hs+sq(u);
      }
      check(v[i]>0&&std::isfinite(v[i]));
      mx=max(mx,(z/v[i]).b);nv=nv+sq(I(v[i]));sv=sv+v[i]*z;
    }
    std::printf("n=%d ns=%d m=%d q=%d groups=%d gapmin %.9g %s Schur %.10g Rayleigh %.10g HS2 %.10g\n",n,ns,m,q,ng,worst,upper?"upper":"lower",mx,(sv/nv).a,hs.b);
    schur=mx;rayleigh=(sv/nv).a;square=hs.b;check(worst>0);
    std::printf("exact deficit %a Schur %a Rayleigh %a HS2 %a\n",worst,schur,rayleigh,square);
 }
