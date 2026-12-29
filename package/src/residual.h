// Member functions of Solve: the squared norm of (M-1)g for a trial field g.
 double lower[MAXM]={},upper[MAXM]={},wlo[MAXM]={},whi[MAXM]={};
 void residual(I f,I d,I a,I b,I common,I*kl,I*kr,I chord,I avg){
   double ll[MAXQ+1],lu[MAXQ+1],rl[MAXQ+1],ru[MAXQ+1];
   for(int j=0;j<=q;++j){
      I x=(kl[j]+chord)/p.M,y=(kr[j]+chord)/p.M;
      ll[j]=x.a;lu[j]=x.b;rl[j]=y.a;ru[j]=y.b;
      check(x.a>=-1&&x.b<=3&&y.a>=-1&&y.b<=3);
   }
   double f0=f.a*.5,f1=f.b*.5;
   double lowd[2]={d.b,d.a}, highd[2]={d.a,d.b};
   double ia[2],ib[2],mina[2],maxa[2];
   for(int h=0;h<2;++h){
      ia[h]=lowd[h]>=1?0:(I(1)/(1-I(lowd[h]))).a;
      ib[h]=highd[h]>=1?0:(I(1)/(1-I(highd[h]))).b;
      maxa[h]=(I(lowd[h])*f1).b;mina[h]=(I(highd[h])*f0).a;
   }
   double L[MAXM],R[MAXM],l[MAXM],u[MAXM];
   int first=0,last=m;
   while(first<last&&bins[first].b<=a.a)++first;
   while(last>first&&bins[last-1].a>=b.b)--last;
   if(first==last)return;
   for(int i=first;i<last;++i){
      const auto &bin=bins[i];double x=bin.a,y=bin.b;
      int a1=x>=f1,b1=y>=f0;
      double xl=std::max(0.,(x-maxa[a1])*ia[a1]-1.e-12);
      double xu=ib[b1]==0?1:std::min(1.,(y-mina[b1])*ib[b1]+1.e-12);
      int lidx=std::min(RX,(int)(RX*xl)),uidx=std::max(0,std::min(RX,1+(int)(RX*xu)));
      double A=il[lidx],B=iu[uidx];
      L[i]=sineBound(ll,lu,A,B,q,true);
      R[i]=sineBound(rl,ru,1.-B,1.-A,q,true);
      bool yes=x>=a.b&&y<=b.a;
      l[i]=yes?sineBound(ll,lu,A,B,q,false):0.;
      u[i]=yes?sineBound(rl,ru,1.-B,1.-A,q,false):0.;
   }
   I mass=positive(positive(avg)*sq(common));
   double left=0,right=0;
   for(int i=first;i<last;++i){
      upper[i]+=mass.b*R[i]*right;
      lower[i]+=mass.a*u[i]*left;
      right+=L[i]*whi[i];
      left+=l[i]*wlo[i];
   }
   left=right=0;
   for(int i=last-1;i>=first;--i){
      right+=R[i]*whi[i];left+=u[i]*wlo[i];
      if(i){
        upper[i]+=mass.b*L[i]*right;
        lower[i]+=mass.a*l[i]*left;
      }else{
        double v0=(1/root(root((I(p.g0.a)-p.p.e1)*.5))).b;
        upper[0]+=(sq(common)*root(avg)).b*v0*L[0]*right;
      }
   }
 }
 void residualRun(int n,int ns,const Trial &t){
    check(n>=4&&n<=8192&&ns>=4&&ns<=8192&&n*ns<10000000);
    for(int i=0;i<m;++i){
        I mass=0;
        auto cut=[&](int j){return bins[i].a+(I(bins[i].b)-bins[i].a)*j/16;};
        for(int j=0;j<16;++j){
           I l=cut(j),r=cut(j+1);
           mass=mass+positive(r-l)*t.weight(limit01(hull(l,r)));
        }
        check(mass.a>=0&&mass.b<1.e6);
        wlo[i]=mass.a;whi[i]=mass.b;
    }
    for(int i=0;i<n;++i)for(int j=0;j<ns;++j)cell(I(double(i)/n,double(i+1)/n),I(double(j)/ns,double(j+1)/ns));
    I sum=0;
    for(int i=0;i<m;++i){
       check(std::isfinite(lower[i])&&std::isfinite(upper[i]));
       I field=positive(I(lower[i],upper[i])*I(.9999999,1.0000001)+I(-1e-100,1e-100));
       I y(bins[i].a,bins[i].b),W=t.weight(y),V=t.v2inv(y,p);
       I s=i?sq(bins[i].norm)*sq(field-W*V):sq(field+root(positive(bins[i].b*sq(W)*V)));
       sum=sum+s;
    }
    I r2=sum/t.norm;
    std::printf("Residual at one n=%d ns=%d m=%d q=%d squared<=%.12g norm<=%.12g\n",n,ns,m,q,r2.b,root(positive(r2)).b);
    std::printf("exact residual2 %a\n",r2.b);
 }
