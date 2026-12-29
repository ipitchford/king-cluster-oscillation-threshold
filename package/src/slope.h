// Member functions of Solve: the derivative in depth and the majorant of M+2 dM/dk.
 Result other{m,true};
 vector<I> vs;
 I dm,rateH=I(.1638,.165), rateB=I(.3918,.392),rate=I(trials[idx][0]);
 I xx[11],dx[12],ep,ed;
 I xeval(I a)const{I v=xx[10];for(int j=9;j>=0;--j)v=v*a+xx[j];return v;}
 I xpair(I a,I b)const{I v=xx[10],l=0;for(int j=9;j>=0;--j){l=l*b+v;v=v*a+xx[j];}return l;}
 I xmean(I a,I b)const{I v=dx[11],l=0;for(int j=10;j>=0;--j){l=l*b+v;v=v*a+dx[j];}return 2*l+ep;}
 I xdiv(I a,I b,I t)const{I v=dx[11],l=0,r=0;for(int j=10;j>=0;--j){r=r*t+l;l=l*b+v;v=v*a+dx[j];}return 4*r+ed/2;}
 void initjet(int scale){
   check(scale>0&&scale<1000);
   ep=pm(verified1);ed=pm(verified2);
   const double *fit=trials[idx]+12;
   I mf=1;dm=0;
   for(int i=0;i<=10;++i){
     xx[i]=fit[i];dx[i+1]=xx[i]/(2*i+2);
     if(i%2==0){if(i)mf=mf*(i-1)/i;dm=dm+xx[i]*mf;}
   }
   dm=(dm+ep)/p.M;
   for(auto bin:bins){
     I w=intersect(2*I(bin.a,bin.b)-1,I(-1,1));
     I g=hull(p.p.poly(w.a,0),p.p.poly(w.b,0))+pm(p.p.e1);
     I mean=hull(p.mean(-1,w.a),p.mean(-1,w.b))+pm(p.p.e1);
     vs.push_back(.5*(xeval(w)+ep)/g-.75*xmean(-1,w)/mean);
   }
   std::printf("fit scale=%d mstar/m=[%.6g,%.6g]\n",scale,dm.a,dm.b);
 }
 struct Jet{
    Solve &s;
    I A,B,L,c,h,z,D1,D2,ratio,logF;
    I step[MAXQ],pl[MAXQ+1],pr[MAXQ+1];
    Jet(Solve&s,I A,I B,I L,I c,I h,I z,I Ja,I Jb,I Fa,I Fb):s(s),A(A),B(B),L(L),c(c),h(h),z(z){
       ratio=s.xmean(A,B)/L;
       I ke=4*s.p.p.k*s.p.p.H*c/L;
       logF=1.5*s.rateH-s.rateB-s.rate/2+s.dm+
          ke*(1/s.p.p.k+s.rateH-s.rate-ratio)-ratio+
          c/L*((s.xdiv(A,B,A)-Ja*ratio)/Fa+(s.xdiv(A,B,B)-Jb*ratio)/Fb);
    }
    void point(int j,I w,I y,I,I,I){
       D1=D1+(w+z)*s.xpair(w,y);
       int n=s.q;
       I wl=2*sq(s.tab.S[j*(Tables::res/n)])-1;
       I wr=2*sq(s.tab.S[(j+1)*(Tables::res/n)])-1;
       I vv=intersect(hull(wl,wr),I(-1,1));
       // affine function of w with slope h
       I Y=intersect(-c+h*vv,I(-1,1));
       I g=hull(s.p.p.poly(Y.a,0),s.p.p.poly(Y.b,0))+pm(s.p.p.e1);
       I gs=s.xeval(Y)+s.ep;
       I l,J;s.p.div(A,B,Y,l,J);
       J=intersect(J,s.p.g1/2)+pm(s.p.p.e2/2);
       I Jstar=s.xdiv(A,B,Y);
       I F=1+c*J/L,R=root(F),H=(Jstar-J*ratio)/L;
       D2=D2+gs*J/(L*R*(1+R))+g*H/(2*F*R);
       step[j]=(gs-g*(s.dm+c*H/(2*F)))/(R*s.p.M*n);
    }
    void finish(I deficit,I gap,I*,I*,I){
       I gaprate=(D1/s.q+s.ed+z*D2/s.q)/deficit-s.dm;
       I cot;
       if(gap.b<=.25){
          I x=pi*gap;cot=cos0(x)/(1-sq(x)/6+sq(sq(x))/120-sq(sq(x))*sq(x)*I(0,(I(1)/5040).b));
       }else{
          cot=pi*gap*sin0(pi*(.5-gap))/sine(gap);
       }
       logF=logF-cot*gaprate;
       pl[0]=pr[0]=0;
       for(int i=0;i<s.q;++i){
          pl[i+1]=pl[i]+step[i];pr[i+1]=pr[i]+step[s.q-1-i];
       }
    }
    I time(I*pre,I eta,I chord){
       int i=min(s.q-1,int(eta.a*s.q)),j=min(s.q-1,int(eta.b*s.q));
       I u=eta.a*s.q-i,v=eta.b*s.q-j;
       return limit01((hull((1-u)*pre[i]+u*pre[i+1],(1-v)*pre[j]+v*pre[j+1])+chord)/s.p.M);
    }
    I der(I*pre,I eta,bool rev){
       int i=min(s.q-1,int(eta.a*s.q)),j=min(s.q-1,int(eta.b*s.q));
       I u=eta.a*s.q-i,v=eta.b*s.q-j;
       auto d=[&](int l){return step[rev?s.q-1-l:l];};
       I a=pre[i]+u*d(i),b=pre[j]+v*d(j);
       I r=hull(a,b);
       for(int k=i+1;k<=j;++k)r=hull(r,pre[k]);
       return r;
    }
    void push(int i,I eta,I scale,I l,I r,I*kl,I*kr,I chord){
       I er(1-eta.b,1-eta.a);
       I Y=1+2*logF+4*s.vs[i];
       I al=Y*l+4*pi*sin0(pi*(.5-time(kl,eta,chord)))*der(pl,eta,false);
       I ar=Y*r+4*pi*sin0(pi*(.5-time(kr,er,chord)))*der(pr,er,true);
       s.res.add(positive(.5*scale*pm(al)),positive(scale*r));
       s.other.add(positive(.5*scale*l),positive(scale*pm(ar)));
    }
 };
 void sweep(int n,int ns){
    check(n>=4&&ns>=4&&n<=4096&&ns<=4096);
    for(int i=0;i<n;++i)for(int j=0;j<ns;++j)cell(I(double(i)/n,double(i+1)/n),I(double(j)/ns,double(j+1)/ns));
    check(res.row.size()<10000000&&other.row.size()==res.row.size());
    vector<double>v(m,1.);
    for(int l=0;l<12;++l){
      auto x=res.mul(v),y=other.mul(v);double mx=0;
      for(int j=0;j<m;++j){
        check(v[j]>1e-16&&std::isfinite(v[j]));
        mx=max(mx,(((I(x[j])+y[j])*1.0000001+1.e-100)/v[j]).b);
        v[j]=max(1.e-14,x[j]+y[j]);
      }
      if(l==11)std::printf("majorant n=%d ns=%d m=%d q=%d upper=%.10g CPU %.6g\nexact upper %a\n",n,ns,m,q,mx,double(std::clock())/CLOCKS_PER_SEC,mx);
    }
 }
