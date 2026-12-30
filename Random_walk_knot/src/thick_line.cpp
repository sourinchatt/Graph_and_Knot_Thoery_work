// thin.cpp - off-lattice version of the loop-cutting walk, to see what changes for lines of realistic thickness.
// A line grows by unit steps in uniformly random directions. When the new step comes within distance d of an earlier part of the
// line, the loop is cut off at the first such contact (closed by the short bridge, length <= d), recorded, and the line continues
// from the contact point on the old line.
//   d  = contact distance (line thickness) in units of the step (= Kuhn length)
//   p  = probability that a contact reacts (p<1: the contact is ignored)
//   R  = radius of a reflecting sphere (0 = free space)
// Loops shorter than 2 steps are ignored (the analogue of a backtrack). Loop length L = contour length in steps.
// The bridge is topologically clean: at the first contact every other strand is at distance >= d from the tip.
// usage: thin seed steps max_seconds d p R Lcap     (loops longer than Lcap are counted but not classified)
#include "knot.h"
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <cstring>
static const double LC=2.0;
static double now(){timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static inline V3 add(V3 a,V3 b,double s){return {a.x+s*b.x,a.y+s*b.y,a.z+s*b.z};}
// squared distance from point to segment CD, returns parameter t
static inline double pseg(V3 q,V3 C,V3 e,double ee,double&t){V3 w=q-C;t=ee>1e-24?dot(w,e)/ee:0;if(t<0)t=0;if(t>1)t=1;V3 r=add(w,e,-t);return dot(r,r);}
// f(s)=dist^2(A+s u, CD) is convex in s. First s in [0,1] with f<=d2; returns false if none.
static bool firstContact(V3 A,V3 u,V3 C,V3 D,double d2,double&s,double&t){
  V3 e=D-C;double ee=dot(e,e);
  double f0=pseg(A,C,e,ee,t);if(f0<=d2){s=0;return true;}
  // minimise convex f on [0,1] by golden/ternary search with early exit when below d2
  double lo=0,hi=1,tt;
  // quick exact lower bound: distance between the infinite lines
  V3 n=cross(u,e);double nn=dot(n,n);if(nn>1e-18){double h=dot(n,C-A);if(h*h/nn>d2)return false;}
  double sb=-1;
  for(int k=0;k<60;k++){double m1=lo+(hi-lo)*0.382,m2=lo+(hi-lo)*0.618;double f1=pseg(add(A,u,m1),C,e,ee,tt),f2=pseg(add(A,u,m2),C,e,ee,tt);
    if(f1<=d2){sb=m1;break;}if(f2<=d2){sb=m2;break;}
    if(f1<f2)hi=m2;else lo=m1;if(hi-lo<1e-9)break;}
  if(sb<0){if(pseg(add(A,u,1.0),C,e,ee,tt)<=d2)sb=1.0;else return false;}
  double a=0,b=sb;for(int k=0;k<50;k++){double m=.5*(a+b);if(pseg(add(A,u,m),C,e,ee,tt)<=d2)b=m;else a=m;}
  s=b;pseg(add(A,u,s),C,e,ee,t);return true;}
int main(int argc,char**argv){
  u64 seed=atoll(argv[1]);double steps=atof(argv[2]),maxs=atof(argv[3]),d=atof(argv[4]),p=atof(argv[5]),R=atof(argv[6]),Lcap=atof(argv[7]);
  initTab();Rng r(seed),rk(seed^0x5555);
  const double d2=d*d,cs=1.0+d+1e-6;const int HB=21;const u64 HM=(1u<<HB)-1;
  std::vector<int>head(1u<<HB,-1);std::vector<int>nxt;std::vector<unsigned>hh;std::vector<V3>X;std::vector<double>S;
  auto cell=[&](double v){return (long long)floor(v/cs);};
  auto hsh=[&](long long i,long long j,long long k)->unsigned{u64 h=(u64)i*0x9E3779B97F4A7C15ULL^(u64)j*0xC2B2AE3D27D4EB4FULL^(u64)k*0x165667B19E3779F9ULL;h^=h>>29;h*=0xBF58476D1CE4E5B9ULL;return (unsigned)(h>>(64-HB))&HM;};
  auto push=[&](int i){V3 a=X[i],b=X[i+1];unsigned h=hsh(cell(.5*(a.x+b.x)),cell(.5*(a.y+b.y)),cell(.5*(a.z+b.z)));if((int)nxt.size()<=i){nxt.resize(i+1);hh.resize(i+1);}hh[i]=h;nxt[i]=head[h];head[h]=i;};
  auto pop=[&](int i){head[hh[i]]=nxt[i];};
  X.push_back({0,0,0});S.push_back(0);
  const int NB=60; // bins: factor sqrt2
  std::vector<double>cnt(NB,0),sumL(NB,0),cl(NB,0),kn(NB,0),t3(NB,0),t4(NB,0),t5(NB,0),oth(NB,0),s3(NB,0),s4(NB,0);
  std::vector<double>klen;double t0=now();double n=0,nl=0;double sumPath=0;std::vector<V3>P;
  while(n<steps){
    if(((long long)n&0xffff)==0&&now()-t0>maxs)break;
    n++;int m=X.size()-1;V3 A=X[m];V3 u;
    for(;;){double c=2*r.u()-1,ph=2*M_PI*r.u(),q=sqrt(1-c*c);u={q*cos(ph),q*sin(ph),c};if(R<=0)break;V3 B=add(A,u,1);if(dot(B,B)<=R*R)break;}
    double bs=2,bt=0;int bj=-1;
    long long ci=cell(A.x+.5*u.x),cj=cell(A.y+.5*u.y),ck=cell(A.z+.5*u.z);
    unsigned seen[27];int ns=0;
    for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++)for(int c=-1;c<=1;c++){
      unsigned h=hsh(ci+a,cj+b,ck+c);bool dup=false;for(int k=0;k<ns;k++)if(seen[k]==h)dup=true;if(dup)continue;seen[ns++]=h;
      for(int i=head[h];i>=0;i=nxt[i]){if(i>=m-1)continue;
        V3 mid={.5*(X[i].x+X[i+1].x),.5*(X[i].y+X[i+1].y),.5*(X[i].z+X[i+1].z)};V3 w=mid-add(A,u,.5);if(dot(w,w)>(1+d)*(1+d)+1e-9)continue;
        double s,t;if(!firstContact(A,u,X[i],X[i+1],d2,s,t))continue;
        if(s>=bs)continue;
        double L=S[m]-(S[i]+t*(S[i+1]-S[i]))+s;if(L<LC)continue;
        if(p<1&&r.u()>p)continue;
        bs=s;bt=t;bj=i;}}
    if(bj<0){X.push_back(add(A,u,1));S.push_back(S[m]+1);push(m);sumPath+=S[m]+1;continue;}
    V3 C=X[bj],D=X[bj+1];V3 q=add(C,D-C,bt);V3 pt=add(A,u,bs);double Sq=S[bj]+bt*(S[bj+1]-S[bj]);double L=S[m]-Sq+bs;
    nl++;int b=(int)floor(2*log2(L));if(b<0)b=0;if(b>=NB)b=NB-1;cnt[b]++;sumL[b]+=L;
    if(L<=Lcap){cl[b]++;
      if(L>=5){P.clear();P.push_back(q);for(int i=bj+1;i<=m;i++)P.push_back(X[i]);V3 g=pt-q;if(dot(g,g)>1e-20)P.push_back(pt);
        Inv I{1,1,1,0};bool done=false;
        if(P.size()<200){static std::vector<Cr>Cc;if(crossings(P,Cc,rk,3)<3)done=true;}
        if(!done){kmt(P);if(P.size()>=6)I=invariants(P,rk);}
        if(I.d1!=1||I.det!=1){kn[b]++;klen.push_back(L);std::string nm=name(I);
          if(nm=="3_1")t3[b]++;else if(nm=="4_1")t4[b]++;else if(nm=="5_1"||nm=="5_2")t5[b]++;else oth[b]++;
          u64 e=I.det;int x=0,y=0;while(e&&e%3==0){e/=3;x++;}while(e&&e%5==0){e/=5;y++;} (void)x;(void)y;
          if(nm=="3_1")s3[b]+=1;else if(nm=="3_1#3_1")s3[b]+=2;else if(nm=="3_1#3_1#3_1")s3[b]+=3;else if(nm=="3_1#4_1"){s3[b]+=1;s4[b]+=1;}else if(nm=="4_1")s4[b]+=1;}}}
    for(int i=m-1;i>=bj;i--)pop(i);
    X.resize(bj+1);S.resize(bj+1);X.push_back(q);S.push_back(Sq);push(bj);sumPath+=Sq;
  }
  std::sort(klen.begin(),klen.end());
  printf("# d %g p %g R %g steps %.0f sec %.1f loops %.0f perstep %.5g meanpath %.1f finalpath %.1f knots %zu knots_per_step %.4g median_knot_L %.1f\n",d,p,R,n,now()-t0,nl,nl/n,sumPath/n,S.back(),klen.size(),klen.size()/n,klen.empty()?0:klen[klen.size()/2]);
  printf("#  Llo Lmean count classified knotted 3_1 4_1 5_x other s3 s4\n");
  for(int b=0;b<NB;b++)if(cnt[b]>0)printf("%8.1f %10.2f %9.0f %9.0f %8.0f %7.0f %6.0f %6.0f %6.0f %7.0f %6.0f\n",pow(2,b/2.0),sumL[b]/cnt[b],cnt[b],cl[b],kn[b],t3[b],t4[b],t5[b],oth[b],s3[b],s4[b]);
}
