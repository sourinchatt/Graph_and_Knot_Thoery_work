// Share of knotted rings among uniformly random self-avoiding polygons with L edges (Madras-Orlitsky-Shepp moves).
// With a tail of m edges attached at the closing point, this is the shape of a line at the moment it closes a ring.
// Usage: ./ring_knots <seed> <L> <seconds> <m>     needs AVX-512; m = 0 gives plain rings
#include "../reduce.h"
#include <ctime>
typedef uint16_t u16;
struct P{int c[3];};
static u16*occ;
static inline u32 key(const P&p){u32 x=p.c[0]&1023,y=p.c[1]&1023,z=p.c[2]&255;return (((x>>3)<<12|(y>>3)<<5|(z>>3))<<9)|((x&7)<<6)|((y&7)<<3)|(z&7);}
static std::vector<P> v,w;static int n;static Rng R(1);
static inline u32 below(u32 m){return (u32)(((R.next()>>32)*(u64)m)>>32);}
struct G{int p[3],s[3];};static G id,refl[9];
static inline P act(const G&g,const P&d){P r;for(int a=0;a<3;a++)r.c[a]=g.s[a]*d.c[g.p[a]];return r;}
static long acc=0,tr=0;
static void move(){int len;if(R.next()>>63)len=2+below(n-1);else{double x=exp(log(2.0)+R.u()*(log((double)n+1)-log(2.0)));len=(int)x;if(len>n)len=n;}
  int i=below(n-len+1),j=i+len;P D;for(int a=0;a<3;a++)D.c[a]=v[j].c[a]-v[i].c[a];
  G g=id;u32 r=below(3);bool rev=true;if(r){g=refl[below(9)];rev=(r==2);P e=act(g,D);if(e.c[0]!=D.c[0]||e.c[1]!=D.c[1]||e.c[2]!=D.c[2])return;}
  tr++;
  for(int k=i+1;k<j;k++){P d;if(rev){const P&s=v[i+j-k];for(int a=0;a<3;a++)d.c[a]=v[j].c[a]-s.c[a];}else for(int a=0;a<3;a++)d.c[a]=v[k].c[a]-v[i].c[a];d=act(g,d);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+d.c[a];}
  for(int k=i+1;k<j;k++)occ[key(v[k])]=0;
  for(int k=i+1;k<j;k++)if(occ[key(w[k])]){for(int q=i+1;q<j;q++)occ[key(v[q])]=q+1;return;}
  for(int k=i+1;k<j;k++){v[k]=w[k];occ[key(v[k])]=k+1;}acc++;}
static std::vector<P> t,tw;static int m=0;static G gall[48];
static void tailmove(){ // pivots the outer part of the tail
  double x=exp(R.u()*log((double)m+1));int len=(int)x;if(len>m)len=m;if(len<1)len=1;int i=m-len;G g=gall[1+below(47)];
  for(int k=i+1;k<=m;k++){P q;for(int a=0;a<3;a++)q.c[a]=t[k].c[a]-t[i].c[a];q=act(g,q);for(int a=0;a<3;a++)tw[k].c[a]=t[i].c[a]+q.c[a];}
  for(int k=i+1;k<=m;k++)occ[key(t[k])]=0;
  for(int k=i+1;k<=m;k++)if(occ[key(tw[k])]){for(int q=i+1;q<=m;q++)occ[key(t[q])]=60000;return;}
  for(int k=i+1;k<=m;k++){t[k]=tw[k];occ[key(t[k])]=60000;}}
int main(int ac,char**av){initTab();
  {int c=0,perm[6][3]={{0,1,2},{1,0,2},{0,2,1},{2,1,0},{1,2,0},{2,0,1}};for(int a=0;a<6;a++)for(int s=0;s<8;s++){G g;for(int b=0;b<3;b++){g.p[b]=perm[a][b];g.s[b]=(s>>b&1)?-1:1;}gall[c++]=g;}}id=G{{0,1,2},{1,1,1}};int q=0;for(int a=0;a<3;a++){G g=id;g.s[a]=-1;refl[q++]=g;}
  for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int s=-1;s<=1;s+=2){G g=id;g.p[a]=b;g.p[b]=a;g.s[a]=g.s[b]=s;refl[q++]=g;}
  u64 seed=atoll(av[1]);R=Rng(seed);int L=atoi(av[2]);double secs=atof(av[3]);n=L-1;m=ac>4?atoi(av[4]):0;t.resize(m+1);tw.resize(m+1);
  occ=(u16*)mmap(0,(size_t)2<<28,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);v.resize(n+1);w.resize(n+1);
  // start: two parallel staircases
  {int h=L/2;/* two parallel staircases */for(int k=0;k<h;k++){v[k]={{(k+1)/2,k/2,0}};v[L-1-k]={{(k+1)/2,k/2,1}};}}
  for(int k=0;k<=n;k++){if(occ[key(v[k])]){printf("start overlaps\n");return 1;}occ[key(v[k])]=k+1;}
  t[0]=v[0];for(int k=1;k<=m;k++){t[k]=P{{-k,0,0}};occ[key(t[k])]=60000;}
  Reducer<6> red(seed^0x5bd1e995);red.KM=20;red.NP=2;std::vector<u64> ring(L);long samp=0,kn=0,tref=0;std::vector<double> blk;long inb=0,bk=0,runs=0;bool last=false;time_t t0=time(0);double rg=0;
  for(u64 it=1;;it++){for(int s=0;s<20;s++){move();if(m&&(s&1))tailmove();}if((it&255)==0){double el=difftime(time(0),t0);if(el>=secs)break;}
    if(it<20000)continue;
    for(int k=0;k<L;k++)ring[k]=pk(v[k].c[0]-v[0].c[0],v[k].c[1]-v[0].c[1],v[k].c[2]-v[0].c[2]);
    Inv I=red.classify(ring.data(),L);bool K=!(I.d1==1&&I.det==1&&I.d2==1);samp++;if(K){kn++;bk++;if(I.det==3)tref++;if(!last)runs++;}last=K;
    double d=0;for(int a=0;a<3;a++){double x=v[L/2].c[a]-v[0].c[a];d+=x*x;}rg+=d;
    if(++inb==5000){blk.push_back((double)bk/inb);bk=0;inb=0;}}
  double mean=(double)kn/samp,se=0;for(double x:blk)se+=(x-mean)*(x-mean);se=blk.size()>1?sqrt(se/blk.size()/(blk.size()-1)):0;
  printf("tail %d L %d share %.4e +- %.1e samples %ld knotted %ld episodes %ld trefoil %.3f half-distance2 %.2f accept %.3f\n",m,L,mean,se,samp,kn,runs,kn?(double)tref/kn:0.0,rg/samp,(double)acc/tr);}
