// The limit of infinitely fast relaxation: after every growth step the line is a uniformly random self-avoiding path
// with its number of edges and both ends given. Two independent ways to study it.
//   ./taut grow <seed> <K> <Rmax> <seconds>     growth step, then K symmetry moves that keep both ends (Madras-Orlitsky-Shepp)
//   ./taut free <seed> <K> <seconds>            the same with free ends: growth step, then K moves, half of them pivots
//   ./taut pull <seed> <n> <force> <seconds>    n edges, weight exp(force * extension); pivots at the tip + the same symmetry moves
// Output: rings by length, edges carried off per step, extension.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <ctime>
#include <vector>
#include <algorithm>
#include <sys/mman.h>
typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
struct Rng{u64 s[4];Rng(u64 seed){for(int i=0;i<4;i++){seed+=0x9e3779b97f4a7c15ull;u64 z=seed;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;s[i]=z^(z>>31);}}
  inline u64 next(){u64 r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
  inline double u(){return (next()>>11)*0x1.0p-53;} inline u32 below(u32 n){return (u32)(((next()>>32)*(u64)n)>>32);}};
struct P{int c[3];};
static const int MAXN=60000;
static u16*occ;               // 512^3 torus in blocks of 8^3; value 1+index, 0 = empty
static inline u32 key(const P&p){u32 x=p.c[0]&511,y=p.c[1]&511,z=p.c[2]&511;return (((x>>3)<<12|(y>>3)<<6|(z>>3))<<9)|((x&7)<<6)|((y&7)<<3)|(z&7);}
static std::vector<P> v(MAXN+2),w(MAXN+2);
static int n=0;
static Rng R(1);
static const int D6[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
struct G{int p[3],s[3];};
static G gs[48],refl[9];
static inline P act(const G&g,const P&d){P r;for(int a=0;a<3;a++)r.c[a]=g.s[a]*d.c[g.p[a]];return r;}
static inline int logu(int a,int b){ // log-uniform integer in [a,b], a>=1
  if(b<=a)return a;double x=exp(log((double)a)+R.u()*(log((double)b+1)-log((double)a)));int k=(int)x;return k>b?b:k;}
// replace vertices i+1..j-1 (or i+1..j if tail) by w; returns success
static inline bool place(int i,int j){ // interior vertices i+1..j
  for(int k=i+1;k<=j;k++)occ[key(v[k])]=0;
  for(int k=i+1;k<=j;k++)if(occ[key(w[k])]){for(int q=i+1;q<=j;q++)occ[key(v[q])]=q+1;return false;}
  for(int k=i+1;k<=j;k++){v[k]=w[k];occ[key(v[k])]=k+1;}
  return true;}
static long tried=0,okd=0;
static void symmove(){ // keeps v[i], v[j]
  if(n<2)return;int len=logu(2,n);int j;
  if(R.next()>>63)j=n-(logu(1,n-len+1)-1);else j=len+R.below(n-len+1);
  int i=j-len;P D;for(int a=0;a<3;a++)D.c[a]=v[j].c[a]-v[i].c[a];
  bool rev;G g=gs[0];
  u32 r=R.below(3);
  if(r==0){rev=true;} else {g=refl[R.below(9)];rev=(r==2);P e=act(g,D);if(e.c[0]!=D.c[0]||e.c[1]!=D.c[1]||e.c[2]!=D.c[2])return;}
  tried++;
  if(!rev){for(int k=i+1;k<j;k++){P d;for(int a=0;a<3;a++)d.c[a]=v[k].c[a]-v[i].c[a];d=act(g,d);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+d.c[a];}}
  else{for(int k=i+1;k<j;k++){P d;const P&s=v[i+j-k];for(int a=0;a<3;a++)d.c[a]=v[j].c[a]-s.c[a];d=act(g,d);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+d.c[a];}}
  if(place(i,j-1))okd++;}
static double force=0;static long ptried=0,pok=0;
static void pivot(){ // rotates the part between i and the tip
  int len=logu(1,n);int i=n-len;G g=gs[1+R.below(47)];
  P d;for(int a=0;a<3;a++)d.c[a]=v[n].c[a]-v[i].c[a];P e=act(g,d);double dz=e.c[2]-d.c[2];
  ptried++;if(dz<0&&R.u()>=exp(force*dz))return;
  for(int k=i+1;k<=n;k++){P q;for(int a=0;a<3;a++)q.c[a]=v[k].c[a]-v[i].c[a];q=act(g,q);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+q.c[a];}
  if(place(i,n))pok++;}
int main(int ac,char**av){
  int q=0,perm[6][3]={{0,1,2},{1,0,2},{0,2,1},{2,1,0},{1,2,0},{2,0,1}};
  for(int a=0;a<6;a++)for(int s=0;s<8;s++){G g;for(int b=0;b<3;b++){g.p[b]=perm[a][b];g.s[b]=(s>>b&1)?-1:1;}gs[q++]=g;}
  q=0;for(int a=0;a<3;a++){G g={{0,1,2},{1,1,1}};g.s[a]=-1;refl[q++]=g;}
  for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int s=-1;s<=1;s+=2){G g={{0,1,2},{1,1,1}};g.p[a]=b;g.p[b]=a;g.s[a]=g.s[b]=s;refl[q++]=g;}
  size_t bytes=(size_t)2*512*512*512;occ=(u16*)mmap(0,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);
  bool grow=!strcmp(av[1],"grow");R=Rng(atoll(av[2]));time_t t0=time(0);
  std::vector<double> cnt(MAXN+4,0);
  if(!strcmp(av[1],"free")){
    int K=atoi(av[3]);double secs=atof(av[4]);v[0]={{0,0,0}};occ[key(v[0])]=1;n=0;double steps=0,sn=0,sn2=0,loss=0;int mx=0;std::vector<double> hist(MAXN+2,0),traj;double bl=0;long inb=0;std::vector<double> blk;
    for(u64 it=1;;it++){
      if((it&1023)==0&&difftime(time(0),t0)>=secs)break;
      P t=v[n];int a;do{a=R.next()>>61;}while(a>5);P x;for(int b=0;b<3;b++)x.c[b]=t.c[b]+D6[a][b];
      bool on=it>200000;if(on){steps++;sn+=n;sn2+=(double)n*n;hist[n]++;if(n>mx)mx=n;bl+=n;if(++inb==100000){blk.push_back(bl/inb);bl=0;inb=0;}}
      u16 o=occ[key(x)];
      if(o){int j=o-1;int L=n-j+1;for(int k=j+1;k<=n;k++)occ[key(v[k])]=0;n=j;if(on){cnt[L]++;loss+=L;}}
      else{n++;v[n]=x;occ[key(x)]=n+1;if(n>=MAXN){printf("too long\n");return 1;}}
      if(n>=2)for(int s=0;s<K;s++){if(s&1)symmove();else pivot();}}
    double m=sn/steps,se=0;for(double x:blk)se+=(x-m)*(x-m);se=blk.size()>1?sqrt(se/blk.size()/(blk.size()-1)):0;
    double c=0;int q50=0,q90=0,q99=0;for(int k=0;k<=MAXN;k++){c+=hist[k];if(!q50&&c>=.5*steps)q50=k;if(!q90&&c>=.9*steps)q90=k;if(!q99&&c>=.99*steps)q99=k;}
    printf("# free K %d steps %.4g mean n %.1f +- %.1f median %d 90%% %d 99%% %d max %d loss %.4f sec %.0f\n",K,steps,m,se,q50,q90,q99,mx,loss/steps,difftime(time(0),t0));
    for(int L=2;L<=MAXN;L+=2)if(cnt[L]>0)printf("L %d %.6g\n",L,cnt[L]/steps);
    return 0;}
  if(grow){
    int K=atoi(av[3]);double Rmax=atof(av[4]);double secs=atof(av[5]);
    const int NB=64;static double bn[NB],bl[NB],bs[NB],be[NB];double steps=0,runs=0;double late=0,lateloss=0;std::vector<double> lc(MAXN+4,0);
    while(difftime(time(0),t0)<secs){
      for(int k=0;k<=n;k++)occ[key(v[k])]=0;
      n=0;v[0]={{0,0,0}};occ[key(v[0])]=1;runs++;
      for(;;){
        P t=v[n];int a;do{a=R.next()>>61;}while(a>5);P x;for(int b=0;b<3;b++)x.c[b]=t.c[b]+D6[a][b];
        double r0=0;for(int b=0;b<3;b++)r0+=(double)t.c[b]*t.c[b];r0=sqrt(r0);int B=r0<1?0:std::min(NB-1,(int)(4*log2(r0))+1);
        bn[B]++;bl[B]+=n;steps++;
        u16 o=occ[key(x)];
        if(o){int j=o-1;int L=n-j+1;for(int k=j+1;k<=n;k++)occ[key(v[k])]=0;n=j;cnt[L]++;be[B]+=L;if(r0>Rmax/2){lc[L]++;}}
        else{n++;v[n]=x;occ[key(x)]=n+1;if(n>=MAXN){printf("too long\n");return 1;}}
        if(r0>Rmax/2)late++;
        double r1=0;for(int b=0;b<3;b++)r1+=(double)v[n].c[b]*v[n].c[b];if(r1>Rmax*Rmax)break;
        for(int s=0;s<K;s++)symmove();
        if((((long)steps)&4095)==0&&difftime(time(0),t0)>=secs)break;
      }}
    printf("# grow K %d Rmax %g steps %.4g late %.4g runs %.0f accept %.3f sec %.0f\n",K,Rmax,steps,late,runs,(double)okd/tried,difftime(time(0),t0));
    for(int b=0;b<NB;b++)if(bn[b]>0)printf("R %.2f %.0f n %.2f loss %.4f\n",b?pow(2,(b-1)/4.0):0.0,bn[b],bl[b]/bn[b],be[b]/bn[b]);
    // rings in the outer half
    double s=0;for(int L=2;L<=MAXN;L+=2)if(lc[L]>0){s+=L*lc[L]/late;}
    printf("# late loss %.4f\n",s);
    for(int L=2;L<=MAXN;L+=2)if(lc[L]>0)printf("L %d %.0f\n",L,lc[L]);
  }else{
    n=atoi(av[3]);force=atof(av[4]);double secs=atof(av[5]);
    for(int k=0;k<=n;k++){v[k]={{0,0,0}};v[k].c[2]=(k+1)/2;v[k].c[0]=k/2;} // staircase
    for(int k=0;k<=n;k++)occ[key(v[k])]=k+1;
    double samples=0,ext=0,ext2=0,loss=0,loss2=0;std::vector<double> bl;double blk=0;long inb=0;
    std::vector<double> rr(20,0);
    for(u64 it=1;;it++){
      for(int s=0;s<4;s++){pivot();pivot();symmove();symmove();}
      double el=0;if((it&255)==0){el=difftime(time(0),t0);if(el>=secs)break;}
      static bool on=false;if(!on){if(el>0.15*secs)on=true;continue;}
      double e=v[n].c[2]-v[0].c[2];ext+=e;ext2+=e*e;samples++;double ls=0;
      for(int a=0;a<6;a++){P x;for(int b=0;b<3;b++)x.c[b]=v[n].c[b]+D6[a][b];u16 o=occ[key(x)];if(o){int L=n-(o-1)+1;cnt[L]++;ls+=L;}}
      ls/=6;loss+=ls;blk+=ls;if(++inb==20000){bl.push_back(blk/inb);blk=0;inb=0;}
      for(int k=0;k<14&&(1<<k)<=n;k++){double s=0;for(int a=0;a<3;a++){double d=v[n].c[a]-v[n-(1<<k)].c[a];s+=d*d;}rr[k]+=s;}
    }
    double m=loss/samples,se=0;for(double x:bl)se+=(x-m)*(x-m);se=bl.size()>1?sqrt(se/bl.size()/(bl.size()-1)):0;
    printf("# pull n %d force %g samples %.4g ext/n %.5f loss %.4f +- %.4f accept pivot %.3f sym %.3f sec %.0f\n",n,force,samples,ext/samples/n,m,se,(double)pok/ptried,(double)okd/tried,difftime(time(0),t0));
    for(int k=0;k<14&&(1<<k)<=n;k++)printf("D %d %.3f\n",1<<k,rr[k]/samples);
    for(int L=2;L<=n+1;L+=2)if(cnt[L]>0)printf("L %d %.6g\n",L,cnt[L]/6/samples);
  }
}
