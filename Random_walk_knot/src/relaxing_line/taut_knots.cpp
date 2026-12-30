// Knots cut off by a line that relaxes completely between growth steps (the taut limit).
// Samples self-avoiding paths of n edges under a pulling force, with extra weight on paths whose tip is about to close a ring
// of 64 edges or more (weight 60 * length/64, divided out again), and classifies every such ring.
// Usage: ./taut_knots <seed> <n> <force> <seconds> <weight>    needs AVX-512
// Output per length bin (4 per octave): rings per step, knotted rings per step, number of knotted rings seen
#include "../reduce.h"
#include <ctime>
typedef uint16_t u16;
struct P{int c[3];};
static u16*occ;
static inline u32 key(const P&p){u32 x=p.c[0]&511,y=p.c[1]&511,z=p.c[2]&511;return (((x>>3)<<12|(y>>3)<<6|(z>>3))<<9)|((x&7)<<6)|((y&7)<<3)|(z&7);}
static std::vector<P> v,w;static int n;static Rng R(1);
static inline u32 below(u32 m){return (u32)(((R.next()>>32)*(u64)m)>>32);}
static const int D6[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
struct G{int p[3],s[3];};static G gs[48],refl[9];
static inline P act(const G&g,const P&d){P r;for(int a=0;a<3;a++)r.c[a]=g.s[a]*d.c[g.p[a]];return r;}
static inline int logu(int a,int b){if(b<=a)return a;double x=exp(log((double)a)+R.u()*(log((double)b+1)-log((double)a)));int k=(int)x;return k>b?b:k;}
static double WB=60,cur=1;
static double weight(){int best=0;for(int a=0;a<6;a++){P x;for(int b=0;b<3;b++)x.c[b]=v[n].c[b]+D6[a][b];u16 o=occ[key(x)];if(o){int L=n-(o-1)+1;if(L>best)best=L;}}return best>=64?WB*best/64.0:1.0;}
static long cacc=0,ctry=0;
static bool place(int i,int j){for(int k=i+1;k<=j;k++)occ[key(v[k])]=0;
  for(int k=i+1;k<=j;k++)if(occ[key(w[k])]){for(int q=i+1;q<=j;q++)occ[key(v[q])]=q+1;return false;}
  for(int k=i+1;k<=j;k++){std::swap(v[k],w[k]);occ[key(v[k])]=k+1;}
  double nw=weight();ctry++;if(nw<cur&&R.u()*cur>=nw){for(int k=i+1;k<=j;k++)occ[key(v[k])]=0;for(int k=i+1;k<=j;k++){std::swap(v[k],w[k]);}for(int k=i+1;k<=j;k++)occ[key(v[k])]=k+1;return false;}
  cur=nw;cacc++;return true;}
static void symmove(){int len=logu(2,n),j;if(R.next()>>63)j=n-(logu(1,n-len+1)-1);else j=len+below(n-len+1);int i=j-len;P D;for(int a=0;a<3;a++)D.c[a]=v[j].c[a]-v[i].c[a];
  G g=gs[0];u32 r=below(3);bool rev=true;if(r){g=refl[below(9)];rev=(r==2);P e=act(g,D);if(e.c[0]!=D.c[0]||e.c[1]!=D.c[1]||e.c[2]!=D.c[2])return;}
  for(int k=i+1;k<j;k++){P d;if(rev){const P&s=v[i+j-k];for(int a=0;a<3;a++)d.c[a]=v[j].c[a]-s.c[a];}else for(int a=0;a<3;a++)d.c[a]=v[k].c[a]-v[i].c[a];d=act(g,d);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+d.c[a];}
  place(i,j-1);}
static double force=0;
static void pivot(){int len=logu(1,n);int i=n-len;G g=gs[1+below(47)];P d;for(int a=0;a<3;a++)d.c[a]=v[n].c[a]-v[i].c[a];P e=act(g,d);double dz=e.c[2]-d.c[2];
  if(force*dz<0&&R.u()>=exp(force*dz))return;
  for(int k=i+1;k<=n;k++){P q;for(int a=0;a<3;a++)q.c[a]=v[k].c[a]-v[i].c[a];q=act(g,q);for(int a=0;a<3;a++)w[k].c[a]=v[i].c[a]+q.c[a];}
  place(i,n);}
int main(int ac,char**av){initTab();
  int q=0,perm[6][3]={{0,1,2},{1,0,2},{0,2,1},{2,1,0},{1,2,0},{2,0,1}};
  for(int a=0;a<6;a++)for(int s=0;s<8;s++){G g;for(int b=0;b<3;b++){g.p[b]=perm[a][b];g.s[b]=(s>>b&1)?-1:1;}gs[q++]=g;}
  q=0;for(int a=0;a<3;a++){G g={{0,1,2},{1,1,1}};g.s[a]=-1;refl[q++]=g;}
  for(int a=0;a<3;a++)for(int b=a+1;b<3;b++)for(int s=-1;s<=1;s+=2){G g={{0,1,2},{1,1,1}};g.p[a]=b;g.p[b]=a;g.s[a]=g.s[b]=s;refl[q++]=g;}
  size_t bytes=(size_t)2*512*512*512;occ=(u16*)mmap(0,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);
  u64 seed=atoll(av[1]);R=Rng(seed);n=atoi(av[2]);force=atof(av[3]);double secs=atof(av[4]);WB=atof(av[5]);v.resize(n+2);w.resize(n+2);
  for(int k=0;k<=n;k++){v[k]={{0,0,0}};v[k].c[2]=(k+1)/2;v[k].c[0]=k/2;}for(int k=0;k<=n;k++)occ[key(v[k])]=k+1;
  Reducer<6> red(seed^0x5bd1e995);red.KM=20;red.NP=2;std::vector<u64> ring;
  const int NB=64;std::vector<double> rb(NB,0),kb(NB,0),kn(NB,0),rn(NB,0);double den=0,samples=0,loss=0,incontact=0;time_t t0=time(0),tl=t0;bool on=false;
  std::vector<double> blockK,blockD;double bk=0,bd=0;long inb=0;double lb=0;std::vector<double> blockL;
  auto out=[&](){char fn[128];sprintf(fn,"tk_%llu.tmp",seed);FILE*f=fopen(fn,"w");double tk=0,trefK=0;for(int b=0;b<NB;b++)tk+=kb[b];(void)trefK;
    double m=tk/den,se=0;int B=blockK.size();for(int i=0;i<B;i++){double x=blockK[i]-m*blockD[i];se+=x*x;}se=B>1?sqrt(se)/den:0;double nk=0;for(double x:kn)nk+=x;
    fprintf(f,"# seed %llu n %d force %g samples %.4g contact %.3f loss %.4f knots/step %.4e +- %.1e seen %.0f sec %.0f\n",seed,n,force,samples,incontact/samples,loss/den,m,se,nk,difftime(time(0),t0));
    fprintf(f,"den %.8e\n",den);for(int b=0;b<NB;b++)if(rn[b]>0)fprintf(f,"b %d %.6e %.6e %.0f %.0f\n",b,rb[b]/den,kb[b]/den,rn[b],kn[b]);fclose(f);char f2[128];sprintf(f2,"tk_%llu.txt",seed);rename(fn,f2);};
  for(u64 it=1;;it++){for(int s=0;s<4;s++){pivot();symmove();symmove();}
    if((it&255)==0){double el=difftime(time(0),t0);if(el>=secs)break;if(!on&&el>0.05*secs)on=true;if(on&&difftime(time(0),tl)>=20){out();tl=time(0);}}
    if(!on)continue;
    double iw=1.0/cur;den+=iw;samples++;bd+=iw;if(cur>1)incontact++;
    for(int a=0;a<6;a++){P x;for(int b=0;b<3;b++)x.c[b]=v[n].c[b]+D6[a][b];u16 o=occ[key(x)];if(!o)continue;int j=o-1,L=n-j+1;loss+=iw*L/6;if(L<24)continue;
      int b=(int)floor(4*log2((double)L)+1e-9);rb[b]+=iw/6;rn[b]++;
      ring.resize(L);for(int k=j;k<=n;k++)ring[k-j]=pk(v[k].c[0]-v[j].c[0],v[k].c[1]-v[j].c[1],v[k].c[2]-v[j].c[2]);
      Inv I=red.classify(ring.data(),L);if(!(I.d1==1&&I.det==1&&I.d2==1)){kb[b]+=iw/6;kn[b]++;bk+=iw/6;}}
    if(++inb==20000){blockK.push_back(bk);blockD.push_back(bd);bk=bd=0;inb=0;}}
  out();}
