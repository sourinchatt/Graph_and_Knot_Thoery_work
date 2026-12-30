// Random walk with loop erasure; classifies every erased loop of at least thr edges and keeps separate statistics for every walk,
// so that all errors can be computed from independent walks.
// usage: block_walk <seed> <seconds> <log2 of steps per walk> <thr> <tag> [blocks in memory]
// output: raw_<tag>.bin (knotted loops, input of knot_sizes), knots_<tag>.csv (one line per knotted loop),
//         walks_<tag>.csv (one line per walk: loops and knotted loops in every octave of the length),
//         records_<tag>.csv (longest unknotted and longest loop up to the times 2^k), stat_<tag>.txt (totals in eighths of an octave)
#include "reduce.h"
#include <unistd.h>
static const int NB=8*28;static inline int bin8(u32 L){return (int)floor(8*log2((double)L)+1e-9);}
struct Rec{u32 L,ncr,ns,walk;u64 det,d1,d2;u32 a,w0,w1,pad;};
int main(int ac,char**av){initTab();u64 seed=atoll(av[1]);double tmax=atof(av[2]);int lgs=atoi(av[3]);u32 thr=atoi(av[4]);const char*tag=av[5];
  const int ND=6;typedef Walker<6> WK;WK W(seed,ac>6?atoi(av[6]):1050000,100000000);Reducer<6> R(seed^0x5bd1e995);R.KM=20;R.NP=2;
  std::vector<long>cnt(NB,0),kn(NB,0),sl(NB,0);long total=0,walks=0,knots=0,cut=0;char fn[256];
  sprintf(fn,"raw_%s.bin",tag);FILE*fr=fopen(fn,"wb");sprintf(fn,"knots_%s.csv",tag);FILE*fk=fopen(fn,"w");fprintf(fk,"walk,L,type,det,ncr,nsurv,a_cheap,w0,w1,d1,d2,epoch\n");
  sprintf(fn,"walks_%s.csv",tag);FILE*fw=fopen(fn,"w");fprintf(fw,"walk,steps,finalN");for(int o=10;o<28;o++)fprintf(fw,",n%d,k%d",o,o);fprintf(fw,"\n");
  sprintf(fn,"records_%s.csv",tag);FILE*fu=fopen(fn,"w");fprintf(fu,"walk,log2steps,longestU,longest\n");
  double t0=R.now(),tl=t0;std::vector<u8>pack;u32 mU=0,mL=0;long on[32],ok[32],ep=0;
  auto f=[&](const u64*v,u32 L){int b=bin8(L),o=31-__builtin_clz(L);cnt[b]++;sl[b]+=L;on[o]++;Inv I=R.classify(v,L);if(L>mL)mL=L;
    if(I.d1==1&&I.det==1&&I.d2==1){if(L>mU)mU=L;return;}
    kn[b]++;ok[o]++;knots++;Kmt&K=R.K;u32 best=0,w0=0,w1=0;for(int i=0;i<K.n;i++){u32 p=K.I[i],q=K.I[i+1<K.n?i+1:0];u32 g=q>p?q-p:q+L-p;if(g>best){best=g;w1=p;w0=q;}}
    Rec rc{L,(u32)I.ncr,(u32)K.n,(u32)walks,I.det,I.d1,I.d2,L-best,w0,w1,0};fwrite(&rc,sizeof rc,1,fr);
    pack.assign((L+1)/2,0);for(u32 k=0;k<L;k++){int e=Reducer<6>::dirOf(v[k+1<L?k+1:0]-v[k]);pack[k>>1]|=e<<(4*(k&1));}fwrite(pack.data(),1,pack.size(),fr);
    fprintf(fk,"%ld,%u,%s,%llu,%d,%d,%u,%u,%u,%llu,%llu,%ld\n",walks,L,name(I).c_str(),I.det,I.ncr,K.n,L-best,w0,w1,I.d1,I.d2,ep);};
  auto dump=[&](){fflush(fr);fflush(fk);fflush(fw);fflush(fu);sprintf(fn,"stat_%s.tmp",tag);FILE*g=fopen(fn,"w");fprintf(g,"steps %ld walks %ld knots %ld cut %ld sec %.1f lattice %.1f kmt %.1f inv %.1f verts %ld\n",total,walks,knots,cut,R.now()-t0,R.tl,R.tk,R.ti,R.c0);
    for(int b=0;b<NB;b++)if(cnt[b])fprintf(g,"bin %d %ld %ld %ld\n",b,cnt[b],kn[b],sl[b]);fclose(g);char f2[256];sprintf(f2,"stat_%s.txt",tag);rename(fn,f2);};
  char sf[64];sprintf(sf,"STOP_%s",tag);const long ES=WK::ES;const int GN=WK::GN;long E=(1L<<lgs)/ES;
  // a walk that is running when the time is over is finished, so no walk is cut short for this reason
  while(R.now()-t0<tmax&&access(sf,F_OK)!=0){mU=mL=0;for(int o=0;o<32;o++)on[o]=ok[o]=0;W.reset();long done=0;
    for(ep=1;ep<=E;ep++){W.epoch<false>(thr,f);int K=0;while(K<GN-1&&(ep&((1L<<(2*(K+1)))-1))==0)K++;W.gc(K);done=ep*ES;
      if((ep&(ep-1))==0)fprintf(fu,"%ld,%d,%u,%u\n",walks,14+__builtin_ctzl(ep),mU,mL);
      if(abs(px(W.pos))>1000000||abs(py(W.pos))>1000000||abs(pz(W.pos))>1000000){fprintf(stderr,"range\n");exit(1);}
      if(W.live()+30000>W.maxblk||W.n+20000>100000000){fprintf(stderr,"memory limit after %ld epochs, walk cut\n",ep);cut++;break;}}
    fprintf(fw,"%ld,%ld,%u",walks,done,W.n);for(int o=10;o<28;o++)fprintf(fw,",%ld,%ld",on[o],ok[o]);fprintf(fw,"\n");total+=done;walks++;if(R.now()-tl>30){dump();tl=R.now();}}
  dump();fclose(fr);fclose(fk);fclose(fw);fclose(fu);printf("done %s: steps %ld knots %ld sec %.1f\n",tag,total,knots,R.now()-t0);return 0;}
