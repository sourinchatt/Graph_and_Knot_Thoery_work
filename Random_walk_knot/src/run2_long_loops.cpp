// Production run. usage: prod nd seed seconds steps_per_walk thr tag
#include "reduce.h"
#include <unistd.h>
static const int NB=8*26;static inline int bin8(u32 L){return (int)floor(8*log2((double)L)+1e-9);}
struct Rec{u32 L,ncr,ns,walk;u64 det,d1,d2;u32 a,w0,w1,pad;};
template<int ND> int go(u64 seed,double tmax,long steps,u32 thr,const char*tag){
  Walker<ND> W(seed);Reducer<ND> R(seed^0x5bd1e995);R.KM=20;R.NP=2;
  std::vector<long>cnt(NB,0),kn(NB,0),sl(NB,0);long total=0,walks=0,knots=0,cut=0,csteps=0;char fn[256];
  sprintf(fn,"raw_%s.bin",tag);FILE*fr=fopen(fn,"wb");sprintf(fn,"knots_%s.csv",tag);FILE*fk=fopen(fn,"w");fprintf(fk,"walk,L,type,det,ncr,nsurv,a_cheap,w0,w1,d1,d2\n");
  sprintf(fn,"walks_%s.csv",tag);FILE*fw=fopen(fn,"w");fprintf(fw,"walk,steps,maxU,maxL,finalN\n");
  double t0=R.now(),tl=t0;std::vector<u8>pack;u32 mU=0,mL=0;const u64*DL=DLT<ND>();
  auto f=[&](const u64*v,u32 L){int b=bin8(L);cnt[b]++;sl[b]+=L;Inv I=R.classify(v,L);if(L>mL)mL=L;
    if(I.d1==1&&I.det==1&&I.d2==1){if(L>mU)mU=L;return;}
    kn[b]++;knots++;Kmt&K=R.K;u32 best=0,w0=0,w1=0;for(int i=0;i<K.n;i++){u32 p=K.I[i],q=K.I[i+1<K.n?i+1:0];u32 g=q>p?q-p:q+L-p;if(g>best){best=g;w1=p;w0=q;}}
    Rec rc{L,(u32)I.ncr,(u32)K.n,(u32)walks,I.det,I.d1,I.d2,L-best,w0,w1,0};fwrite(&rc,sizeof rc,1,fr);
    pack.assign((L+1)/2,0);for(u32 k=0;k<L;k++){int e=Reducer<ND>::dirOf(v[k+1<L?k+1:0]-v[k]);pack[k>>1]|=e<<(4*(k&1));}fwrite(pack.data(),1,pack.size(),fr);
    fprintf(fk,"%ld,%u,%s,%llu,%d,%d,%u,%u,%u,%llu,%llu\n",walks,L,name(I).c_str(),I.det,I.ncr,K.n,L-best,w0,w1,I.d1,I.d2);};
  auto dump=[&](){fflush(fr);fflush(fk);fflush(fw);sprintf(fn,"stat_%s.tmp",tag);FILE*g=fopen(fn,"w");fprintf(g,"steps %ld walks %ld knots %ld cut %ld sec %.1f lattice %.1f kmt %.1f inv %.1f verts %ld\n",total,walks,knots,cut,R.now()-t0,R.tl,R.tk,R.ti,R.c0);
    fprintf(g,"small %ld",csteps);for(int L=1;L<=64;L++)fprintf(g," %ld",W.hist[L]);fprintf(g,"\n");
    for(int b=0;b<NB;b++)if(cnt[b])fprintf(g,"bin %d %ld %ld %ld\n",b,cnt[b],kn[b],sl[b]);fclose(g);char f2[256];sprintf(f2,"stat_%s.txt",tag);rename(fn,f2);};
  char sf[64];sprintf(sf,"STOP_%s",tag);while(R.now()-t0<tmax&&access(sf,F_OK)!=0){mU=mL=0;long s;if(walks%16==0){s=W.template walk<true>(steps,thr,f);csteps+=s;}else s=W.template walk<false>(steps,thr,f);
    if(s<steps/Walker<ND>::ES*Walker<ND>::ES)cut++;fprintf(fw,"%ld,%ld,%u,%u,%u\n",walks,s,mU,mL,W.n);total+=s;walks++;if(R.now()-tl>30){dump();tl=R.now();}}
  dump();fclose(fr);fclose(fk);fclose(fw);printf("done %s: steps %ld knots %ld sec %.1f\n",tag,total,knots,R.now()-t0);return 0;}
int main(int ac,char**av){initTab();int nd=atoi(av[1]);u64 seed=atoll(av[2]);double t=atof(av[3]);long st=atol(av[4]);u32 thr=atoi(av[5]);
  return nd==6?go<6>(seed,t,st,thr,av[6]):go<12>(seed,t,st,thr,av[6]);}
