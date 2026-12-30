// Simple random walk on Z^3 with chronological loop erasure; classify each erased loop's knot type.
#include "knot.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <chrono>
static inline u64 key(int x,int y,int z){return ((u64)(x+(1<<20))<<42)|((u64)(y+(1<<20))<<21)|(u64)(z+(1<<20));}
struct Tab{std::vector<u64>k;std::vector<uint32_t>v;u64 m;int sh;
  void init(int lg){k.assign(1ULL<<lg,~0ULL);v.assign(1ULL<<lg,0);m=(1ULL<<lg)-1;sh=64-lg;}
  inline u64 h(u64 a)const{return (a*0x9E3779B97F4A7C15ULL)>>sh;}
  inline void pf(u64 a)const{u64 i=h(a);__builtin_prefetch(&k[i],1);__builtin_prefetch(&v[i]);}
  inline long find(u64 a)const{u64 i=h(a);while(k[i]!=~0ULL){if(k[i]==a)return v[i];i=(i+1)&m;}return -1;}
  inline void ins(u64 a,uint32_t x){u64 i=h(a);while(k[i]!=~0ULL)i=(i+1)&m;k[i]=a;v[i]=x;}
  inline void del(u64 a){u64 i=h(a);while(k[i]!=a)i=(i+1)&m;u64 j=i;
    while(true){j=(j+1)&m;if(k[j]==~0ULL)break;u64 q=h(k[j]);if(((j-q)&m)>=((j-i)&m)){k[i]=k[j];v[i]=v[j];i=j;}}k[i]=~0ULL;}};
int main(int ac,char**av){
  u64 seed=atoll(av[1]);long runs=atol(av[2]);long steps=atol(av[3]);double tmax=atof(av[4]);int LG=atoi(av[5]);
  initTab();Rng r(seed),r2(seed^0xabcdef);Tab T;
  static const int D[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
  // log2 bins (4 per octave) for lengths
  const int NB=120;std::vector<long>cnt(NB,0),kn(NB,0);std::map<std::string,std::vector<long>>ty;std::vector<long>small(65,0);
  auto bin=[&](long L){return (int)floor(4*log2((double)L)+1e-9);};
  long total=0,knots=0,maxU=0,sinceLast=0;std::vector<double>waits;std::vector<int>xyz;
  auto t0=std::chrono::steady_clock::now();char fn[64];sprintf(fn,"knots_%llu.txt",seed);FILE*fk=fopen(fn,"w");long done=0;
  for(long R=0;R<runs;R++){
    T.init(LG);std::vector<int>X{0},Y{0},Z{0};T.ins(key(0,0,0),0);int x=0,y=0,z=0;u64 bits=0;int nb=0;
    const int LA=16;int bx[LA],by[LA],bz[LA];int hx=0,hy=0,hz=0;
    auto gen=[&](int q){int d;do{if(nb==0){bits=r.next();nb=21;}d=bits&7;bits>>=3;nb--;}while(d>5);hx+=D[d][0];hy+=D[d][1];hz+=D[d][2];bx[q]=hx;by[q]=hy;bz[q]=hz;T.pf(key(hx,hy,hz));};
    for(int q=0;q<LA;q++)gen(q);
    long recU=0,recL=0;
    for(long s=0;s<steps;s++){
      int q=s&(LA-1);x=bx[q];y=by[q];z=bz[q];gen(q);
      if(abs(x)>=(1<<20)-2||abs(y)>=(1<<20)-2||abs(z)>=(1<<20)-2){fprintf(stderr,"range\n");return 1;}
      u64 a=key(x,y,z);long i=T.find(a);
      if(i<0){T.ins(a,X.size());X.push_back(x);Y.push_back(y);Z.push_back(z);if(X.size()*10>7*T.k.size()){fprintf(stderr,"full\n");return 1;}continue;}
      long n=X.size(),L=n-i;if(L<=64)small[L]++;int b=bin(L);cnt[b]++;
      bool knotted=false;
      if(L>=24){xyz.clear();for(long j=i;j<n;j++){xyz.push_back(X[j]);xyz.push_back(Y[j]);xyz.push_back(Z[j]);}
        Inv I=classify(xyz,r2);if(I.d1!=1||I.det!=1){knotted=true;std::string nm=name(I);kn[b]++;knots++;auto&v=ty[nm];if(v.empty())v.assign(NB,0);v[b]++;
          fprintf(fk,"%ld %ld %ld %s %llu %d\n",R,s,L,nm.c_str(),I.det,I.ncr);}}
      if(!knotted&&L>recU)recU=L;if(L>recL)recL=L;
      for(long j=i+1;j<n;j++){if(j+12<n)T.pf(key(X[j+12],Y[j+12],Z[j+12]));T.del(key(X[j],Y[j],Z[j]));}
      X.resize(i+1);Y.resize(i+1);Z.resize(i+1);
    }
    total+=steps;done++;fprintf(fk,"# run %ld maxUnknotted %ld maxLoop %ld finalLen %zu\n",R,recU,recL,X.size());fflush(fk);
    double el=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    sprintf(fn,"stat_%llu.txt",seed);FILE*f=fopen(fn,"w");fprintf(f,"steps %ld runs %ld knots %ld sec %.1f\n",total,done,knots,el);
    fprintf(f,"small");for(int L=2;L<=64;L+=2)fprintf(f," %ld",small[L]);fprintf(f,"\n");
    for(int b=0;b<NB;b++)if(cnt[b]){fprintf(f,"bin %d %ld %ld",b,cnt[b],kn[b]);for(auto&t:ty)if(t.second[b])fprintf(f," %s:%ld",t.first.c_str(),t.second[b]);fprintf(f,"\n");}
    fclose(f);if(el>tmax)break;
  }
}
