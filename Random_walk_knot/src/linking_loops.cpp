// Simple random walk on Z^3 with chronological loop erasure; stores erased loops by length bin.
// Occupation is kept in 8^3 blocks (cache friendly) instead of a hash table of vertices.
// usage: loopgen seed totalsteps stepsperwalk outprefix maxsec
// output file prefix_b.bin for bin b (2^b <= L < 2^{b+1}) : repeated [int32 L][L bytes of direction codes]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <chrono>
#include <cmath>
typedef unsigned long long u64; typedef unsigned __int128 u128;
struct Rng{u64 s[4];static u64 sm(u64&x){u64 z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
 Rng(u64 a){for(int i=0;i<4;i++)s[i]=sm(a);}static inline u64 rot(u64 x,int k){return (x<<k)|(x>>(64-k));}
 inline u64 next(){u64 r=rot(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}};
struct Block{uint32_t v[512];};           // 0 = empty, else 1+index along the current path
struct Map{ // block coordinates -> block number
  std::vector<u64>k;std::vector<int>v;u64 m;int sh;
  void init(int lg){k.assign(1ULL<<lg,~0ULL);v.assign(1ULL<<lg,-1);m=(1ULL<<lg)-1;sh=64-lg;}
  u64 h(u64 a)const{return (a*0x9E3779B97F4A7C15ULL)>>sh;}
  int find(u64 a)const{u64 i=h(a);while(k[i]!=~0ULL){if(k[i]==a)return v[i];i=(i+1)&m;}return -1;}
  void ins(u64 a,int x){u64 i=h(a);while(k[i]!=~0ULL)i=(i+1)&m;k[i]=a;v[i]=x;}};
static inline u64 bkey(int x,int y,int z){return ((u64)(uint32_t)((x>>3)+(1<<20))<<42)|((u64)(uint32_t)((y>>3)+(1<<20))<<21)|(u64)(uint32_t)((z>>3)+(1<<20));}
static const int DX[6]={1,-1,0,0,0,0},DY[6]={0,0,1,-1,0,0},DZ[6]={0,0,0,0,1,-1};
int main(int ac,char**av){
  u64 seed=atoll(av[1]);double total=atof(av[2]);long N0=(long)atof(av[3]);const char*pre=av[4];double tmax=atof(av[5]);
  const int B0=6,B1=19;long cap[B1+1]={0};for(int b=B0;b<=11;b++)cap[b]=4000;cap[12]=3000;cap[13]=2500;cap[14]=2000;cap[15]=1400;cap[16]=1000;cap[17]=800;cap[18]=300;cap[19]=0;
  long got[B1+1]={0};long cnt[64]={0};long small[65]={0};FILE*F[B1+1]={0};char fn[256];
  for(int b=B0;b<=B1;b++)if(cap[b]){sprintf(fn,"%s_%d.bin",pre,b);F[b]=fopen(fn,"wb");}
  Rng r(seed);std::vector<Block>pool;std::vector<int>cntb;std::vector<u64>keyb;std::vector<int>freeb;Map M;
  auto t0=std::chrono::steady_clock::now();double steps=0;std::vector<uint8_t>P;P.reserve(1<<24);std::vector<uint8_t>buf;
  size_t limit=40000;double el=0;long walks=0;
  while(steps<total&&el<tmax){
    pool.clear();cntb.clear();keyb.clear();freeb.clear();M.init(20);P.clear();walks++;
    auto getb=[&](u64 k)->int{int b=M.find(k);if(b>=0)return b;
      if(freeb.empty()){pool.emplace_back();cntb.push_back(0);keyb.push_back(k);b=pool.size()-1;}else{b=freeb.back();freeb.pop_back();}
      memset(&pool[b],0,sizeof(Block));cntb[b]=0;keyb[b]=k;M.ins(k,b);return b;};
    int x=0,y=0,z=0;int cur=getb(bkey(0,0,0));pool[cur].v[0]=1;cntb[cur]=1;P.push_back(0);long n=1; // n = number of vertices on the current path; P[i]= direction of the step into vertex i
    u64 rb=0;int rn=0;
    for(long s=0;s<N0;s++){
      if(!rn){rb=r.next();rn=16;}u128 q=(u128)rb*6;int d=(int)(q>>64);rb=(u64)q;rn--;
      int X=x+DX[d],Y=y+DY[d],Z=z+DZ[d];
      if(((X^x)|(Y^y)|(Z^z))&~7){ // block change
        if(pool.size()-freeb.size()>=limit){ // collect empty blocks
          M.init(20);freeb.clear();size_t live=0;for(size_t b=0;b<pool.size();b++){if(cntb[b]>0){M.ins(keyb[b],b);live++;}else{freeb.push_back(b);keyb[b]=~0ULL;}}
          if(live*4>limit*3)limit=limit*3/2;if(live>600000){fprintf(stderr,"too many blocks\n");return 1;}}
        cur=getb(bkey(X,Y,Z));}
      x=X;y=Y;z=Z;int li=((x&7)<<6)|((y&7)<<3)|(z&7);uint32_t e=pool[cur].v[li];
      if(!e){pool[cur].v[li]=++n;cntb[cur]++;P.push_back((uint8_t)d);continue;}
      long i=e-1;long L=n-i;                       // loop: vertices i..n-1 and closing step d
      if(L<=64)small[L]++;int b=63-__builtin_clzll((u64)L);cnt[b]++;
      if(b>=B0&&b<=B1&&got[b]<cap[b]){int32_t l=L;fwrite(&l,4,1,F[b]);buf.assign(P.begin()+i+1,P.begin()+n);buf.push_back((uint8_t)d);fwrite(buf.data(),1,L,F[b]);got[b]++;}
      // delete vertices n-1 .. i+1, walking back from the old tip = root - d
      {int a=x-DX[d],bb=y-DY[d],c=z-DZ[d];u64 ck=~0ULL;int cb=-1;
       for(long j=n-1;j>i;j--){u64 k=bkey(a,bb,c);if(k!=ck){ck=k;cb=M.find(k);}pool[cb].v[((a&7)<<6)|((bb&7)<<3)|(c&7)]=0;cntb[cb]--;int dd=P[j];a-=DX[dd];bb-=DY[dd];c-=DZ[dd];}
       if(a!=x||bb!=y||c!=z){fprintf(stderr,"inconsistent\n");return 1;}}
      n=i+1;P.resize(n);
    }
    steps+=N0;el=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
  }
  for(int b=B0;b<=B1;b++)if(F[b])fclose(F[b]);
  sprintf(fn,"%s_stat.txt",pre);FILE*f=fopen(fn,"w");
  for(FILE*g:{f,stdout}){fprintf(g,"steps %.4g walks %ld sec %.1f  (%.3g steps/s)\n",steps,walks,el,steps/el);
    fprintf(g,"r(2)=%.6f r(4)=%.6f r(6)=%.6f r(8)=%.6f\n",small[2]/steps,small[4]/steps,small[6]/steps,small[8]/steps);
    for(int b=1;b<=30;b++)if(cnt[b])fprintf(g,"bin 2^%d count %ld stored %ld\n",b,cnt[b],b<=B1?got[b]:0);}
  fclose(f);
}
