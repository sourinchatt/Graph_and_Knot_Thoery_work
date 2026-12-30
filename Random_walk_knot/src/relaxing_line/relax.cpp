// A growing line on Z^3 that relaxes while it grows.
// Growth: the tip steps to a uniformly random neighbour; if that vertex is on the line, the loop is cut off (loop-erased walk).
// Relaxation: after each growth step, about kappa*m local moves are tried (m = current number of vertices), each at a random vertex:
//   corner flip, or 90/180 degree crankshaft of a unit U-turn. Moves only go to empty vertices, so no strand is ever crossed.
// Only the newest M vertices are kept. Output: number of erased loops by exact length (L<=64) and in fine log bins.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <cmath>
#include <sys/mman.h>
#include <ctime>
typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
struct Rng{u64 s[4];Rng(u64 seed){for(int i=0;i<4;i++){seed+=0x9e3779b97f4a7c15ull;u64 z=seed;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;s[i]=z^(z>>31);}}
  inline u64 next(){u64 r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
  inline double u(){return (next()>>11)*0x1.0p-53;}};
// packed coordinates: 9 bits each (torus of side 512) in a 27-bit word with guard bits
const int B=9;const u32 MASK=(1u<<B)-1;
struct P{int x,y,z;};
static inline u32 key(int x,int y,int z){return ((u32)(x&MASK)<<(2*B))|((u32)(y&MASK)<<B)|(u32)(z&MASK);}
static inline P add(P a,P b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
static inline P sub(P a,P b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
static inline bool eq(P a,P b){return a.x==b.x&&a.y==b.y&&a.z==b.z;}
static const P D6[6]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
int main(int ac,char**av){
  u64 seed=atoll(av[1]);double kappa=atof(av[2]);u32 M=atoi(av[3]);double secs=atof(av[4]);
  Rng R(seed);u32 cap=1;while(cap<4*M)cap<<=1;u32 cm=cap-1;std::vector<P> v(cap);
  size_t bytes=(size_t)1<<(3*B+1);u16*occ=(u16*)mmap(0,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);madvise(occ,bytes,MADV_HUGEPAGE);
  // occ stores 1+(index mod 65535) of the vertex, 0 = empty. M must stay below 65535.
  auto lab=[&](u64 i)->u16{return (u16)(1+(i%65535));};
  u64 lo=0,hi=0;v[0]={0,0,0};occ[key(0,0,0)]=lab(0);
  std::vector<double> ex(65,0),bin(400,0);double steps=0,moves=0,acc=0,carry=0;double sumlen=0;
  time_t t0=time(0);u64 burn=0;double burnsteps=0;bool counting=false;
  double lastreport=0;
  for(u64 it=1;;it++){
    // growth
    int a;do{a=R.next()>>61;}while(a>5);P t=v[hi&cm];P q=add(t,D6[a]);u32 k=key(q.x,q.y,q.z);u16 o=occ[k];
    if(o){ // find vertex index j with label o in [lo,hi]
      u64 m=hi%65535;u64 lj=o-1;u64 dd=(m+65535-lj)%65535;u64 j=hi-dd;
      if(j<lo||!eq(v[j&cm],q)){ /* wrapped image or stale: treat as empty is unsafe, skip this step */ goto relaxstep;}
      u64 L=hi-j+1;for(u64 i=j+1;i<=hi;i++){P w=v[i&cm];occ[key(w.x,w.y,w.z)]=0;}
      hi=j;if(counting){if(L<=64)ex[L]++;if(L>=4){int b=(int)floor(8*log2((double)L)+1e-9);bin[b]++;}}
    }else{hi++;v[hi&cm]=q;occ[k]=lab(hi);if(hi-lo+1>M){P w=v[lo&cm];occ[key(w.x,w.y,w.z)]=0;lo++;}}
    relaxstep:
    if(counting)steps++;else{burnsteps++;}
    {u64 n=hi-lo+1;carry+=kappa*n;long nm=(long)carry;carry-=nm;
     if(counting){sumlen+=n;moves+=nm;}
     for(long s=0;s<nm;s++){u64 rr=R.next();u64 i=lo+(u64)(((unsigned __int128)rr*n)>>64);
       if(i<=lo||i>=hi)continue; // end vertices do not move
       P A=v[(i-1)&cm],C=v[i&cm],E=v[(i+1)&cm];P d1=sub(C,A),d2=sub(E,C);
       int dot=d1.x*d2.x+d1.y*d2.y+d1.z*d2.z;if(dot!=0)continue;
       // corner at i
       u32 bit=(u32)(rr&3);
       if(bit==0){ // corner flip
         P N=sub(add(A,E),C);u32 kn=key(N.x,N.y,N.z);if(occ[kn])continue;occ[key(C.x,C.y,C.z)]=0;occ[kn]=lab(i);v[i&cm]=N;if(counting)acc++;
       }else{ // crankshaft with next vertex: A,C,E,F with F-A a unit vector and E-C parallel to F-A
         if(i+1>=hi)continue;P F=v[(i+2)&cm];P fa=sub(F,A);if(!eq(fa,d2))continue; // U-turn A-C-E-F with C=A+d1, E=F+d1
         // new direction: one of the other three unit vectors orthogonal to fa
         P u=d1;P w={fa.y*u.z-fa.z*u.y,fa.z*u.x-fa.x*u.z,fa.x*u.y-fa.y*u.x};P nd=bit==1?w:bit==2?(P){-w.x,-w.y,-w.z}:(P){-u.x,-u.y,-u.z};
         P C2=add(A,nd),E2=add(F,nd);u32 k1=key(C2.x,C2.y,C2.z),k2=key(E2.x,E2.y,E2.z);if(occ[k1]||occ[k2])continue;
         occ[key(C.x,C.y,C.z)]=0;occ[key(E.x,E.y,E.z)]=0;occ[k1]=lab(i);occ[k2]=lab(i+1);v[i&cm]=C2;v[(i+1)&cm]=E2;if(counting)acc++;
       }}}
    if((it&1023)==0){double el=difftime(time(0),t0);if(!counting&&(el>0.06*secs&&hi-lo+1>=M/2)){counting=true;}
      if(el>=secs)break;}
  }
  // integrity check of the line
  bool ok=true;for(u64 i=lo;i<hi;i++){P d=sub(v[(i+1)&cm],v[i&cm]);if(abs(d.x)+abs(d.y)+abs(d.z)!=1)ok=false;}
  for(u64 i=lo;i<=hi;i++){P w=v[i&cm];if(occ[key(w.x,w.y,w.z)]!=lab(i))ok=false;}
  printf("# seed %lu kappa %g M %u steps %.6g burn %.4g meanlen %.1f moves/step %.3g accept %.3f line_ok %d\n",(unsigned long)seed,kappa,M,steps,burnsteps,sumlen/steps,moves/steps,moves>0?acc/moves:0.0,ok);
  for(int L=2;L<=64;L+=2)printf("E %d %.0f\n",L,ex[L]);for(int b=0;b<400;b++)if(bin[b]>0)printf("B %d %.0f\n",b,bin[b]);
}
