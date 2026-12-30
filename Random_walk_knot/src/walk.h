// Fast simple random walk with chronological loop erasure (Z^3: ND=6, FCC: ND=12).
// Sparse grid of 8^3 blocks holding indices into the path array; an entry i is valid iff i<n and path[i]==pos,
// so erasing a loop is just n=i+1.  Blocks without live path vertices are collected generationally.
#pragma once
#include "knot.h"
#include <immintrin.h>
#include <sys/mman.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
typedef uint32_t u32; typedef uint8_t u8;
static inline u64 pk(long x,long y,long z){return (u64)(x+(1<<20))|((u64)(y+(1<<20))<<21)|((u64)(z+(1<<20))<<42);}
static inline int px(u64 p){return (int)(p&0x1FFFFF)-(1<<20);}
static inline int py(u64 p){return (int)((p>>21)&0x1FFFFF)-(1<<20);}
static inline int pz(u64 p){return (int)((p>>42)&0x1FFFFF)-(1<<20);}
static const u64 UX=1ULL,UY=1ULL<<21,UZ=1ULL<<42;
static const u64 DL6[6]={UX,0-UX,UY,0-UY,UZ,0-UZ};
static const u64 DL12[12]={UX+UY,0-UX-UY,UX-UY,UY-UX,UX+UZ,0-UX-UZ,UX-UZ,UZ-UX,UY+UZ,0-UY-UZ,UY-UZ,UZ-UY};
template<int ND> static inline const u64* DLT(){return ND==6?DL6:DL12;}
struct DirGen{__m512i s0,s1,s2,s3,tl,th;int lim;
  DirGen(u64 seed,int nd){alignas(64) u64 a[4][8];u64 x=seed*0x9E3779B97F4A7C15ULL+0x1234567;for(int i=0;i<4;i++)for(int j=0;j<8;j++)a[i][j]=Rng::sm(x);
    s0=_mm512_load_si512(a[0]);s1=_mm512_load_si512(a[1]);s2=_mm512_load_si512(a[2]);s3=_mm512_load_si512(a[3]);
    alignas(64) u8 t[128];for(int i=0;i<128;i++)t[i]=i%nd;lim=128/nd*nd;tl=_mm512_load_si512(t);th=_mm512_load_si512(t+64);}
  inline __m512i next(){__m512i r=_mm512_add_epi64(_mm512_rol_epi64(_mm512_add_epi64(s0,s3),23),s0),t=_mm512_slli_epi64(s1,17);
    s2=_mm512_xor_si512(s2,s0);s3=_mm512_xor_si512(s3,s1);s1=_mm512_xor_si512(s1,s2);s0=_mm512_xor_si512(s0,s3);s2=_mm512_xor_si512(s2,t);s3=_mm512_rol_epi64(s3,45);return r;}
  void fill(u8*b,int m){int k=0;const __m512i m7=_mm512_set1_epi8(127),L=_mm512_set1_epi8((char)lim);
    while(k<m){__m512i v=_mm512_and_si512(next(),m7);__mmask64 ok=_mm512_cmplt_epu8_mask(v,L);__m512i d=_mm512_permutex2var_epi8(tl,v,th);
      _mm512_storeu_si512(b+k,_mm512_maskz_compress_epi8(ok,d));k+=__builtin_popcountll(ok);}}
};
static void* bigmap(size_t bytes){void*p=mmap(0,bytes,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS|MAP_NORESERVE,-1,0);if(p==MAP_FAILED){perror("mmap");exit(1);}madvise(p,bytes,MADV_HUGEPAGE);return p;}
template<int ND> struct Walker{
  static constexpr u64 OM=7ULL|7ULL<<21|7ULL<<42,ALL=(1ULL<<63)-1,BM=ALL&~OM;
  static constexpr int HB=7;static constexpr u64 HM=(((1ULL<<HB)-1)<<3)*(1ULL|1ULL<<21|1ULL<<42);
  static constexpr int GN=8,ES=1<<14; // generations, epoch size
  u32*head,*pool,*bnext,*mark;u64*bkey,*path;u32 maxblk,hw=0,gcid=0,n=0;std::vector<u32>fr,ls[GN+1];u32 lo[GN];
  u64 pos;DirGen g;std::vector<u8>dirs;u32 maxN=0;long hist[4096];
  Walker(u64 seed,u32 mb=1050000,size_t cap=100000000):maxblk(mb),g(seed,ND),dirs(ES+128){
    head=(u32*)bigmap(sizeof(u32)<<(3*HB));pool=(u32*)bigmap((size_t)(mb+1)*2048);bnext=(u32*)bigmap(4*(size_t)(mb+1));mark=(u32*)bigmap(4*(size_t)(mb+1));
    bkey=(u64*)bigmap(8*(size_t)(mb+1));path=(u64*)bigmap(8*cap);memset(hist,0,sizeof hist);for(int k=0;k<GN;k++)lo[k]=0;}
  __attribute__((noinline)) u32 slow(u64 p){u64 key=p&BM;u32 h=_pext_u64(p,HM),pr=0,id=head[h];
    while(id){if(bkey[id]==key){if(pr){bnext[pr]=bnext[id];bnext[id]=head[h];head[h]=id;}return id;}pr=id;id=bnext[id];}
    if(!fr.empty()){id=fr.back();fr.pop_back();}else{id=++hw;if(hw>maxblk){fprintf(stderr,"block pool full\n");exit(1);}}
    bkey[id]=key;bnext[id]=head[h];head[h]=id;ls[0].push_back(id);return id;}
  void freeb(u32 id){u32 h=_pext_u64(bkey[id],HM);if(head[h]==id)head[h]=bnext[id];else{u32 q=head[h];while(bnext[q]!=id)q=bnext[q];bnext[q]=bnext[id];}bkey[id]=0;fr.push_back(id);}
  void gc(int K){u32 l=lo[K];gcid++;u64 last=~0ULL;for(u32 j=l;j<n;j++){u64 k=path[j]&BM;if(k!=last){last=k;u32 id=head[_pext_u64(k,HM)];while(bkey[id]!=k)id=bnext[id];mark[id]=gcid;}}
    for(int k=0;k<=K;k++){for(u32 id:ls[k])if(mark[id]==gcid)ls[K+1].push_back(id);else if(k<=K)freeb(id);if(k<=K)ls[k].clear();lo[k]=n;}}
  void reset(){for(int k=0;k<=GN;k++){for(u32 id:ls[k])freeb(id);ls[k].clear();}
    pos=pk(0,0,0);n=0;for(int k=0;k<GN;k++)lo[k]=0;u32 id=slow(pos);path[0]=pos;pool[((size_t)id<<9)+_pext_u64(pos,OM)]=0;n=1;}
  // run one epoch; F(const u64*v,u32 L) is called for every erased loop with L>=THR
  template<bool CNT,class F> void epoch(u32 THR,F&&f){g.fill(dirs.data(),ES);const u64*DL=DLT<ND>();const u8*dd=dirs.data();u64 p=pos;u32 nn=n,l0=nn;
    u32*const H=head;u32*const PL=pool;u64*const BK=bkey;u64*const PA=path;
    for(int s=0;s<ES;s++){p+=DL[dd[s]];u32 id=H[_pext_u64(p,HM)];if(__builtin_expect(BK[id]!=(p&BM),0))id=slow(p);
      u32*cell=PL+((size_t)id<<9)+_pext_u64(p,OM);u32 i=*cell;u32 hit=(u32)(i<nn)&(u32)(PA[i]==p);u32 L=(nn-i)&(0u-hit);
      if(CNT)hist[L<4095?L:4095]++;
      if(__builtin_expect(L>=THR,0))f(PA+i,L);
      u32 m=nn-L;PA[m]=p;*cell=m;l0=l0<m?l0:m;nn=m+1;}
    pos=p;n=nn;if(nn>maxN)maxN=nn;for(int k=0;k<GN;k++)if(l0<lo[k])lo[k]=l0;}
  // two-phase version of epoch(): SIMD computation of positions and cell addresses, then the scalar erasure logic
  template<bool CNT,class F> void epochv(u32 THR,F&&f){g.fill(dirs.data(),ES);const u64*DL=DLT<ND>();alignas(64) u64 t0[8]={0},t1[8]={0};for(int i=0;i<ND;i++)(i<8?t0[i]:t1[i-8])=DL[i];
    const __m512i TA=_mm512_load_si512(t0),TB=_mm512_load_si512(t1),Z=_mm512_setzero_si512(),VB=_mm512_set1_epi64(BM),S7=_mm512_set1_epi64(7);
    const __m512i H0=_mm512_set1_epi64(127),H1=_mm512_set1_epi64(127<<7),H2=_mm512_set1_epi64(127<<14),O0=_mm512_set1_epi64(7),O1=_mm512_set1_epi64(7<<3),O2=_mm512_set1_epi64(7<<6);
    static constexpr int SB=1024;alignas(64) u64 pp[SB];alignas(64) u32 ci[SB];__m512i base=_mm512_set1_epi64(pos);u32 nn=n,l0=nn;u32*const PL=pool;u64*const PA=path;
    for(int b=0;b<ES;b+=SB){const u8*dd=dirs.data()+b;
      for(int s=0;s<SB;s+=8){__m512i ix=_mm512_cvtepu8_epi64(_mm_loadl_epi64((const __m128i*)(dd+s)));__m512i x=ND<=8?_mm512_permutexvar_epi64(ix,TA):_mm512_permutex2var_epi64(TA,ix,TB);
        x=_mm512_add_epi64(x,_mm512_alignr_epi64(x,Z,7));x=_mm512_add_epi64(x,_mm512_alignr_epi64(x,Z,6));x=_mm512_add_epi64(x,_mm512_alignr_epi64(x,Z,4));x=_mm512_add_epi64(x,base);base=_mm512_permutexvar_epi64(S7,x);
        _mm512_store_si512(pp+s,x);
        __m512i h=_mm512_or_si512(_mm512_and_si512(_mm512_srli_epi64(x,3),H0),_mm512_or_si512(_mm512_and_si512(_mm512_srli_epi64(x,17),H1),_mm512_and_si512(_mm512_srli_epi64(x,31),H2)));
        __m512i o=_mm512_or_si512(_mm512_and_si512(x,O0),_mm512_or_si512(_mm512_and_si512(_mm512_srli_epi64(x,18),O1),_mm512_and_si512(_mm512_srli_epi64(x,36),O2)));
        __m256i id=_mm512_i64gather_epi32(h,(const int*)head,4);__m512i bk=_mm512_i32gather_epi64(id,(const long long*)bkey,8);
        __mmask8 ms=_mm512_cmpneq_epi64_mask(bk,_mm512_and_si512(x,VB));
        if(__builtin_expect(ms!=0,0)){alignas(32) u32 q[8];_mm256_store_si256((__m256i*)q,id);unsigned m=ms;while(m){int l=__builtin_ctz(m);m&=m-1;q[l]=slow(pp[s+l]);}id=_mm256_load_si256((const __m256i*)q);}
        _mm256_store_si256((__m256i*)(ci+s),_mm256_or_si256(_mm256_slli_epi32(id,9),_mm512_cvtepi64_epi32(o)));}
      for(int s=0;s<SB;s++){u64 p=pp[s];u32*cell=PL+ci[s];u32 i=*cell;u32 hit=(u32)(i<nn)&(u32)(PA[i]==p);u32 L=(nn-i)&(0u-hit);
        if(CNT)hist[L<4095?L:4095]++;
        if(__builtin_expect(L>=THR,0))f(PA+i,L);
        u32 m=nn-L;PA[m]=p;*cell=m;l0=l0<m?l0:m;nn=m+1;}
    }
    pos=pp[SB-1];n=nn;if(nn>maxN)maxN=nn;for(int k=0;k<GN;k++)if(l0<lo[k])lo[k]=l0;}
  template<bool CNT,class F> long walk(long steps,u32 THR,F&&f){reset();long E=steps/ES;for(long e=1;e<=E;e++){epoch<CNT>(THR,f);int K=0;while(K<GN-1&&(e&((1L<<(2*(K+1)))-1))==0)K++;gc(K);
      if(abs(px(pos))>1000000||abs(py(pos))>1000000||abs(pz(pos))>1000000){fprintf(stderr,"range\n");exit(1);}
      if(live()+30000>maxblk){fprintf(stderr,"pool nearly full after %ld epochs, walk cut\n",e);return e*ES;}}
    return E*ES;}
  size_t live()const{return hw-fr.size();}
};
