// Offline: read raw knotted loops, estimate the length of the knotted piece.
// a_cheap: L - largest gap between KMT survivors (online value); a_min: best of several randomised KMT runs;
// a_T: shortest arc whose closure (rays from the centre of mass through the end points) still has the knot type.
// usage: sizes nd raw.bin out.csv firstRecord maxSeconds [compareOldEvery]
#include "reduce.h"
#include <unistd.h>
struct Rec{u32 L,ncr,ns,walk;u64 det,d1,d2;u32 a,w0,w1,pad;};
static Rng rg(4242);
static std::vector<u64> V;static u32 Lc;
static inline V3 vp(long i){u64 p=V[((i%Lc)+Lc)%Lc];return {(double)px(p),(double)py(p),(double)pz(p)};}
static Kmt KA;static std::vector<V3>QQ;static long narc=0,varc=0;
// knot invariant d1 of the closed arc i..j (indices mod L, i<j)
static u64 arcD1(long i,long j){narc++;varc+=j-i;KA.X.clear();KA.Y.clear();KA.Z.clear();KA.I.clear();V3 c{0,0,0};double w=0;
  for(long k=i;k<=j;k++){V3 q=vp(k);c.x+=q.x;c.y+=q.y;c.z+=q.z;w++;}c.x/=w;c.y/=w;c.z/=w;double R=1;
  auto push=[&](V3 q){KA.X.push_back(q.x-c.x);KA.Y.push_back(q.y-c.y);KA.Z.push_back(q.z-c.z);KA.I.push_back(0);};
  const double e=0.1;V3 pr{0,0,0},cu=vp(i),A{},B{};
  for(long k=i;k<=j;k++){V3 nxv=k<j?vp(k+1):cu;bool keep=true;if(k>i&&k<j){V3 d1=cu-pr,d2=nxv-cu;keep=!(d1.x==d2.x&&d1.y==d2.y&&d1.z==d2.z);}
    if(keep){V3 q{cu.x+e*(rg.u()-.5),cu.y+e*(rg.u()-.5),cu.z+e*(rg.u()-.5)};push(q);if(k==i)A=q;if(k==j)B=q;V3 z=q-c;R=std::max(R,sqrt(dot(z,z)));}pr=cu;cu=nxv;}
  V3 ua=A-c,ub=B-c;double na=sqrt(dot(ua,ua))+1e-12,nb=sqrt(dot(ub,ub))+1e-12,T=30*R;ua={ua.x/na,ua.y/na,ua.z/na};ub={ub.x/nb,ub.y/nb,ub.z/nb};
  auto far=[&](V3 u){KA.X.push_back(T*u.x);KA.Y.push_back(T*u.y);KA.Z.push_back(T*u.z);KA.I.push_back(0);};
  far(ub);if(dot(ua,ub)<-0.5){V3 t{rg.u()-.5,rg.u()-.5,rg.u()-.5};V3 pp=cross(ua,t);double n=sqrt(dot(pp,pp));far({pp.x/n,pp.y/n,pp.z/n});}far(ua);
  KA.n=KA.X.size();KA.run();if(KA.n<6)return 1;QQ.resize(KA.n);for(int k=0;k<KA.n;k++)QQ[k]=KA.at(k);return invariants(QQ,rg).d1;}
template<int ND> int go(int ac,char**av){FILE*f=fopen(av[2],"rb");if(!f)return 1;long first=atol(av[4]);double tmax=atof(av[5]);int cmpEv=ac>6?atoi(av[6]):0;FILE*o=fopen(av[3],first?"a":"w");
  if(!first)fprintf(o,"rec,walk,L,type,det,ncr,nsurv,a_cheap,a_min,a_T,status\n");
  Reducer<ND> R(99);std::vector<u8>pk8;const u64*DL=DLT<ND>();long rec=0,bad=0,ncmp=0;double t0=R.now();
  while(true){long posf=ftell(f);Rec h;if(fread(&h,sizeof h,1,f)!=1)break;pk8.resize((h.L+1)/2);
    if(rec<first){if(fseek(f,pk8.size(),SEEK_CUR))break;rec++;continue;}
    if(fread(pk8.data(),1,pk8.size(),f)!=pk8.size())break;(void)posf;
    if(R.now()-t0>tmax)break;
    Lc=h.L;V.resize(Lc);u64 p=pk(0,0,0);for(u32 k=0;k<Lc;k++){V[k]=p;p+=DL[pk8[k>>1]>>(4*(k&1))&15];}
    if(p!=V[0]){printf("record %ld does not close\n",rec);break;}
    Inv I0{h.det,h.d1,h.d2,(int)h.ncr};std::string nm=name(I0);
    if(cmpEv&&rec%cmpEv==0&&h.L<300000){std::vector<int>xyz(3*Lc);for(u32 j=0;j<Lc;j++){xyz[3*j]=px(V[j]);xyz[3*j+1]=py(V[j]);xyz[3*j+2]=pz(V[j]);}Inv J=classify(xyz,rg);ncmp++;if(J.d1!=h.d1||J.d2!=h.d2||J.det!=h.det){bad++;printf("MISMATCH rec %ld L=%u %s vs old %s\n",rec,Lc,nm.c_str(),name(J).c_str());}}
    bool prime=nm!="other"&&nm!="0_1"&&nm.find('#')==std::string::npos;long amin=h.a,aT=-1;int stt=0;
    if(prime){long w0=h.w0,len=h.a;
      R.load(V.data(),Lc);R.lattice(V.data(),Lc);R.corners();auto X=R.K.X,Y=R.K.Y,Z=R.K.Z;auto II=R.K.I;int n=R.K.n;
      for(int tr=0;tr<4;tr++){int s=rg.next()%n;bool rev=tr&1;Kmt&K=R.K;K.X.resize(n);K.Y.resize(n);K.Z.resize(n);K.I.resize(n);K.n=n;
        for(int k=0;k<n;k++){int q=rev?((s-k)%n+n)%n:(s+k)%n;K.X[k]=X[q];K.Y[k]=Y[q];K.Z[k]=Z[q];K.I[k]=II[q];}K.run();
        if(rev){std::reverse(K.I.begin(),K.I.begin()+K.n);}
        u32 best=0,q0=0;for(int i=0;i<K.n;i++){u32 a=K.I[i],b=K.I[i+1<K.n?i+1:0];u32 g=b>a?b-a:b+Lc-a;if(g>best){best=g;q0=b;}}
        if((long)(Lc-best)<len){len=Lc-best;w0=q0;}}
      amin=len;
      // window [w0,w0+len]; enlarge until closure has the right type
      long i=w0,j=w0+len;bool ok=false;long ext=std::max(4L,len/10);for(int t=0;t<12;t++){if(j-i>=(long)Lc)break;if(arcD1(i,j)==h.d1){ok=true;break;}i-=ext;j+=ext;ext*=2;}
      if(ok&&j-i<600000){auto shr=[&](long i,long j,bool leftFirst){for(int pass=0;pass<2;pass++){bool left=leftFirst==(pass==0);long lo=0,hi=j-i-6;while(hi-lo>std::max(1L,(j-i-lo)/100)){long md=(lo+hi)/2;bool k=left?arcD1(i+md,j)==h.d1:arcD1(i,j-md)==h.d1;if(k)lo=md;else hi=md;}if(left)i+=lo;else j-=lo;}return j-i;};
        aT=std::min(shr(i,j,true),shr(i,j,false));stt=1;}else stt=ok?3:2;}
    fprintf(o,"%ld,%u,%u,%s,%llu,%u,%u,%u,%ld,%ld,%d\n",rec,h.walk,h.L,nm.c_str(),h.det,h.ncr,h.ns,h.a,amin,aT,stt);rec++;}
  fclose(o);printf("records done up to %ld in %.1f s; arcs %ld mean arc %.0f; compared with old classifier %ld, mismatches %ld\n",rec,R.now()-t0,narc,(double)varc/(narc+1),ncmp,bad);return 0;}
int main(int ac,char**av){initTab();return atoi(av[1])==6?go<6>(ac,av):go<12>(ac,av);}
