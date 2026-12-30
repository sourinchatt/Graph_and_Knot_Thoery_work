// Linking numbers of pairs (g on Z^3 from walker A, g' on (Z+1/2)^3 from walker B), same length octave.
// lk = signed crossings of g with the curtain hanging below g' ; check: crossings above+below sum to 0.
// usage: pairs prefA prefB bmin bmax secPerBin maxPairs seed
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <complex>
#include <chrono>
#include <algorithm>
typedef unsigned long long u64;
struct Rng{u64 s[4];static u64 sm(u64&x){u64 z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
 Rng(u64 a){for(int i=0;i<4;i++)s[i]=sm(a);}static inline u64 rot(u64 x,int k){return (x<<k)|(x>>(64-k));}
 u64 next(){u64 r=rot(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}
 double u(){return (next()>>11)*(1.0/9007199254740992.0);}};
struct Corner{int c[3];int n;};
struct Loop{int L;std::vector<uint8_t>d;double cm[3],rg;std::vector<Corner>fc;};
static const u64 PHI=0x9E3779B97F4A7C15ULL;
static inline u64 k3(int a,int x,int y,int z){return ((((u64)(x+(1<<19)))<<40|((u64)(y+(1<<19)))<<20|(u64)(z+(1<<19)))<<2)|a;}
static inline u64 k2(int t,int x,int y){return ((((u64)(x+(1<<19)))<<20|(u64)(y+(1<<19)))<<1)|t;}
static int lgsize(int n){int l=1;while((1<<l)<n)l++;return l+1;}
void prep(Loop&g,bool corners){long s[3]={0,0,0};double q=0;int p[3]={0,0,0};int L=g.L;std::vector<int>P(3*L);
  for(int i=0;i<L;i++){for(int a=0;a<3;a++){P[3*i+a]=p[a];s[a]+=p[a];q+=(double)p[a]*p[a];}int d=g.d[i];p[d>>1]+=1-2*(d&1);}
  if(p[0]||p[1]||p[2]){fprintf(stderr,"open loop\n");exit(1);}
  double r2=q/L;for(int a=0;a<3;a++){g.cm[a]=(double)s[a]/L;r2-=g.cm[a]*g.cm[a];}g.rg=sqrt(r2);
  if(!corners)return;int lg=lgsize(L);std::vector<u64>T(1u<<lg,~0ULL);u64 m=(1u<<lg)-1;
  auto has=[&](u64 k){u64 i=(k*PHI)>>(64-lg);while(T[i]!=~0ULL){if(T[i]==k)return true;i=(i+1)&m;}return false;};
  for(int i=0;i<L;i++){u64 k=k3(0,P[3*i],P[3*i+1],P[3*i+2]);u64 h=(k*PHI)>>(64-lg);while(T[h]!=~0ULL)h=(h+1)&m;T[h]=k;}
  for(int i=0;i<L;i++){int im=(i+L-1)%L,ip=(i+1)%L,d0=g.d[im],d1=g.d[i];if((d0>>1)==(d1>>1))continue;int v[3]={P[3*im],P[3*im+1],P[3*im+2]};v[d1>>1]+=1-2*(d1&1);
    if(has(k3(0,v[0],v[1],v[2])))continue;Corner c;for(int a=0;a<3;a++)c.c[a]=P[3*im+a]+P[3*ip+a];c.n=3-(d0>>1)-(d1>>1);g.fc.push_back(c);}}
struct Ent{u64 k;int z,s;};
struct Dual{int lg;std::vector<int>st;std::vector<Ent>e;std::vector<u64>T;int lt;
  void build(const Loop&g){int L=g.L;lg=lgsize(L);st.assign((1u<<lg)+1,0);std::vector<Ent>r;r.reserve(L);lt=lgsize(L);T.assign(1u<<lt,~0ULL);u64 m=(1u<<lt)-1;int p[3]={0,0,0};
    for(int i=0;i<L;i++){int d=g.d[i],a=d>>1,s=1-2*(d&1);int lo[3]={p[0],p[1],p[2]};if(s<0)lo[a]--;p[a]+=s;
      if(a==1)r.push_back({k2(0,lo[0],lo[1]+1),lo[2],s});else if(a==0)r.push_back({k2(1,lo[0]+1,lo[1]),lo[2],-s});
      u64 k=k3(a,lo[0],lo[1],lo[2]);u64 h=(k*PHI)>>(64-lt);while(T[h]!=~0ULL)h=(h+1)&m;T[h]=k;}
    for(auto&x:r)st[((x.k*PHI)>>(64-lg))+1]++;for(size_t i=1;i<st.size();i++)st[i]+=st[i-1];e.resize(r.size());std::vector<int>w(st.begin(),st.end()-1);for(auto&x:r)e[w[(x.k*PHI)>>(64-lg)]++]=x;}
  bool edge(u64 k)const{u64 i=(k*PHI)>>(64-lt),m=(1u<<lt)-1;while(T[i]!=~0ULL){if(T[i]==k)return true;i=(i+1)&m;}return false;}};
struct Sym{int p[3],f[3];};
long linking(const Loop&g,const Sym&S,const int*sh,const Dual&D){int x[3]={sh[0],sh[1],sh[2]};long below=0,all=0;uint8_t mp[6];for(int d=0;d<6;d++)mp[d]=2*S.p[d>>1]+((d&1)^S.f[d>>1]);
  for(int i=0;i<g.L;i++){int d=mp[g.d[i]],a=d>>1,s=1-2*(d&1);if(a<2){int q0=x[0],q1=x[1];if(s<0){if(a==0)q0--;else q1--;}
      u64 k=k2(a,q0,q1);u64 h=(k*PHI)>>(64-D.lg);for(int j=D.st[h];j<D.st[h+1];j++)if(D.e[j].k==k){int c=s*D.e[j].s;all+=c;if(D.e[j].z>=x[2])below+=c;}}
    x[a]+=s;}
  if(all!=0){fprintf(stderr,"crossing sum not zero\n");exit(1);}return below;}
int contacts(const Loop&g,const Sym&S,const int*sh,const Dual&D){int M=0;for(auto&c:g.fc){int q[3];for(int a=0;a<3;a++)q[S.p[a]]=(S.f[a]?-c.c[a]:c.c[a])+2*sh[S.p[a]];int n=S.p[c.n];
    for(int a=0;a<3;a++)q[a]=(a==n)?q[a]/2-1:(q[a]-1)/2; // exact divisions: parity is fixed
    M+=D.edge(k3(n,q[0],q[1],q[2]));}return M;}
std::vector<Loop>load(const char*pre,int b,int nmax){char fn[256];sprintf(fn,"%s_%d.bin",pre,b);std::vector<Loop>v;FILE*f=fopen(fn,"rb");if(!f)return v;int32_t L;while((int)v.size()<nmax&&fread(&L,4,1,f)==1){Loop g;g.L=L;g.d.resize(L);if(fread(g.d.data(),1,L,f)!=(size_t)L)break;v.push_back(std::move(g));}fclose(f);return v;}
int main(int ac,char**av){
  if(ac<8)return 1;Rng r(atoll(av[7]));
  {// self test: a square and a rectangle through it (linked), then moved away (unlinked)
    auto mk=[](std::vector<std::pair<int,int>>v){Loop g;for(auto&p:v)for(int i=0;i<p.second;i++)g.d.push_back(p.first);g.L=g.d.size();prep(g,true);return g;};
    Loop a=mk({{0,4},{2,4},{1,4},{3,4}}),b=mk({{4,5},{0,6},{5,5},{1,6}});Dual D;D.build(b);Sym S{{0,1,2},{0,0,0}};int s1[3]={-1,-1,3},s2[3]={-20,-1,3};
    printf("self test: linked %ld, unlinked %ld, free corners of a square %zu\n",linking(a,S,s1,D),linking(a,S,s2,D),a.fc.size());}
  int b0=atoi(av[3]),b1=atoi(av[4]);double tb=atof(av[5]);long maxp=atol(av[6]);const int G=20;
  for(int b=b0;b<=b1;b++){
    auto A=load(av[1],b,4000),B=load(av[2],b,4000);if(A.size()<2*G||B.size()<2*G){printf("bin %d too few loops %zu %zu\n",b,A.size(),B.size());continue;}
    double mL=0,mR=0;for(auto&g:A){prep(g,true);mL+=g.L;mR+=g.rg;}for(auto&g:B){prep(g,false);mL+=g.L;mR+=g.rg;}int nl=A.size()+B.size();mL/=nl;mR/=nl;double fcd=0;for(auto&g:A)fcd+=(double)g.fc.size()/g.L;fcd/=A.size();
    // S(k)
    const int NK=9;double Sk[NK]={0};long nS=0;for(size_t i=0;i<A.size()&&i<200;i++){Loop&g=A[i];nS++;for(int q=0;q<NK;q++){double k0=M_PI*pow(2.,-q);for(int t=0;t<4;t++){double c=2*r.u()-1,ph=2*M_PI*r.u(),s=sqrt(1-c*c);double k[3]={k0*s*cos(ph),k0*s*sin(ph),k0*c};
          std::complex<double>h[6],w[6],e(1,0),j[3]={0,0,0};for(int d=0;d<6;d++){double x=k[d>>1]*(1-2*(d&1));h[d]=std::polar(1.,x/2)*(double)(1-2*(d&1));w[d]=std::polar(1.,x);}
          for(int m=0;m<g.L;m++){int d=g.d[m];j[d>>1]+=e*h[d];e*=w[d];}Sk[q]+=(std::norm(j[0])+std::norm(j[1])+std::norm(j[2]))/g.L/4;}}}
    struct Acc{double n=0,l2=0,z=0,l1=0,l4=0,M=0,v=0,r=0;};std::vector<Acc>U(G),C(G);double hn[12]={0},hl[12]={0},hz[12]={0};
    auto t0=std::chrono::steady_clock::now();long np=0;Dual D;
    for(long it=0;;it++){double el=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();if(el>tb||np>=maxp)break;
      int gr=it%G;auto pick=[&](std::vector<Loop>&V)->Loop&{int n=V.size()/G;return V[gr*n+(int)(r.u()*n)];};
      Loop&gb=pick(B);D.build(gb);
      for(int rep=0;rep<8;rep++){Loop&ga=pick(A);Sym S;S.p[0]=r.next()%3;S.p[1]=(S.p[0]+1+r.next()%2)%3;S.p[2]=3-S.p[0]-S.p[1];for(int a=0;a<3;a++)S.f[a]=r.next()>>63;
        double cm[3];for(int a=0;a<3;a++)cm[S.p[a]]=S.f[a]?-ga.cm[a]:ga.cm[a];double rho=ga.rg+gb.rg,V=4*M_PI/3*rho*rho*rho,dn=(double)ga.L*gb.L/V;
        for(int ty=0;ty<2;ty++){double y[3]={0,0,0};if(ty==0){double c=2*r.u()-1,ph=2*M_PI*r.u(),s=sqrt(1-c*c),R=rho*cbrt(r.u());y[0]=R*s*cos(ph);y[1]=R*s*sin(ph);y[2]=R*c;}
          int sh[3];for(int a=0;a<3;a++)sh[a]=(int)floor(gb.cm[a]+0.5+y[a]-cm[a]+r.u());
          double l=linking(ga,S,sh,D);Acc&a=(ty?C:U)[gr];a.n++;a.l2+=l*l;a.z+=l==0;a.l1+=fabs(l);a.l4+=l*l*l*l;a.v+=dn;
          if(ty==0){int M=contacts(ga,S,sh,D);a.M+=M;int h=M<=4?M:std::min(11,5+(int)floor(log2(M/5.)));hn[h]++;hl[h]+=l*l;hz[h]+=l==0;}}
        np++;}}
    auto stat=[&](std::vector<Acc>&X,auto f){double m=0,q=0;for(auto&a:X){double x=f(a);m+=x;q+=x*x;}m/=G;q=sqrt(std::max(0.,q/G-m*m)/(G-1));return std::pair<double,double>(m,q);};
    printf("BIN %d loops %zu %zu pairs %ld <L> %.0f <Rg> %.2f freecorner/L %.4f time %.0f\n",b,A.size(),B.size(),np,mL,mR,fcd,std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
    for(int ty=0;ty<2;ty++){auto&X=ty?C:U;auto l2=stat(X,[](Acc&a){return a.l2/a.n;}),z=stat(X,[](Acc&a){return a.z/a.n;}),l1=stat(X,[](Acc&a){return a.l1/a.n;}),l4=stat(X,[](Acc&a){return a.l4/a.n;}),M=stat(X,[](Acc&a){return a.M/a.n;}),v=stat(X,[](Acc&a){return a.v/a.n;}),ra=stat(X,[](Acc&a){return a.l2/std::max(a.M,1.);});
      printf("  %s E[lk^2] %.5f +- %.5f  P(lk=0) %.5f +- %.5f  E|lk| %.4f  E lk^4 %.3f  E[M] %.4f +- %.4f  E[LL'/V] %.4f  E[lk^2]/E[M] %.4f +- %.4f\n",ty?"concentric":"overlap   ",l2.first,l2.second,z.first,z.second,l1.first,l4.first,M.first,M.second,v.first,ty?0:ra.first,ty?0:ra.second);}
    printf("  by M:");for(int h=0;h<12;h++)if(hn[h]>50)printf(" [%s%d n=%.0f lk2=%.3f P0=%.3f]",h<=4?"":">=",h<=4?h:(int)ceil(5*pow(2.,h-5)),hn[h],hl[h]/hn[h],hz[h]/hn[h]);printf("\n  S(k)/L k=pi*2^-q:");for(int q=0;q<NK;q++)printf(" %.4f",Sk[q]/nS);printf("\n");fflush(stdout);}
}
