// White noise (Corollary 9.7): (1/steps) * sum over erased loops of |j(k)|^2 tends to 2/3 for every wave vector k tried.
// Usage: ./white_noise <seed> <walks> <steps per walk>
// j_mu(k) = sum over loop edges of direction mu of (+-1) exp(i k.x_mid). Also accumulates sum of L over loops (edge balance).
#include "walk.h"
#include <vector>
int main(int ac,char**av){u64 seed=atoll(av[1]);int walks=atoi(av[2]);long steps=atol(av[3]);
  const int NK=6;double K[NK][3]={{M_PI,0,0},{M_PI/2,0,0},{M_PI/4,0,0},{M_PI/8,0,0},{M_PI/2,M_PI/2,0},{M_PI/3,M_PI/5,M_PI/7}};
  const int TB=4096;std::vector<double> cs[NK][3],sn[NK][3];
  for(int q=0;q<NK;q++)for(int m=0;m<3;m++){cs[q][m].resize(2*TB);sn[q][m].resize(2*TB);for(int i=0;i<2*TB;i++){/*coordinate mod TB in half units*/cs[q][m][i]=0;}}
  Walker<6>W(seed);const int NB=26;static double S[NK][NB],C[NB],LL[NB];double tot=0;
  auto f=[&](const u64*v,u32 L){int b=31-__builtin_clz(L);C[b]++;LL[b]+=L;long x0=px(v[0]),y0=py(v[0]),z0=pz(v[0]);
    for(int q=0;q<NK;q++){double re[3]={0,0,0},im[3]={0,0,0};
      double kx=K[q][0],ky=K[q][1],kz=K[q][2];
      // incremental phases would drift for long loops; use sincos every step (6 k vectors only)
      long x=0,y=0,z=0;
      for(u32 i=0;i<L;i++){u64 d=v[i+1<L?i+1:0]-v[i];int a=(d==UX)?0:(d==0-UX)?1:(d==UY)?2:(d==0-UY)?3:(d==UZ)?4:5;int m=a>>1;double s=(a&1)?-1:1;
        double km=K[q][m];double p=kx*x+ky*y+kz*z+s*0.5*km;re[m]+=s*cos(p);im[m]+=s*sin(p);if(m==0)x+=(long)s;else if(m==1)y+=(long)s;else z+=(long)s;}
      double t=0;for(int m=0;m<3;m++)t+=re[m]*re[m]+im[m]*im[m];S[q][b]+=t;}(void)x0;(void)y0;(void)z0;};
  for(int w=0;w<walks;w++)tot+=W.template walk<false>(steps,4,f);
  printf("steps %.3g\n",tot);printf("Lmax    cumulative sum of |j(k)|^2 per step for each k (limit 2/3); the same divided by the length, one bin at a time; share of the steps that belong to loops up to Lmax\n");
  double c[NK]={0},l=0;for(int b=2;b<NB;b++){if(C[b]==0)continue;printf("%9d ",2<<b);for(int q=0;q<NK;q++){c[q]+=S[q][b]/tot;printf(" %.6f",c[q]);}printf("   S/L:");for(int q=0;q<NK;q++)printf(" %.4f",S[q][b]/LL[b]);l+=LL[b]/tot;printf("   share: %.6f\n",l);}}
