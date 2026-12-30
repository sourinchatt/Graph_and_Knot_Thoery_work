// Checks, for all prime plane curves in a file and ALL splittings P|Q with |P| odd: Z=cq+4v2=e(F)-E_tau, component claims, e(F) lower bounds,
// congruence Z=n-1 (both odd) / Z=q (|Q| even) mod 4, and the final bound when E_tau<=1 (<=2).
#include <stdio.h>
#include <string.h>
#define pc __builtin_popcount
int main(int argc,char**argv){char w[64],t[64],line[256];for(int fi=1;fi<argc;fi++){FILE*F=fopen(argv[fi],"r");int n=0;long cu=0,pr=0,k3=0,tight=0;int mxE=-99;
 while(fgets(line,256,F)){if(sscanf(line,"%d %63s %63s",&n,w,t)!=3)continue;cu++;
  int s[16],e[16];for(int i=0;i<n;i++)s[i]=-1;for(int p=0;p<2*n;p++){int c=w[p]-'a';if(s[c]<0)s[c]=p;else e[c]=p;}
  int nb[16]={0},Et=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(s[a]<s[b]&&s[b]<e[a]&&e[a]<e[b]){nb[a]|=1<<b;nb[b]|=1<<a;Et+=t[a]==t[b]?1:-1;}
  if(Et>mxE)mxE=Et;int all=(1<<n)-1;
  for(int a=0;a<n;a++)for(int b=0;b<a;b++)if(!(nb[a]>>b&1)&&(pc(nb[a]&nb[b])&1)){puts("GAUSS FAIL");return 1;}
  for(int P=1;P<=all;P++){int c=pc(P),q=n-c;if(!(c&1)||q==0)continue;int Q=all&~P,f[16],eF=0;pr++;
   for(int a=0;a<n;a++){f[a]=nb[a]^((P>>a&1)?Q:P);eF+=pc(f[a]);}eF/=2;
   int v4=0;for(int a=0;a<n;a++){int me=(P>>a&1)?P:Q;v4+=pc(nb[a]&me)-pc(nb[a]&~me);}v4=v4/2-Et;if(v4%4){puts("v2");return 1;}
   int Z=c*q+v4;if(Z!=eF-Et){puts("Z FAIL");return 1;}
   int seen=0,k=0,kQ=0,kP=0;for(int a=0;a<n;a++)if(!(seen>>a&1)){k++;int fr=1<<a,C=0;while(fr){int v=__builtin_ctz(fr);fr&=fr-1;C|=1<<v;fr|=f[v]&~C;}seen|=C;kQ+=!!(C&Q);kP+=!!(C&P);}
   if(kQ>2){puts("kQ");return 1;}
   if(q&1){if(kP>2||k>3||eF<n-3||((Z-n+1)&3)){puts("ODD FAIL");return 1;}k3+=k==3;if(Et<=1&&Z<n-1){puts("B");return 1;}tight+=Z==n-1;}
   else{if(eF<q-1||((Z-q)&3)){puts("EVEN FAIL");return 1;}if(Et<=2&&Z<q){puts("B");return 1;}tight+=Z==q;}
   if(-v4/4>(c/2)*(q/2)){puts("CONJ FAIL");return 1;}
  }}fclose(F);printf("n=%d curves %ld pairs %ld OK; max E_tau %d; k=3 cases %ld; equality %ld\n",n,cu,pr,mxE,k3,tight);}}
