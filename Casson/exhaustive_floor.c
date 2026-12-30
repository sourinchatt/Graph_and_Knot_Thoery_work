// For every listed prime curve (word, taus) and every choice of crossing signs eps: check v2 >= -floor(c+/2)*floor(c-/2).
// v2 = (E_eps - E_tau)/4.  Gray code over eps.  Also record, for each (c+,c-), the minimum of v2.
#include <stdio.h>
#include <string.h>
int main(int argc,char**argv){char w[64],t[64],line[256];long curves=0,viol=0;static int mn[16][16];memset(mn,0,sizeof mn);int N=0;
 for(int f=1;f<argc;f++){FILE*F=fopen(argv[f],"r");while(fgets(line,256,F)){int n;if(sscanf(line,"%d %63s %63s",&n,w,t)!=3)continue;N=n;curves++;
  int s[16],e[16];for(int i=0;i<n;i++)s[i]=-1;for(int p=0;p<2*n;p++){int c=w[p]-'a';if(s[c]<0)s[c]=p;else e[c]=p;}
  int nb[16]={0},Et=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(s[a]<s[b]&&s[b]<e[a]&&e[a]<e[b]){nb[a]|=1<<b;nb[b]|=1<<a;Et+=(t[a]==t[b])?1:-1;}
  int m=0,E=0;for(int a=0;a<n;a++)E+=__builtin_popcount(nb[a]);E/=2; // all signs minus: every pair +1
  for(long k=0;;k++){int cp=__builtin_popcount(m),cm=n-cp;int v4=E-Et;if(v4%4)return printf("parity error\n"),1;int v=v4/4;if(v<mn[cp][cm])mn[cp][cm]=v;if(v<-(cp/2)*(cm/2))viol++;
   if(k+1==1L<<n)break;int i=__builtin_ctzl(k+1);int d=__builtin_popcount(nb[i]),same=(m>>i&1)?__builtin_popcount(nb[i]&m):d-__builtin_popcount(nb[i]&m);E-=2*(same-(d-same));m^=1<<i;}}
  fclose(F);
  printf("n=%d: %ld rooted curves so far, violations %ld; min v2 by (c+,c-):",N,curves,viol);for(int p=0;p<=N/2;p++)printf(" (%d,%d):%d/%d",p,N-p,mn[p][N-p],-(p/2)*((N-p)/2));printf("\n");}
 return 0;}
