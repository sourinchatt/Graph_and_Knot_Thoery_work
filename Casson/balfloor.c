// balanced diagrams (planar or not): is -v2 <= floor(c+/2)floor(c-/2)? Prints first violations and table of maxima of -v2.
#include <stdio.h>
#include <string.h>
int main(int argc,char**argv){char w[64],t[64],line[256];
 for(int f=1;f<argc;f++){FILE*F=fopen(argv[f],"r");long curves=0,viol=0;static int mx[16][16];memset(mx,0,sizeof mx);int N=0;
 while(fgets(line,256,F)){int n;if(sscanf(line,"%d %63s %63s",&n,w,t)!=3)continue;N=n;curves++;
  int s[16],e[16];for(int i=0;i<n;i++)s[i]=-1;for(int p=0;p<2*n;p++){int c=w[p]-'a';if(s[c]<0)s[c]=p;else e[c]=p;}
  int nb[16]={0},Et=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(s[a]<s[b]&&s[b]<e[a]&&e[a]<e[b]){nb[a]|=1<<b;nb[b]|=1<<a;Et+=(t[a]==t[b])?1:-1;}
  int m=0,E=0;for(int a=0;a<n;a++)E+=__builtin_popcount(nb[a]);E/=2;
  for(long k=0;;k++){int cp=__builtin_popcount(m),cm=n-cp;int T=(Et-E)/2; /* T=-2v2 */
   if(T>mx[cp][cm])mx[cp][cm]=T;
   if(T>2*(cp/2)*(cm/2)){viol++;if(viol<=6){printf("VIOL %s %s eps=",w,t);for(int i=0;i<n;i++)putchar(m>>i&1?'+':'-');printf(" T=%d bound=%d\n",T,2*(cp/2)*(cm/2));}}
   if(k+1==1L<<n)break;int i=__builtin_ctzl(k+1);int d=__builtin_popcount(nb[i]),same=(m>>i&1)?__builtin_popcount(nb[i]&m):d-__builtin_popcount(nb[i]&m);E-=2*(same-(d-same));m^=1<<i;}}
  fclose(F);printf("%s n=%d: %ld diagrams, viol %ld; max T/bound:",argv[f],N,curves,viol);for(int p=0;p<=N/2;p++)printf(" (%d,%d):%d/%d",p,N-p,mx[p][N-p],2*(p/2)*((N-p)/2));printf("\n");}
 return 0;}
