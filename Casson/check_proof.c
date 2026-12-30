// Checks every inequality of the proof (proof.md, Section 2) on balanced diagrams, for ALL partitions A|D.
// Input lines "n word taus ..." (bal*.txt / planar*.txt of ../okuda). Definitions are implemented naively.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n,s[40],t[40],tau[40];
int out(int a,int b){return s[a]<s[b]&&s[b]<t[a]&&t[a]<t[b];} // a->b
int main(int c,char**v){FILE*f=fopen(v[1],"r");char line[400],w[90],ts[60];long nd=0,np=0,tight=0;int mx=-1;int step=c>2?atoi(v[2]):1;long ln=0;
 while(fgets(line,400,f)){ if(ln++%step)continue; if(sscanf(line,"%d %s %s",&n,w,ts)!=3)continue; nd++;
  for(int i=0;i<n;i++)s[i]=-1; for(int i=0;i<2*n;i++){int x=w[i]-'a';if(s[x]<0)s[x]=i;else t[x]=i;}
  int S=0;for(int i=0;i<n;i++){tau[i]=ts[i]=='+'?1:-1;S+=tau[i];}
  if(S<0){S=-S;for(int i=0;i<n;i++)tau[i]=-tau[i];}
  static int O[40][40];for(int a=0;a<n;a++)for(int b=0;b<n;b++)O[a][b]=a!=b&&out(a,b);
  for(int a=0;a<n;a++){int q=0;for(int b=0;b<n;b++)q+=tau[b]*(O[a][b]-O[b][a]);if(q){puts("UNBALANCED INPUT");return 1;}}
  int r=S,k=r/2,E[40]={0};
  {int got=0;for(int x=0;x<2*n&&got<k;x++){for(int a=0;a<n;a++)if(t[a]==x&&tau[a]>0){E[a]=1;got++;}} if(got<k){puts("k too large");return 1;}}
  for(int a=0;a<n;a++)for(int e=0;e<n;e++)if(E[e]&&tau[a]>0&&O[a][e]&&!E[a]){puts("source outside E");return 1;}
  for(unsigned m=0;m<(1u<<n);m++){ np++; // bit=1: A
   int al=0,be=0,ga=0,de=0,T=0,X=0,k1=0,k2=0,L=0,LA=0,LD=0;
   for(int a=0;a<n;a++){int A=m>>a&1;if(tau[a]>0){if(A)al++;else be++;}else{if(A)ga++;else de++;}if(E[a]){if(A)k1++;else k2++;}}
   for(int a=0;a<n;a++)if(m>>a&1)for(int b=0;b<n;b++)if(!(m>>b&1)){int I=O[a][b]|O[b][a];
     if(I)T+=tau[a]*tau[b]; if(O[a][b])X+=tau[a]*tau[b];
     int l=(tau[a]==tau[b])?!I:I; L+=l; if(E[a])LA+=l; if(E[b])LD+=l;}
   int M=al+be,mm=ga+de,x=(al-be)+(ga-de),y=k1-k2;
   if(T!=2*X||T!=al*be+ga*de-L){puts("IDENTITY FAIL");return 1;}
   // step 3: LA >= k1(be-ga)-2#(E_D->E_A),  LD >= k2(al-de)-2#(E_A->E_D)
   int da=0,ad=0;for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(E[a]&&E[b]&&O[a][b]){int A=m>>a&1,B=m>>b&1;if(!A&&B)da++;if(A&&!B)ad++;}
   if(LA<k1*(be-ga)-2*da||LD<k2*(al-de)-2*ad){puts("STEP3 FAIL");return 1;}
   if(L<k1*(be-ga)+k2*(al-de)-2*k1*k2){puts("STEP4 FAIL");return 1;}
   if(2*L<k*(r-k)+y*y-y*x){puts("STEP5 FAIL");return 1;}
   if(8*T>n*n+(n&1)){puts("BOUND FAIL");return 1;}
   if(8*T==n*n)tight++; if(T>mx)mx=T;
  }}
 printf("%s: diagrams %ld, (diagram,partition) pairs %ld, all steps OK, max T=%d, n^2/8=%.3f, equality cases %ld\n",v[1],nd,np,mx,n*n/8.0,tight);}
