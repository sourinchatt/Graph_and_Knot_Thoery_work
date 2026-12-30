/* Completeness check of data/graphs_n3-8_mindeg2.g6 without nauty.
   (1) all listed graphs have connected, min degree >= 2; (2) they are pairwise non-isomorphic (canonical code =
   minimum adjacency code over all n! relabellings); (3) sum of n!/|Aut| over the list equals the number of labelled
   connected graphs on {1..n} with min degree >= 2, counted here by running through all 2^(n(n-1)/2) labelled graphs.
   (1)-(3) together prove that the list has exactly one graph per isomorphism class.
   gcc -O2 -o check_graph_list check_graph_list.c && ./check_graph_list < data/graphs_n3-8_mindeg2.g6 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned int u32; typedef unsigned long long u64;
static int n, id[8][8]; static u32 star[8];
static void setup(int m){ n=m; int k=0; memset(star,0,sizeof star);
  for(int j=1;j<n;j++)for(int i=0;i<j;i++){id[i][j]=id[j][i]=k;star[i]|=1u<<k;star[j]|=1u<<k;k++;} }
static int good(u32 g){ int A[8]={0};
  for(int v=0;v<n;v++) if(__builtin_popcount(g&star[v])<2) return 0;
  for(int j=1;j<n;j++)for(int i=0;i<j;i++) if(g>>id[i][j]&1){A[i]|=1<<j;A[j]|=1<<i;}
  int s=1,o=0; while(s!=o){o=s; for(int v=0;v<n;v++) if(o>>v&1) s|=A[v];} return s==(1<<n)-1; }
static u32 bestc; static u64 cnt; static int p[8]; static int M[8][8];
/* branch over permutations, building the code column by column, most significant column first */
static void rec(int j,u32 code,int used){
  if(j==n){ if(code<bestc){bestc=code;cnt=1;} else if(code==bestc)cnt++; return; }
  for(int v=0;v<n;v++) if(!(used>>v&1)){ u32 c=code; for(int i=0;i<j;i++) c=c<<1|M[p[i]][v];
    int rest=n*(n-1)/2-j*(j+1)/2; if(c>(bestc>>rest)) continue; p[j]=v; rec(j+1,c,used|1<<v); } }
static int cmp(const void*a,const void*b){u32 x=*(u32*)a,y=*(u32*)b;return x<y?-1:x>y;}
int main(void){ static u32 C[9][20000]; int c[9]={0}; u64 lab[9]={0}; char s[64];
  while(scanf("%63s",s)==1){ setup(s[0]-63); u32 g=0; int k=0; memset(M,0,sizeof M);
    for(int j=1;j<n;j++)for(int i=0;i<j;i++,k++) if((s[1+k/6]-63)>>(5-k%6)&1){g|=1u<<k;M[i][j]=M[j][i]=1;}
    if(!good(g)){puts("BAD GRAPH");return 1;}
    bestc=~0u>>(32-n*(n-1)/2); cnt=0; rec(0,0,0); u64 f=1; for(int i=2;i<=n;i++)f*=i;
    C[n][c[n]++]=bestc; lab[n]+=f/cnt; }
  int ok=1;
  for(int m=3;m<=8;m++){ setup(m); u64 L=0; u32 T=1u<<(m*(m-1)/2); for(u32 g=0;g<T;g++) L+=good(g);
    qsort(C[m],c[m],4,cmp); int dup=0; for(int i=1;i<c[m];i++) dup+=C[m][i]==C[m][i-1];
    printf("n=%d classes=%d duplicates=%d sum n!/|Aut|=%llu labelled graphs=%llu %s\n",m,c[m],dup,lab[m],L,(L==lab[m]&&!dup)?"OK":"MISMATCH");
    ok&=(L==lab[m]&&!dup); }
  puts(ok?"LIST COMPLETE":"FAILED"); return !ok; }
