/* Brute-force test of the path lemmas of Section 4 (order, chords, window, cross edges, no common neighbour),
   of the potential used in the level lemma, of the degree formulas, the incidence bound and R(Q) <= F.
   For a block (Q;a,b) with a,b not separated by a bridge it finds the minimum total length T of two edge-disjoint
   a-b paths (min-cost flow), lists ALL pairs of edge-disjoint simple a-b paths of total length T, and tests each pair.
     ./check_lemmas list [slack] < graphs.g6          every unordered pair {a,b} of every listed graph
     ./check_lemmas random SEED COUNT NMIN NMAX [slack]   random "thick line" graphs, terminals first/last vertex
   slack > 0 is a control: it tests pairs of total length T+slack, which are not minimum; there the lemmas must fail
   sometimes, which shows that the test can detect a failure (the order lemma can fail only for slack >= 3).
   gcc -O2 -o check_lemmas check_lemmas.c -lm
   The path statements are integer checks; R(Q) <= F and F < 2N/11 (N >= 9, case iii) use double precision. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define V 26
typedef unsigned long long u64; typedef long long ll;
static int n,A[V][V],a,b,T,slackT; static int on[V][V]; /* on[u][v]: 1 or 2 = edge of path 1 or 2 */
static int P[3][V],len[3],pos[3][V]; static double Rval; static int caseiii;
static ll blocks,pairs,capped,cur,CAP=200000;
static ll bad[13],seen[13]; static const char*nm[13]={"order of shared vertices","every segment has a single vertex","chords","window of three",
 "cross edges stay in segment","cross edges window","no common neighbour","degree formulas","incidence bound","R(Q)<=F","F<2N/11 (N>=9)","segment exchange","potential: at most 2 path vertices per level"};
static u64 rs; static double rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (rs>>11)/9007199254740992.0; }
static void dist_to(int t,int avoid,int*d){ int q[V],h=0,e=0; for(int i=0;i<n;i++)d[i]=999; d[t]=0;q[e++]=t;
  while(h<e){int u=q[h++]; for(int v=0;v<n;v++) if(A[u][v]&&!(avoid&&on[u][v])&&d[v]==999){d[v]=d[u]+1;q[e++]=v;}} }
static int mincost(void){ int f[V][V]={{0}},tot=0; /* two augmentations, Bellman-Ford */
  for(int r=0;r<2;r++){ int d[V],p[V]; for(int i=0;i<n;i++)d[i]=999; d[a]=0;
    for(int it=0;it<n;it++)for(int u=0;u<n;u++)if(d[u]<999)for(int v=0;v<n;v++)if(A[u][v]&&!f[u][v]){int c=f[v][u]?-1:1; if(d[u]+c<d[v]){d[v]=d[u]+c;p[v]=u;}}
    if(d[b]==999)return -1; tot+=d[b]; for(int v=b;v!=a;v=p[v]){int u=p[v]; if(f[v][u])f[v][u]=0; else f[u][v]=1;} } return tot; }
static double resistance(int*d){ double L[V][V+1]; int id[V]={0},m=0; double r[V]; for(int v=0;v<n;v++)r[v]=.5-1./d[v];
  int c[V]={0}; for(int v=0;v<n;v++)c[v]=v; for(int x=0;x<n;x++)for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(A[u][v]&&d[u]==2&&d[v]==2&&c[u]>c[v])c[u]=c[v];
  if(c[a]==c[b])return r[a]+r[b]; for(int v=0;v<n;v++)id[v]=-1; for(int v=0;v<n;v++)if(c[v]==v&&v!=c[b])id[v]=m++;
  memset(L,0,sizeof L); for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(A[u][v]&&c[u]!=c[v]&&c[u]!=c[b]){double g=1/(r[u]+r[v]);int i=id[c[u]];L[i][i]+=g;if(c[v]!=c[b])L[i][id[c[v]]]-=g;}
  int s=id[c[a]]; for(int i=0;i<m;i++)L[i][m]=i==s; for(int i=0;i<m;i++){int q=i;for(int k=i;k<m;k++)if(fabs(L[k][i])>fabs(L[q][i]))q=k;
    for(int l=0;l<=m;l++){double t=L[i][l];L[i][l]=L[q][l];L[q][l]=t;} for(int k=0;k<m;k++)if(k!=i){double f=L[k][i]/L[i][i];for(int l=i;l<=m;l++)L[k][l]-=f*L[i][l];}}
  return r[a]+r[b]+L[s][m]/L[s][s]; }
#define TEST(i,c) do{seen[i]++; if(!(c))bad[i]++;}while(0)
static void test_potential(void){ /* shortest distances in the residual digraph of the flow (P1,P2) */
  int h[V]={0},ch=1; char arc[V][V]; for(int u=0;u<n;u++)for(int v=0;v<n;v++)arc[u][v]=A[u][v]&&!on[u][v]?1:0;
  for(int q=1;q<=2;q++)for(int i=0;i<len[q];i++)arc[P[q][i+1]][P[q][i]]=-1;
  for(int it=0;it<=n&&ch;it++){ch=0;for(int u=0;u<n;u++)for(int v=0;v<n;v++)if(arc[u][v]&&h[u]+arc[u][v]<h[v]){h[v]=h[u]+arc[u][v];ch=1;}}
  int ok=!ch; for(int x=-V;x<=V;x++){int c=0;for(int v=0;v<n;v++)c+=(pos[1][v]>=0||pos[2][v]>=0)&&h[v]==x; ok&=c<=2;} TEST(12,ok); }
static void test_pair(void){ pairs++; test_potential();
  int sh[V],t=-1,seg[V],ok=1; for(int v=0;v<n;v++)seg[v]=-1;
  int last=-1; for(int i=0;i<=len[1];i++){int v=P[1][i]; if(pos[2][v]>=0){ if(pos[2][v]<=last)ok=0; last=pos[2][v]; sh[++t]=v; }}
  TEST(0,ok); if(!ok)return; /* later statements presuppose the segment structure */
  int l[3][V]; for(int i=1;i<=t;i++){ for(int q=1;q<=2;q++){ l[q][i]=pos[q][sh[i]]-pos[q][sh[i-1]]-1; for(int x=pos[q][sh[i-1]]+1;x<pos[q][sh[i]];x++)seg[P[q][x]]=i; } TEST(1,l[1][i]+l[2][i]>=1); }
  /* choose sides: exchange segments so that path 1 has the fewer single vertices */
  for(int i=1;i<=t;i++) if(l[1][i]>l[2][i]) goto exchange;
  goto go;
exchange:{ int N1[V],N2[V],x1=0,x2=0; for(int i=1;i<=t;i++){int q=l[1][i]<=l[2][i]?1:2;
      for(int x=pos[q][sh[i-1]];x<pos[q][sh[i]];x++)N1[x1++]=P[q][x]; for(int x=pos[3-q][sh[i-1]];x<pos[3-q][sh[i]];x++)N2[x2++]=P[3-q][x];} N1[x1]=N2[x2]=b;
    int s1[V]={0},s2[V]={0},good=x1+x2==len[1]+len[2]; for(int i=0;i<=x1;i++)good&=!s1[N1[i]]++; for(int i=0;i<=x2;i++)good&=!s2[N2[i]]++;
    for(int i=0;i<x1;i++)good&=A[N1[i]][N1[i+1]]; for(int i=0;i<x2;i++)good&=A[N2[i]][N2[i+1]]; TEST(11,good);
    /* the exchanged pair is itself in the list of minimum pairs and is tested there; do not count F twice */
    }
go:;
  for(int u=0;u<n;u++)for(int v=0;v<u;v++)if(A[u][v]&&!on[u][v]){ for(int q=1;q<=2;q++) if(pos[q][u]>=0||pos[q][v]>=0) TEST(2,!(pos[q][u]>=0&&pos[q][v]>=0)); }
  int inc=0,O=0,k[V]={0},j[V]={0};
  for(int w=0;w<n;w++)if(pos[1][w]<0&&pos[2][w]<0){ O++; for(int q=1;q<=2;q++){int lo=99,hi=-1,c=0;for(int v=0;v<n;v++)if(A[w][v]&&pos[q][v]>=0){c++;if(pos[q][v]<lo)lo=pos[q][v];if(pos[q][v]>hi)hi=pos[q][v];} if(c>=2)TEST(3,hi-lo<=2); inc+=c;}
    for(int v=0;v<n;v++)if(A[w][v])k[v]++; if(caseiii&&(A[w][a]||A[w][b]))TEST(6,!(A[w][a]&&A[w][b])); }
  for(int q=1;q<=2;q++)for(int i=0;i<=len[q];i++){int s=P[q][i]; if(pos[3-q][s]>=0)continue; int lo=99,hi=-1;
    for(int v=0;v<n;v++)if(A[s][v]&&!on[s][v]&&(pos[1][v]>=0||pos[2][v]>=0)){ j[s]++; TEST(4,pos[3-q][v]>=0&&seg[v]==seg[s]); if(pos[3-q][v]>=0){if(pos[3-q][v]<lo)lo=pos[3-q][v];if(pos[3-q][v]>hi)hi=pos[3-q][v];} }
    if(j[s]>=2)TEST(5,hi-lo<=2); }
  int d[V],S=0; double F=0; for(int v=0;v<n;v++){d[v]=(v==a)+(v==b);for(int u=0;u<n;u++)d[v]+=A[u][v];}
  int all01=1; for(int i=1;i<=t;i++)if(l[1][i]+l[2][i]!=1)all01=0;
  for(int v=0;v<n;v++){double r=.5-1./d[v]; if(v==a||v==b){TEST(7,d[v]==3+k[v]);F+=1.5*r;} else if(pos[1][v]>=0&&pos[2][v]>=0){TEST(7,d[v]==4+k[v]);F+=r;}
    else if(pos[1][v]>=0||pos[2][v]>=0){int q=pos[1][v]>=0?1:2,o=l[3-q][seg[v]];S++;TEST(7,d[v]==2+j[v]+k[v]&&j[v]<=(o<3?o:3));F+=.5*r;}}
  /* with all types (0,1) the bound 5 needs the long sides on one path */
  int longone=1; for(int i=1;i<=t;i++)if(l[1][i]>l[2][i])longone=0;
  TEST(8,inc<=(all01&&longone?5:6)*O);
  TEST(9,Rval<=F+1e-9); if(caseiii&&n>=9)TEST(10,F<2.*n/11);
  if(n!=2+t-1+S+O){printf("count error\n");exit(1);} }
static void dfs(int q,int u,int rem,int*D){ if(cur>=CAP)return;
  P[q][len[q]]=u; pos[q][u]=len[q];
  if(u==b){ if(q==1){ int D2[V]; int r=T+slackT-len[1]; dist_to(b,1,D2); len[2]=0; if(D2[a]<=r)dfs(2,a,r,D2); }
            else if(rem==0){cur++;test_pair();} }
  else for(int v=0;v<n;v++)if(A[u][v]&&!on[u][v]&&pos[q][v]<0&&D[v]+1<=rem){ on[u][v]=on[v][u]=q; len[q]++; dfs(q,v,rem-1,D); len[q]--; on[u][v]=on[v][u]=0; }
  pos[q][u]=-1; }
static void block(void){ T=mincost(); if(T<0)return; blocks++; int d[V]; for(int v=0;v<n;v++){d[v]=(v==a)+(v==b);for(int u=0;u<n;u++)d[v]+=A[u][v];}
  Rval=resistance(d); int cn=0; for(int v=0;v<n;v++)cn+=A[a][v]&&A[b][v]; caseiii=!A[a][b]&&cn<2;
  int D[V]; memset(on,0,sizeof on); memset(pos,-1,sizeof pos); dist_to(b,0,D); cur=0; len[1]=0; if(D[a]<=(T+slackT)/2)dfs(1,a,(T+slackT)/2,D); if(cur>=CAP)capped++; }
/* note: path 1 may be shorter than the allowed (T+slack)/2; path 2 takes the rest, so |P1|<=|P2| and all pairs are listed */
static int degok(void){ for(int v=0;v<n;v++){int d=(v==a)+(v==b);for(int u=0;u<n;u++)d+=A[u][v]; if(d<2)return 0;} int s[V]; dist_to(a,0,s); for(int v=0;v<n;v++)if(s[v]==999)return 0; return 1; }
int main(int c,char**g){ if(c<2)return 1;
  if(!strcmp(g[1],"list")){ slackT=c>2?atoi(g[2]):0; char s[64]; while(scanf("%63s",s)==1){ n=s[0]-63; memset(A,0,sizeof A); int k=0; for(int j=1;j<n;j++)for(int i=0;i<j;i++,k++)A[i][j]=A[j][i]=(s[1+k/6]-63)>>(5-k%6)&1;
      for(a=0;a<n;a++)for(b=a+1;b<n;b++)block(); } }
  else { rs=strtoull(g[2],0,10)*0x9E3779B97F4A7C15ULL+1; ll cnt=atoll(g[3]); int lo=atoi(g[4]),hi=atoi(g[5]); slackT=c>6?atoi(g[6]):0;
    while(blocks<cnt){ n=lo+(int)(rnd()*(hi-lo+1)); int w=2+(int)(rnd()*4); double p=.25+.6*rnd(),far=rnd()<.3?.02:0; memset(on,0,sizeof on); memset(A,0,sizeof A);
      for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(rnd()<(j-i<=w?p:far))A[i][j]=A[j][i]=1; a=0;b=n-1; if(degok())block(); } }
  printf("blocks %lld, path pairs tested %lld, blocks where the list was cut at %lld pairs: %lld\n",blocks,pairs,CAP,capped);
  ll tb=0; for(int i=0;i<13;i++){printf("  %-44s tested %12lld  failures %lld\n",nm[i],seen[i],bad[i]);tb+=bad[i];} puts(tb?"SOME FAILURES":"ALL PASSED"); return 0; }
