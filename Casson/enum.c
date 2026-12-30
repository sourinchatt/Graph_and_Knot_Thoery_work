// Exhaustive enumeration of rooted plane curves (Gauss diagrams + tau) with n crossings.
// Positions 0..2n-1 (base point just before 0). Gauss parity => every chord joins an even and an odd position.
// tau is found by DFS on the balance equations  sum_{a->b} tau_b = sum_{b->a} tau_b, then planarity is
// checked by counting faces of the rotation system (F = n+2).
// mode 0: planar curves.  mode 1: all balanced diagrams (no planarity check).
// For each surviving (diagram, tau) computes M = maxcut(I) - cut_tau(I)  ( = max over crossing choices of -2 v2 ).
// Output: summary; with outfile, one line per curve:  n  word(partner list)  tau  M  maxcut  cut_tau  E_tau
// usage: enum n mode prime_only outfile|-  [onlymax]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 16
static int n, mode, prime_only, onlymax, splitk=0, splitK=1;
static int partner[2*MAXN], chord_of[2*MAXN], S[MAXN], T[MAXN];
static unsigned adj[MAXN], outm[MAXN], inm[MAXN];   // interlacement; a->b ; b->a
static int tau[MAXN];
static long long cnt_match=0, cnt_conn=0, cnt_bal=0, cnt_planar=0;
static int bestM=-1; static long long hist[400];
static FILE *fo=NULL;
static int deg[MAXN];
// balance DFS state
static int psum[MAXN], rem[MAXN];
static int order[MAXN];

static int faces(void){
  int L=2*n; static int rotnext[4*MAXN]; // half-edges: 2i = start of edge i (at pos i), 2i+1 = end of edge i (at pos i+1)
  for(int c=0;c<n;c++){
    int s=S[c],t=T[c];
    int out1=2*s, in1=2*((s-1+L)%L)+1, out2=2*t, in2=2*((t-1+L)%L)+1;
    int r[4];
    if(tau[c]>0){r[0]=out1;r[1]=out2;r[2]=in1;r[3]=in2;} else {r[0]=out1;r[1]=in2;r[2]=in1;r[3]=out2;}
    for(int k=0;k<4;k++) rotnext[r[k]]=r[(k+1)%4];
  }
  static char seen[4*MAXN]; memset(seen,0,4*n);
  int F=0;
  for(int h=0;h<4*n;h++) if(!seen[h]){F++; int x=h; while(!seen[x]){seen[x]=1; x=rotnext[x^1];}}
  return F;
}
static int maxcut(void){ // gray code over 2^(n-1)
  unsigned side=0; int cut=0,best=0;
  for(unsigned g=1; g<(1u<<(n-1)); g++){
    int v=__builtin_ctz(g); // flip vertex v
    unsigned other = side & ~(1u<<v); // vertices on side 1 (excluding v)
    int nb1=__builtin_popcount(adj[v]&other), nb0=__builtin_popcount(adj[v]&~other&((1u<<n)-1)&~(1u<<v));
    if(side>>v&1){ // moving v from 1 to 0
      cut += nb1 - nb0;
    } else cut += nb0 - nb1;
    side ^= 1u<<v;
    if(cut>best)best=cut;
  }
  return best;
}
static void report(void){
  int mc=maxcut();
  int ct=0,Et=0,E=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++) if(adj[a]>>b&1){E++; if(tau[a]!=tau[b])ct++; Et+=tau[a]*tau[b];}
  int M=mc-ct;
  hist[M+200]++;
  if(M>bestM)bestM=M;
  if(fo && (!onlymax || M>=onlymax)){
    fprintf(fo,"%d ",n);
    for(int i=0;i<2*n;i++) fprintf(fo,"%c",'a'+chord_of[i]);
    fprintf(fo," ");
    for(int c=0;c<n;c++) fprintf(fo,"%c",tau[c]>0?'+':'-');
    fprintf(fo," %d %d %d %d\n",M,mc,ct,Et);
  }
}
static void dfs(int k){
  if(k==n){
    cnt_bal++;
    if(mode==0){ if(faces()!=n+2) return; cnt_planar++; }
    report(); return;
  }
  int b=order[k];
  for(int sgn=1; sgn>=-1; sgn-=2){
    if(k==0 && sgn<0) break;            // global mirror symmetry: tau of first chord = +1
    tau[b]=sgn; int ok=1;
    // update equations of neighbours a of b: coefficient +1 if a->b, -1 if b->a
    for(int a=0;a<n;a++) if(adj[a]>>b&1){
      int coef = (outm[a]>>b&1)?1:-1;
      psum[a]+=coef*sgn; rem[a]--;
      int p=psum[a]<0?-psum[a]:psum[a];
      if(p>rem[a] || ((p+rem[a])&1)) ok=0;
    }
    if(ok) dfs(k+1);
    for(int a=0;a<n;a++) if(adj[a]>>b&1){ int coef=(outm[a]>>b&1)?1:-1; psum[a]-=coef*sgn; rem[a]++; }
  }
}
static int connected(void){
  unsigned seen=1, fr=1;
  while(fr){ unsigned nf=0; for(int a=0;a<n;a++) if(fr>>a&1) nf|=adj[a]; nf&=~seen; seen|=nf; fr=nf; }
  return seen==((1u<<n)-1);
}
static void process(void){
  cnt_match++;
  // chords labelled by order of first endpoint
  int lab=0; for(int i=0;i<2*n;i++) chord_of[i]=-1;
  for(int i=0;i<2*n;i++) if(chord_of[i]<0){ chord_of[i]=lab; chord_of[partner[i]]=lab; S[lab]=i; T[lab]=partner[i]; lab++; }
  for(int a=0;a<n;a++){adj[a]=outm[a]=inm[a]=0;}
  for(int a=0;a<n;a++)for(int b=0;b<n;b++) if(a!=b){
    if(S[a]<S[b]&&S[b]<T[a]&&T[a]<T[b]){ outm[a]|=1u<<b; inm[b]|=1u<<a; adj[a]|=1u<<b; adj[b]|=1u<<a; }
  }
  if(prime_only && n>1 && !connected()) return;
  cnt_conn++;
  for(int a=0;a<n;a++){deg[a]=__builtin_popcount(adj[a]); psum[a]=0; rem[a]=deg[a]; if(deg[a]&1) return;}
  // order: BFS from chord 0 to propagate constraints quickly
  unsigned seen=0; int k=0;
  for(int r=0;r<n;r++) if(!(seen>>r&1)){ int q0=k; order[k++]=r; seen|=1u<<r;
     for(int qi=q0; qi<k; qi++){ int a=order[qi]; for(int b=0;b<n;b++) if((adj[a]>>b&1)&&!(seen>>b&1)){seen|=1u<<b; order[k++]=b;} } }
  dfs(0);
}
static int used[2*MAXN];
static void gen(void){
  int x=-1; for(int i=0;i<2*n;i++) if(!used[i]){x=i;break;}
  if(x<0){process();return;}
  used[x]=1;
  for(int y=x+1;y<2*n;y+=2) if(!used[y]){ if(x==0 && ((y/2)%splitK)!=splitk) continue; used[y]=1; partner[x]=y; partner[y]=x; gen(); used[y]=0; }
  used[x]=0;
}
int main(int argc,char**argv){
  n=atoi(argv[1]); mode=atoi(argv[2]); prime_only=atoi(argv[3]);
  if(argc>4 && strcmp(argv[4],"-")) fo=fopen(argv[4],"w");
  onlymax = argc>5? atoi(argv[5]) : 0;
  if(argc>7){ splitk=atoi(argv[6]); splitK=atoi(argv[7]); }
  gen();
  printf("n=%d mode=%d prime_only=%d: matchings %lld, after prime filter %lld, balanced (tau_0=+) %lld, planar %lld\n",
         n,mode,prime_only,cnt_match,cnt_conn,cnt_bal,cnt_planar);
  printf("  max M = maxcut - cut_tau = %d ; bound 2*floor(n^2/16) = %d ; (min v2 = %d)\n", bestM, 2*((n*n)/16), -bestM/2);
  printf("  histogram of M:"); for(int i=0;i<400;i++) if(hist[i]) printf(" %d:%lld",i-200,hist[i]); printf("\n");
  if(fo)fclose(fo);
  return 0;
}
