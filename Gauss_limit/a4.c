// Conway a4 on a fixed curve, by Chmutov-Khoury-Rossi (one-component ascending 4-subdiagrams).
// a4 = sum_B [B one comp] prod_{i in B} eps_i (1+eps_i*q_i^B)/2 , q_i^B = tau_i*(required d) ; expand in eps.
// stdin: n, then n lines: s t tau eps (s<t integer positions 0..2n-1)
// out: a4 exact, W-prediction 2^-4 sum det(B) eps^4, c_empty, sum|c_i|, sum|c_ij|, sum|c_ijk|
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
int main(){int n;if(scanf("%d",&n)!=1)return 1;int*s=malloc(4*n),*t=malloc(4*n),*T=malloc(4*n),*e=malloc(4*n);
 for(int i=0;i<n;i++)scanf("%d%d%d%d",s+i,t+i,T+i,e+i);
 // sort by s
 for(int i=1;i<n;i++)for(int j=i;j&&s[j]<s[j-1];j--){int x;
  #define SW(a) x=a[j];a[j]=a[j-1];a[j-1]=x;
  SW(s)SW(t)SW(T)SW(e)}
 int*c2=calloc((size_t)n*n,4),*c1=calloc(n,4);int*c3=n<=420?calloc((size_t)n*n*n,4):0;
 long c0=0,pred=0,a4=0;
 // table: order type of 4 chords -> code by ranks of t's among s's; compute on the fly with cache
 static signed char tab[1<<18][5];static char have[1<<18];
 for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=b+1;c<n;c++)for(int d=c+1;d<n;d++){
  int id[4]={a,b,c,d};
  // code: for each chord i number of s_j<t_i (0..4 =>  minus) and pairwise order of t's
  int ta=t[a],tb=t[b],tc=t[c],td=t[d];
  int k=(ta>s[b])+(ta>s[c])+(ta>s[d]);k=k*3+(tb>s[c])+(tb>s[d]);k=k*2+(tc>s[d]);
  k=k*64+((ta<tb)|(ta<tc)<<1|(ta<td)<<2|(tb<tc)<<3|(tb<td)<<4|(tc<td)<<5);
  if(!have[k]){have[k]=1;int p[8],pos[8],m=0;for(int i=0;i<4;i++){p[m++]=s[id[i]];p[m++]=t[id[i]];}
   int r[8];for(int i=0;i<8;i++){r[i]=0;for(int j=0;j<8;j++)r[i]+=p[j]<p[i];pos[r[i]]=i;}
   // walk: at arrival to passage x jump to partner, continue
   int x=0,cnt=0;int first[4]={0,0,0,0};
   do{int y=pos[x];int ch=y>>1;if(!first[ch])first[ch]=(y&1)?-1:1; // arrives first at s (1) or at t (-1)
     x=(r[y^1]+1)%8;cnt++;}while(x!=0&&cnt<9);
   tab[k][0]=(cnt==8);for(int i=0;i<4;i++)tab[k][i+1]=first[i];}
  if(!tab[k][0])continue;
  // ascending: arrives first at UNDER passage: arrival at s first => under at s => d=-1
  int q[4],E[4];for(int i=0;i<4;i++){q[i]=-tab[k][i+1]*T[id[i]];E[i]=e[id[i]];}
  pred+=E[0]*E[1]*E[2]*E[3]; if(q[0]==E[0]&&q[1]==E[1]&&q[2]==E[2]&&q[3]==E[3])a4+=E[0]*E[1]*E[2]*E[3];
  int Q=q[0]*q[1]*q[2]*q[3];c0+=Q;
  for(int i=0;i<4;i++){c1[id[i]]+=Q*q[i];for(int j=i+1;j<4;j++)c2[id[i]*n+id[j]]+=Q*q[i]*q[j];}
  if(c3)for(int i=0;i<4;i++){int u[3],m=0;for(int j=0;j<4;j++)if(j!=i)u[m++]=id[j];c3[((size_t)u[0]*n+u[1])*n+u[2]]+=q[i];}
 }
 double S1=0,S2=0,S3=0;for(int i=0;i<n;i++)S1+=abs(c1[i]);for(long i=0;i<(long)n*n;i++)S2+=abs(c2[i]);if(c3)for(long i=0;i<(long)n*n*n;i++)S3+=abs(c3[i]);
 printf("%d %ld %.4f %.4f %.4f %.4f %.4f\n",n,a4,pred/16.,c0/16.,S1/16,S2/16,c3?S3/16:-1);}
