/* Second computation of F_max for every row of output/integer_configs.csv, by another method and in 64-bit integers.
   The gains are concave in k, so among m vertices with the same gain an optimal choice with sum K is balanced
   (values floor(K/m), ceil(K/m)).  The program runs over all sums, one per class of vertices
   ({a,b}; inner shared; single with j = 0,1,2,3).  Everything is multiplied by SC = 4*lcm(1..16).
   gcc -O2 -o max_F_independent max_F_independent.c && ./max_F_independent < output/integer_configs.csv */
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
#define SC (4LL*720720)
static ll r2(int d){ return SC/2-SC/d; }                      /* SC*(1/2-1/d) */
static ll gain(int cl,int k){ return cl==0? r2(4+k) : r2(1+cl+k)/2; } /* cl 0: shared; cl 1..4: single, j=cl-1 */
static int m[5],O; static ll best;
static void go(int cl,int left,ll val){
  if(cl==5){ if(val>best)best=val; return; }
  if(!m[cl]){ go(cl+1,left,val); return; }
  int w=cl==0?2:1;
  for(int K=0;K<=m[cl]*O&&w*K<=left;K++){ int q=K/m[cl],r=K%m[cl];
    go(cl+1,left-w*K,val+(m[cl]-r)*gain(cl,q)+(r?r*gain(cl,q+1):0)); } }
int main(void){ static char line[4096]; int rows=0,diff=0,viol=0; if(!fgets(line,sizeof line,stdin))return 1;
  while(fgets(line,sizeof line,stdin)){ int N,t,D,S,o,p,j[4],n=0; char types[1024]; ll num,den=1;
    if(sscanf(line,"%d,%d,%d,%d,%d,%d,\"%[^\"]\",%n",&N,&t,&D,&S,&o,&p,types,&n)!=7||!n) return printf("parse error %s",line),1;
    char*q=line+n; if(sscanf(q,"%d %d %d %d,%lld/%lld",j,j+1,j+2,j+3,&num,&den)<5) return 1;
    /* recompute everything from N and the types only */
    int tt=0,ss=0,simple=1; m[0]=m[1]=m[2]=m[3]=m[4]=0;
    for(char*c=types;*c;){ int l,h,k; sscanf(c,"%d,%d%n",&l,&h,&k); c+=k; while(*c==' ')c++;
      tt++; ss+=l+h; if(l!=0||h!=1)simple=0; m[1+(h>3?3:h)]+=l; m[1+(l>3?3:l)]+=h; }
    O=N-1-tt-ss; m[0]=tt-1; int B=(simple?5:6)*O; best=0;
    if(O!=o||tt-1!=D||ss!=S) return printf("inconsistent row %s",line),1;
    for(int x=0;x<=O;x++)for(int y=0;x+y<=O;y++) if(2*(x+y)<=B) go(0,B-2*(x+y),(r2(3+x)+r2(3+y))/2*3);
    rows++; diff+= best*den!=num*SC; viol+= 11*best>=2*N*SC; }
  printf("rows %d, different from file %d, violations of F < 2N/11: %d\n",rows,diff,viol); return diff||viol; }
