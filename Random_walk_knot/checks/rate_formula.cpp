// Simulation of the formula for r(L), the number of erased loops of length L per step, in the proof of Theorem 3.3, without running the walk of the paper:
// eta = loop-erased walk from 0 to the distance R, and an independent walk from 0 that avoids eta.
// Usage: rate_formula <samples> <R>.  Output: L, r(L), standard error.  L r(L) for L = 4, 6, 8, 10 is known exactly, see identity_check.py; r(2) = 1/6.
#include "knot.h"
#include <cstdio>
#include <unordered_map>
int main(int ac,char**av){Rng r(9);long T=atol(av[1]);int R=atoi(av[2]);static const int D[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
 int W=2*R+3;std::vector<int>e(W*W*W,-1),g(W*W*W,-1);auto id=[&](int x,int y,int z){return ((x+R+1)*W+y+R+1)*W+z+R+1;};
 std::vector<double>s(41,0),s2(41,0);int d;
 for(long t=0;t<T;t++){std::vector<int>p{id(0,0,0)};e[p[0]]=0;int x=0,y=0,z=0;
  while(x*x+y*y+z*z<R*R){do d=r.next()&7;while(d>5);x+=D[d][0];y+=D[d][1];z+=D[d][2];int k=id(x,y,z);if(e[k]>=0){while((int)p.size()>e[k]+1){e[p.back()]=-1;p.pop_back();}}else{e[k]=p.size();p.push_back(k);}}
  std::vector<double>c(41,0);std::vector<int>q{id(0,0,0)};g[q[0]]=0;x=y=z=0;
  while(x*x+y*y+z*z<R*R){do d=r.next()&7;while(d>5);x+=D[d][0];y+=D[d][1];z+=D[d][2];int k=id(x,y,z);if(e[k]>=0)break;
   if(g[k]>=0){while((int)q.size()>g[k]+1){g[q.back()]=-1;q.pop_back();}}else{g[k]=q.size();q.push_back(k);}
   if(abs(x)+abs(y)+abs(z)==1&&q.size()<=40)c[q.size()]+=1./6;}
  for(int k:p)e[k]=-1;for(int k:q)g[k]=-1;for(int L=2;L<=40;L+=2){s[L]+=c[L];s2[L]+=c[L]*c[L];}}
 for(int L=2;L<=40;L+=2)printf("%d %.6f %.6f\n",L,s[L]/T,sqrt((s2[L]/T-s[L]/T*s[L]/T)/T));}
