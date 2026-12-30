// Test of Theorem 5.1: Wilson's algorithm on the 5x5x5 box with wired boundary, law of |g_e| for the central edge e=(222)-(322).
// Usage: tree_law_sampling <number of trees>.  Compare with part 3 of tree_law.py.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
int main(int c,char**a){long T=atol(a[1]);std::mt19937_64 r(7);const int D[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
 std::vector<long>h(200,0);long out=0;int pos[125],idx[125];
 for(long t=0;t<T;t++){for(int i=0;i<125;i++)pos[i]=idx[i]=-1;
  auto run=[&](int x,int y,int z,int*mark,int*stop,int&hit){std::vector<int>p;int v=x*25+y*5+z;hit=-1;if(stop&&stop[v]>=0){hit=v;return p;}p.push_back(v);mark[v]=0;
   while(true){int d;do d=r()>>61;while(d>5);x+=D[d][0];y+=D[d][1];z+=D[d][2];if(x<0||y<0||z<0||x>4||y>4||z>4)return p;v=x*25+y*5+z;
    if(stop&&stop[v]>=0){hit=v;return p;}
    if(mark[v]>=0){while((int)p.size()>mark[v]+1){mark[p.back()]=-1;p.pop_back();}}else{mark[v]=p.size();p.push_back(v);}}};
  int q;run(2,2,2,pos,nullptr,q);auto p=run(3,2,2,idx,pos,q);
  if(q<0){out++;continue;}h[(int)p.size()+pos[q]+1]++;}
 printf("e in T %.6f  cycle through wired vertex %.6f\n",h[2]/(double)T,out/(double)T);
 for(int L=4;L<=10;L+=2){double q=h[L]/(double)T;printf("L=%d %.6f +- %.6f\n",L,q,sqrt(q*(1-q)/T));}}
