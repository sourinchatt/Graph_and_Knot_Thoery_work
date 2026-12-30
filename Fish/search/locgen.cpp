// Localizing data: for each labelled type sigma on t roots (canonical form) and flags of size f with 2f-t+1 <= V,
// counts over all V! orderings of each V-vertex signed graph H:  roots p[0..t-1], extension 1 = p[t..f-1], extension 2 = p[f..2f-t-1], extra vertex z = p[2f-t].
// Output per entry (flag i, flag j, graph h, count with z negative, count of all).  Also linear rows: for each (V-1)-vertex graph L, counts of orderings whose first V-1 vertices induce L,
// with the last vertex negative, and in total.   usage: locgen V out
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
#include <array>
#include <algorithm>
#include <numeric>
#include <string>
using namespace std; typedef vector<int> vi;
int V; int E[8][8];
static inline int col(int G,int v){return G>>v&1;} static inline int edg(int G,int a,int b){return G>>(V+E[a][b])&1;}
static int code(int G,const int*vs,int n){int c=0,k=0;for(int i=0;i<n;i++)c|=col(G,vs[i])<<k++;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)c|=edg(G,vs[i],vs[j])<<k++;return c;}
static int canon(int G,vi vs,int fixed){sort(vs.begin()+fixed,vs.end());int b=1<<30;do b=min(b,code(G,vs.data(),vs.size()));while(next_permutation(vs.begin()+fixed,vs.end()));return b;}
int main(int c,char**v){ V=atoi(v[1]); int k=0;for(int a=0;a<V;a++)for(int b=a+1;b<V;b++)E[a][b]=E[b][a]=k++; int nb=V+k; vector<int> can(1<<nb,-1); vi H; vi all(V);iota(all.begin(),all.end(),0);
 for(int m=0;m<1<<nb;m++) if(can[m]<0){ H.push_back(m); vi p=all; do{ can[code(m,p.data(),V)]=m; }while(next_permutation(p.begin(),p.end())); }
 int N=H.size(); vector<array<int,2>> TF; for(int t=0;t<V;t++)for(int f=t+1;2*f-t+1<=V;f++)TF.push_back({t,f});
 map<array<int,3>,map<array<int,3>,array<long,2>>> ent;   // (t,f,type) -> (i,j,h) -> counts
 map<int,pair<vi,vi>> lin;
 for(int h=0;h<N;h++){ int G=H[h]; vi p=all; do{
   for(auto tf:TF){ int t=tf[0],f=tf[1]; vi root(p.begin(),p.begin()+t); int ty=t?code(G,root.data(),t):0; if(t&&ty!=canon(G,root,0)) continue;
     vi A(p.begin(),p.begin()+f),B=root; for(int i=f;i<2*f-t;i++)B.push_back(p[i]); int z=p[2*f-t]; auto&x=ent[{t,f,ty}][{canon(G,A,t),canon(G,B,t),h}]; x[0]+=!col(G,z); x[1]+=1; }
   vi q(p.begin(),p.begin()+V-1); int L=canon(G,q,0); auto&r=lin[L]; if(r.first.empty()){r.first.assign(N,0);r.second.assign(N,0);} r.first[h]+=!col(G,p[V-1]); r.second[h]+=1;
  }while(next_permutation(p.begin(),p.end())); }
 FILE*o=fopen(v[2],"wb"); auto w=[&](long x){int y=x;fwrite(&y,4,1,o);};
 w(V); w(lin.size()); for(auto&r:lin){w(r.first); for(int x:r.second.first)w(x); for(int x:r.second.second)w(x);}
 w(ent.size()); for(auto&T:ent){ set<int> F; for(auto&x:T.second){F.insert(x.first[0]);F.insert(x.first[1]);} vi fl(F.begin(),F.end()); map<int,int> fx; for(size_t i=0;i<fl.size();i++)fx[fl[i]]=i;
   w(T.first[0]);w(T.first[1]);w(T.first[2]);w(fl.size());for(int x:fl)w(x); w(T.second.size()); for(auto&x:T.second){w(fx[x.first[0]]);w(fx[x.first[1]]);w(x.first[2]);w(x.second[0]);w(x.second[1]);} }
 fclose(o); fprintf(stderr,"V=%d: %d graphs, %zu linear rows, %zu localizing blocks\n",V,N,lin.size(),ent.size()); return 0; }
