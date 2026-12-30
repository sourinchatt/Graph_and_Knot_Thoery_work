// Signed graphs (2-coloured graphs) on V vertices up to isomorphism and all coefficients of the flag relaxation, as exact integers (times V!).
// Encoding of a signed graph on ordered vertices v_0..v_{n-1}: bits 0..n-1 = colours (1 = plus), then edges in lexicographic order of pairs.
// usage: flaggen V out.bin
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
int main(int c,char**v){ if(c!=3){fprintf(stderr,"usage: flaggen V out\n");return 1;} V=atoi(v[1]); if(V<4||V>6){fprintf(stderr,"V must be 4..6\n");return 1;}
 int k=0;for(int a=0;a<V;a++)for(int b=a+1;b<V;b++)E[a][b]=E[b][a]=k++; int nb=V+k; vector<int> can(1<<nb,-1); vi H; vi all(V);iota(all.begin(),all.end(),0);
 for(int m=0;m<1<<nb;m++) if(can[m]<0){ H.push_back(m); vi p=all; do{ can[code(m,p.data(),V)]=m; }while(next_permutation(p.begin(),p.end())); }   // m is the least code of its orbit
 int N=H.size(); long fact=1;for(int i=2;i<=V;i++)fact*=i; fprintf(stderr,"V=%d: %d signed graphs\n",V,N);
 map<int,int> ix;for(int i=0;i<N;i++)ix[H[i]]=i;
 vector<int> obj(N,0); map<int,pair<vi,vi>> R; vector<map<int,map<array<int,3>,int>>> ent(V);
 auto trip=[&](int G,int a,int b,int d){int s=(col(G,a)+col(G,b)+col(G,d))%2?1:-1;int e=edg(G,a,b)+edg(G,a,d)+edg(G,b,d);return s*max(e-1,0);};
 for(int h=0;h<N;h++){ int G=H[h]; vi p=all; do{ obj[h]+=trip(G,p[0],p[1],p[2]);
   vi q(p.begin(),p.begin()+V-2); int L=canon(G,q,0); auto&r=R[L]; if(r.first.empty()){r.first.assign(N,0);r.second.assign(N,0);} r.first[h]++; r.second[h]+=(col(G,p[V-2])==col(G,p[V-1])?1:-1)*edg(G,p[V-2],p[V-1]);
   for(int t=V%2;t<=V-2;t+=2){ int f=(V+t)/2; vi root(p.begin(),p.begin()+t); int ty=t?code(G,root.data(),t):0; if(t&&ty!=canon(G,root,0)) continue; vi A(p.begin(),p.begin()+f),B=root; for(int i=f;i<V;i++)B.push_back(p[i]); ent[t][ty][{canon(G,A,t),canon(G,B,t),h}]++; }
  }while(next_permutation(p.begin(),p.end())); }
 FILE*o=fopen(v[2],"wb"); auto w=[&](int x){fwrite(&x,4,1,o);}; auto wv=[&](const vi&x){w(x.size());fwrite(x.data(),4,x.size(),o);};
 w(V);w((int)fact);wv(H);wv(obj); w(R.size()); for(auto&r:R){w(r.first);wv(r.second.first);wv(r.second.second);}
 int nbk=0;for(int t=0;t<V;t++)nbk+=ent[t].size(); w(nbk); for(int t=0;t<V;t++)for(auto&T:ent[t]){ set<int> F;for(auto&x:T.second){F.insert(x.first[0]);F.insert(x.first[1]);} vi fl(F.begin(),F.end()); map<int,int> fx;for(size_t i=0;i<fl.size();i++)fx[fl[i]]=i;
   w(t);w((V+t)/2);w(T.first);wv(fl); vi e;for(auto&x:T.second){e.push_back(fx[x.first[0]]);e.push_back(fx[x.first[1]]);e.push_back(x.first[2]);e.push_back(x.second);} wv(e); }
 fclose(o); 
 FILE*g=fopen((string(v[2])+".can").c_str(),"wb"); fwrite(can.data(),4,can.size(),g); fclose(g); return 0; }
