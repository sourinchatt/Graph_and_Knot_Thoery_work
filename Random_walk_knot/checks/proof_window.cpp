// Test for the proof of Theorem 4.3 (longest unknotted loop): if a window of the walk satisfies the conditions (i) and (ii) used there and the past
// misses the ball around the end point, the walk that starts at time 0 erases the predicted loop at the end of the window.
// Usage: proof_window <T> <W> <J> <millions of windows>, for example proof_window 6 3000 3000 100 (half a minute): J steps of the past, then a window of W steps.  FAIL must be 0.

// checks the implication (i)+(ii)+(past misses B(x,T)) => the walk started at time 0 erases gamma at time t
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <unordered_map>
#include <cmath>
using namespace std;
static uint64_t s[2]={88172645463325252ULL,1234567ULL};
static inline uint64_t rot(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(){uint64_t a=s[0],b=s[1],r=a+b;b^=a;s[0]=rot(a,24)^b^(b<<16);s[1]=rot(b,37);return r;}
struct P{int x,y,z;bool operator==(const P&o)const{return x==o.x&&y==o.y&&z==o.z;}};
static inline P add(P a,int d){switch(d){case 0:a.x++;break;case 1:a.x--;break;case 2:a.y++;break;case 3:a.y--;break;case 4:a.z++;break;default:a.z--;}return a;}
static inline uint64_t key(P a){return ((uint64_t)(a.x+(1<<20))<<42)|((uint64_t)(a.y+(1<<20))<<21)|(uint64_t)(a.z+(1<<20));}
vector<P> LE(const vector<P>&w,int a,int b){ unordered_map<uint64_t,int> id; vector<P> q; for(int i=a;i<=b;i++){auto it=id.find(key(w[i])); if(it!=id.end()){int k=it->second; for(int m=k+1;m<(int)q.size();m++) id.erase(key(q[m])); q.resize(k+1);} else {id[key(w[i])]=q.size(); q.push_back(w[i]);}} return q;}
int main(int argc,char**argv){
  int T=atoi(argv[1]),W=atoi(argv[2]),J=atoi(argv[3]); long lim=(long)(atof(argv[4])*1e6);
  long n=0,F=0,bad=0,okk=0,fail=0,Lc[64]={0};
  vector<P> w(J+W+1);
  while(n<lim){
    n++;
    // generate the window first (cheap rejection), backwards from t: S_t=x
    w[J+W]={0,0,0};
    // last step: S_{t-1} neighbour of x ; walk backwards until first return to 0 within T steps
    int i=J+W; P c={0,0,0}; int sig=-1; bool V=false;
    for(int k=1;k<=T;k++){ c=add(c,nxt()%6); w[--i]=c; if(c.x==0&&c.y==0&&c.z==0){sig=i;break;} double r=sqrt((double)c.x*c.x+c.y*c.y+c.z*c.z); if(2*c.x>=r) {V=true;break;} }
    if(V||sig<0) continue;
    int om=J+W-1-sig; if(om+1<4) continue;          // omega=S[sig..t-1]
    vector<P> z=LE(w,sig,J+W-1); int L=z.size(); if(L<4) continue; // zeta has L-1 steps
    int mx=-1000; for(auto&p:z) if(p.x>mx) mx=p.x; if(mx!=0) continue;   // x has the largest first coordinate
    // (ii) reversed walk from sigma
    bool left=false,ok=true; c={0,0,0};
    while(i>J){ c=add(c,nxt()%6); w[--i]=c; double r=sqrt((double)c.x*c.x+c.y*c.y+c.z*c.z);
      if(!left){ if(r>2*T) left=true; else if(!(r>0&&2*c.x>=r)) {ok=false;break;} }
      else if(r<=T){ok=false;break;} }
    if(!ok||!left) continue;
    double r=sqrt((double)c.x*c.x+c.y*c.y+c.z*c.z); if(r<T*T) continue;
    F++; Lc[L<63?L:63]++;
    bool meet=false; while(i>0){ c=add(c,nxt()%6); w[--i]=c; if((double)c.x*c.x+c.y*c.y+c.z*c.z<=(double)T*T) meet=true; }
    if(meet) bad++;
    // full loop erasure from time 0 to t-1, then the loop closed at time t
    vector<P> q=LE(w,0,J+W-1); int pos=-1; for(int k=0;k<(int)q.size();k++) if(q[k]==P{0,0,0}) pos=k;
    bool same = pos>=0 && (int)q.size()-pos==L; if(same) for(int k=0;k<L;k++) if(!(q[pos+k]==z[k])) same=false;
    if(!meet){ if(same) okk++; else fail++; }
  }
  printf("T=%d W=%d J=%d windows=%ld F=%ld (%.2e) past meets ball=%ld ok=%ld FAIL=%ld  bound T/T^2=%.3f observed=%.3f\n",T,W,J,n,F,(double)F/n,bad,okk,fail,1.0/T,(double)bad/F);
  for(int l=4;l<63;l+=2) if(Lc[l]) printf(" L=%d:%ld",l,Lc[l]); puts("");
}
