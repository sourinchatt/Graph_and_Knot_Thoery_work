// Knot detection for lattice polygons: KMT reduction + Alexander polynomial mod p.
#pragma once
#include <vector>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <map>
#include <string>
typedef unsigned long long u64; typedef __uint128_t u128;
static const u64 MP=(1ULL<<61)-1;
static inline u64 mulp(u64 a,u64 b){u128 c=(u128)a*b;u64 r=(u64)(c&MP)+(u64)(c>>61);if(r>=MP)r-=MP;return r;}
static inline u64 addp(u64 a,u64 b){u64 r=a+b;if(r>=MP)r-=MP;return r;}
static inline u64 subp(u64 a,u64 b){return a>=b?a-b:a+MP-b;}
static u64 powp(u64 a,u64 e){u64 r=1;while(e){if(e&1)r=mulp(r,a);a=mulp(a,a);e>>=1;}return r;}
static u64 invp(u64 a){return powp(a,MP-2);}

struct Rng{u64 s[4];
 static u64 sm(u64&x){u64 z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
 Rng(u64 seed){for(int i=0;i<4;i++)s[i]=sm(seed);}
 static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
 inline u64 next(){u64 r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
 inline double u(){return (next()>>11)*(1.0/9007199254740992.0);} };

struct V3{double x,y,z;};
static inline V3 operator-(V3 a,V3 b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
static inline V3 cross(V3 a,V3 b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
static inline double dot(V3 a,V3 b){return a.x*b.x+a.y*b.y+a.z*b.z;}

// does segment pq meet triangle abc? near-degenerate => true (conservative)
static inline bool segtri(V3 a,V3 b,V3 c,V3 n,V3 p,V3 q){
  double dp=dot(n,p-a),dq=dot(n,q-a);const double E=1e-9;
  if((dp>E&&dq>E)||(dp<-E&&dq<-E))return false;
  if(fabs(dp)<=E||fabs(dq)<=E)return true;
  V3 d=q-p;V3 ap=a-p,bp=b-p,cp=c-p;
  double v1=dot(d,cross(ap,bp)),v2=dot(d,cross(bp,cp)),v3=dot(d,cross(cp,ap));
  if((v1>E&&v2>E&&v3>E)||(v1<-E&&v2<-E&&v3<-E))return true;
  if((v1>E||v2>E||v3>E)&&(v1<-E||v2<-E||v3<-E))return false;
  return true;}

struct Box{float lo[3],hi[3];};
static inline void bset(Box&b,V3 p,V3 q){double P[3]={p.x,p.y,p.z},Q[3]={q.x,q.y,q.z};
  for(int k=0;k<3;k++){b.lo[k]=(float)(std::min(P[k],Q[k])-1e-3);b.hi[k]=(float)(std::max(P[k],Q[k])+1e-3);}}
static inline bool bov(const Box&a,const Box&b){return a.lo[0]<=b.hi[0]&&b.lo[0]<=a.hi[0]&&a.lo[1]<=b.hi[1]&&b.lo[1]<=a.hi[1]&&a.lo[2]<=b.hi[2]&&b.lo[2]<=a.hi[2];}

// KMT: remove vertex b if triangle (a,b,c) is not hit by any other edge. Preserves knot type.
static void kmt(std::vector<V3>&P){
  int guard=0;
  while(P.size()>3&&guard++<10000){
    int n=P.size();int S=1;while(S<n)S<<=1;
    std::vector<Box>T(2*S);Box emp;for(int k=0;k<3;k++){emp.lo[k]=1e30f;emp.hi[k]=-1e30f;}
    std::vector<int>nx(n),pv(n);
    for(int i=0;i<n;i++){nx[i]=(i+1)%n;pv[i]=(i+n-1)%n;}
    for(int i=0;i<S;i++)if(i<n)bset(T[S+i],P[i],P[nx[i]]);else T[S+i]=emp;
    auto pull=[&](int o){for(int k=0;k<3;k++){T[o].lo[k]=std::min(T[2*o].lo[k],T[2*o+1].lo[k]);T[o].hi[k]=std::max(T[2*o].hi[k],T[2*o+1].hi[k]);}};
    for(int o=S-1;o>=1;o--)pull(o);
    int alive=n,removed=0;std::vector<char>dead(n,0);int st[128];
    for(int b=0;b<n&&alive>3;b++){
      if(dead[b])continue;
      int a=pv[b],c=nx[b];V3 A=P[a],B=P[b],C=P[c];V3 nn=cross(B-A,C-A);
      Box tb,t2;bset(tb,A,B);bset(t2,B,C);for(int k=0;k<3;k++){tb.lo[k]=std::min(tb.lo[k],t2.lo[k]);tb.hi[k]=std::max(tb.hi[k],t2.hi[k]);}
      int pa=pv[a];bool hit=false;int sp=0;st[sp++]=1;
      while(sp&&!hit){int o=st[--sp];if(!bov(T[o],tb))continue;
        if(o<S){st[sp++]=2*o;st[sp++]=2*o+1;continue;}
        int e=o-S;if(e>=n||dead[e]||e==a||e==b)continue;
        if(e==pa){ // shares vertex a: check that edge direction does not lie in triangle plane interior
          if(pa==c){continue;}
          V3 q=P[pa];if(fabs(dot(nn,q-A))<1e-9)hit=true;continue;}
        if(e==c){V3 q=P[nx[c]];if(fabs(dot(nn,q-A))<1e-9)hit=true;continue;}
        if(segtri(A,B,C,nn,P[e],P[nx[e]]))hit=true;}
      if(hit)continue;
      dead[b]=1;nx[a]=c;pv[c]=a;alive--;removed++;
      T[S+b]=emp;for(int o=(S+b)>>1;o>=1;o>>=1)pull(o);
      bset(T[S+a],P[a],P[c]);for(int o=(S+a)>>1;o>=1;o>>=1)pull(o);
    }
    if(!removed)break;
    std::vector<V3>Q;for(int i=0;i<n;i++)if(!dead[i])Q.push_back(P[i]);P.swap(Q);
  }
}
struct Cr{int e1,e2;double s1,s2;};
// crossings in projection to xy after generic rotation; e1 = over edge
static int crossings(const std::vector<V3>&P0,std::vector<Cr>&C,Rng&r,int stopAt){
  int n=P0.size();C.clear();std::vector<V3>P(n);
  double u1=r.u(),u2=r.u()*2*M_PI,u3=r.u()*2*M_PI;double w=sqrt(1-u1)*sin(u2),x=sqrt(1-u1)*cos(u2),y=sqrt(u1)*sin(u3),z=sqrt(u1)*cos(u3);
  double R[9]={1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w),2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w),2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)};
  for(int i=0;i<n;i++){V3 p=P0[i];P[i]={R[0]*p.x+R[1]*p.y+R[2]*p.z,R[3]*p.x+R[4]*p.y+R[5]*p.z,R[6]*p.x+R[7]*p.y+R[8]*p.z};}
  for(int i=0;i<n;i++){V3 a=P[i],b=P[(i+1)%n];double lx=std::min(a.x,b.x),hx=std::max(a.x,b.x),ly=std::min(a.y,b.y),hy=std::max(a.y,b.y);
    for(int j=i+2;j<n;j++){if(i==0&&j==n-1)continue;V3 c=P[j],d=P[(j+1)%n];
      if(std::max(c.x,d.x)<lx||std::min(c.x,d.x)>hx||std::max(c.y,d.y)<ly||std::min(c.y,d.y)>hy)continue;
      double rx=b.x-a.x,ry=b.y-a.y,sx=d.x-c.x,sy=d.y-c.y,den=rx*sy-ry*sx;if(den==0)continue;
      double t=((c.x-a.x)*sy-(c.y-a.y)*sx)/den,s=((c.x-a.x)*ry-(c.y-a.y)*rx)/den;
      if(t<=0||t>=1||s<=0||s>=1)continue;
      double z1=a.z+t*(b.z-a.z),z2=c.z+s*(d.z-c.z);
      if(z1>z2)C.push_back({i,j,t,s});else C.push_back({j,i,s,t});
      if((int)C.size()>=stopAt)return C.size();}}
  // store sign using rotated coords
  for(auto&c:C){V3 a=P[c.e1],b=P[(c.e1+1)%n],p=P[c.e2],q=P[(c.e2+1)%n];
    double s=(b.x-a.x)*(q.y-p.y)-(b.y-a.y)*(q.x-p.x);if(s<0)c.s1=-c.s1-1e-300;} // negative s1 marks sign -1
  return C.size();}
struct Inv{u64 det;u64 d1,d2;int ncr;};
static u64 T1=123456789012345ULL,T2=987654321098765ULL;
static u64 alexAt(const std::vector<int>&ov,const std::vector<int>&ui,const std::vector<int>&uo,const std::vector<int>&sg,int n,u64 t){
  int m=n-1;std::vector<u64>A((size_t)m*m,0);u64 omt=subp(1,t);
  auto ad=[&](int r,int c,u64 v){if(c<m)A[(size_t)r*m+c]=addp(A[(size_t)r*m+c],v);};
  for(int r=0;r<m;r++){ad(r,ov[r],omt);if(sg[r]>0){ad(r,ui[r],t);ad(r,uo[r],MP-1);}else{ad(r,uo[r],t);ad(r,ui[r],MP-1);}}
  u64 det=1;for(int c=0;c<m;c++){int p=-1;for(int r=c;r<m;r++)if(A[(size_t)r*m+c]){p=r;break;}
    if(p<0)return 0;if(p!=c){for(int k=c;k<m;k++)std::swap(A[(size_t)p*m+k],A[(size_t)c*m+k]);det=MP-det;}
    det=mulp(det,A[(size_t)c*m+c]);u64 iv=invp(A[(size_t)c*m+c]);
    for(int r=c+1;r<m;r++)if(A[(size_t)r*m+c]){u64 f=mulp(A[(size_t)r*m+c],iv);for(int k=c;k<m;k++)if(A[(size_t)c*m+k])A[(size_t)r*m+k]=subp(A[(size_t)r*m+k],mulp(f,A[(size_t)c*m+k]));}}
  return det;}
static Inv invariants(const std::vector<V3>&P,Rng&r){
  std::vector<Cr>best,C;crossings(P,best,r,1<<30);
  for(int k=0;k<8&&best.size()>2;k++){crossings(P,C,r,(int)best.size());if(C.size()<best.size())best=C;}
  int n=best.size();Inv I{1,1,1,n};if(n<3)return I;
  // recompute arcs: order under-passes along curve
  struct Ev{double pos;int c;bool over;};std::vector<Ev>ev;std::vector<int>sg(n);
  for(int i=0;i<n;i++){double s1=best[i].s1;sg[i]=s1<0?-1:1;ev.push_back({best[i].e1+fabs(s1),i,true});ev.push_back({best[i].e2+best[i].s2,i,false});}
  std::sort(ev.begin(),ev.end(),[](const Ev&a,const Ev&b){return a.pos<b.pos;});
  std::vector<int>ov(n),ui(n),uo(n);int arc=0;
  for(auto&e:ev){if(e.over)ov[e.c]=arc;else{ui[e.c]=arc;arc=(arc+1)%n;uo[e.c]=arc;}}
  u64 d=alexAt(ov,ui,uo,sg,n,MP-1);I.det=std::min(d,MP-d);
  I.d1=mulp(alexAt(ov,ui,uo,sg,n,T1),alexAt(ov,ui,uo,sg,n,invp(T1)));
  I.d2=mulp(alexAt(ov,ui,uo,sg,n,T2),alexAt(ov,ui,uo,sg,n,invp(T2)));
  return I;}
// Alexander polynomial table (symmetric half-coefficients a0,a1,a2,..)
static std::map<u64,std::string>TAB;
static u64 evalSym(const std::vector<int>&a,u64 t){u64 ti=invp(t),s=0;for(size_t k=0;k<a.size();k++){u64 v=k?addp(powp(t,k),powp(ti,k)):1;u64 c=a[k]<0?MP-(u64)(-a[k]):(u64)a[k];s=addp(s,mulp(c,v));}return s;}
static void initTab(){
  std::vector<std::pair<std::string,std::vector<int>>>K={{"3_1",{-1,1}},{"4_1",{3,-1}},{"5_1",{1,-1,1}},{"5_2",{-3,2}},{"6_1",{5,-2}},{"6_2",{-3,3,-1}},{"6_3",{5,-3,1}},{"7_1",{-1,1,-1,1}},{"7_2",{-5,3}},{"7_3",{3,-3,2}},{"7_4",{-7,4}},{"7_5",{5,-4,2}},{"7_6",{-7,5,-1}},{"7_7",{9,-5,1}}};
  for(auto&k:K){u64 e=evalSym(k.second,T1);TAB[mulp(e,e)]=k.first;}
  u64 a=evalSym({-1,1},T1),b=evalSym({3,-1},T1);a=mulp(a,a);b=mulp(b,b);
  TAB[mulp(a,a)]="3_1#3_1";TAB[mulp(a,b)]="3_1#4_1";TAB[mulp(a,mulp(a,a))]="3_1#3_1#3_1";TAB[1]="0_1";}
static std::string name(const Inv&I){auto it=TAB.find(I.d1);if(it!=TAB.end())return it->second;return "other";}
// full pipeline for lattice polygon; returns false quickly if trivially unknotted
static Inv classify(const std::vector<int>&xyz,Rng&r){
  int n=xyz.size()/3;static thread_local std::vector<V3>P;P.clear();
  for(int i=0;i<n;i++){int p=(i+n-1)%n,q=(i+1)%n;bool col=true;for(int k=0;k<3;k++)if(xyz[3*i+k]-xyz[3*p+k]!=xyz[3*q+k]-xyz[3*i+k])col=false;
    if(col)continue;const double e=0.1;P.push_back({xyz[3*i]+e*(r.u()-.5),xyz[3*i+1]+e*(r.u()-.5),xyz[3*i+2]+e*(r.u()-.5)});}
  if(P.size()<200){static thread_local std::vector<Cr>C;if(crossings(P,C,r,3)<3)return {1,1,1,0};}
  kmt(P);if(P.size()<6)return {1,1,1,0};
  return invariants(P,r);}
