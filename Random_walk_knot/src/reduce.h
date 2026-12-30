// Reduction of a lattice polygon: (1) local lattice shortening, (2) KMT with a 16-ary box tree. Both keep, for every surviving
// vertex/step, the index of the original step it came from.
#pragma once
#include "walk.h"
#include <time.h>
struct alignas(64) Node{float lo[3][16],hi[3][16];};
struct Kmt{ // polygon X,Y,Z with labels I
  std::vector<double>X,Y,Z;std::vector<u32>I;int n=0;
  std::vector<int>nx,pv,bl,mp;std::vector<char>dead;std::vector<Node>lev[7];int nl=0;long tests=0,passes=0;
  static inline void empt(Node&N,int s){for(int k=0;k<3;k++){N.lo[k][s]=1e30f;N.hi[k][s]=-1e30f;}}
  inline void ebox(int a,int b,float*lo,float*hi)const{const double M=2e-3;lo[0]=(float)(std::min(X[a],X[b])-M);hi[0]=(float)(std::max(X[a],X[b])+M);lo[1]=(float)(std::min(Y[a],Y[b])-M);hi[1]=(float)(std::max(Y[a],Y[b])+M);lo[2]=(float)(std::min(Z[a],Z[b])-M);hi[2]=(float)(std::max(Z[a],Z[b])+M);}
  static inline __mmask16 ov(const Node&N,const __m512*ql,const __m512*qh){
    __mmask16 m=_mm512_cmp_ps_mask(_mm512_load_ps(N.lo[0]),qh[0],_CMP_LE_OQ);m=_mm512_mask_cmp_ps_mask(m,_mm512_load_ps(N.hi[0]),ql[0],_CMP_GE_OQ);
    m=_mm512_mask_cmp_ps_mask(m,_mm512_load_ps(N.lo[1]),qh[1],_CMP_LE_OQ);m=_mm512_mask_cmp_ps_mask(m,_mm512_load_ps(N.hi[1]),ql[1],_CMP_GE_OQ);
    m=_mm512_mask_cmp_ps_mask(m,_mm512_load_ps(N.lo[2]),qh[2],_CMP_LE_OQ);m=_mm512_mask_cmp_ps_mask(m,_mm512_load_ps(N.hi[2]),ql[2],_CMP_GE_OQ);return m;}
  void build(){int c=n;nl=0;
    {int nn=(n+15)/16;auto&T=lev[0];T.resize(nn);for(int e=0;e<n;e++){Node&N=T[e>>4];float lo[3],hi[3];ebox(e,nx[e],lo,hi);for(int k=0;k<3;k++){N.lo[k][e&15]=lo[k];N.hi[k][e&15]=hi[k];}}
      for(int s=n;s<nn*16;s++)empt(T[s>>4],s&15);c=nn;nl=1;}
    while(c>1){int nn=(c+15)/16;auto&T=lev[nl];auto&C=lev[nl-1];T.resize(nn);
      for(int i=0;i<c;i++)for(int k=0;k<3;k++){T[i>>4].lo[k][i&15]=_mm512_reduce_min_ps(_mm512_load_ps(C[i].lo[k]));T[i>>4].hi[k][i&15]=_mm512_reduce_max_ps(_mm512_load_ps(C[i].hi[k]));}
      for(int s=c;s<nn*16;s++)empt(T[s>>4],s&15);c=nn;nl++;}}
  inline V3 at(int i)const{return {X[i],Y[i],Z[i]};}
  // fixed vertices (keep[i]!=0) are never removed when keep is given
  void run(const char*keep=nullptr,int maxpass=10000){
    bl.assign(n,-1);std::vector<char>kp;if(keep)kp.assign(keep,keep+n);
    while(n>3&&maxpass--){passes++;nx.resize(n);pv.resize(n);dead.assign(n,0);for(int i=0;i<n;i++){nx[i]=i+1;pv[i]=i-1;}nx[n-1]=0;pv[0]=n-1;build();
      int alive=n,removed=0;
      for(int b=0;b<n&&alive>3;b++){if(keep&&kp[b])continue;int a=pv[b],c=nx[b],pa=pv[a];V3 A=at(a),B=at(b),C=at(c),nn=cross(B-A,C-A);tests++;
        int q=bl[b];if(q>=0&&!dead[q]&&q!=a&&q!=b&&q!=pa&&q!=c&&segtri(A,B,C,nn,at(q),at(nx[q])))continue;
        const double M=2e-3;float lo[3]={(float)(std::min(A.x,std::min(B.x,C.x))-M),(float)(std::min(A.y,std::min(B.y,C.y))-M),(float)(std::min(A.z,std::min(B.z,C.z))-M)},
          hi[3]={(float)(std::max(A.x,std::max(B.x,C.x))+M),(float)(std::max(A.y,std::max(B.y,C.y))+M),(float)(std::max(A.z,std::max(B.z,C.z))+M)};
        __m512 ql[3]={_mm512_set1_ps(lo[0]),_mm512_set1_ps(lo[1]),_mm512_set1_ps(lo[2])},qh[3]={_mm512_set1_ps(hi[0]),_mm512_set1_ps(hi[1]),_mm512_set1_ps(hi[2])};
        int st[256],sl[256],sp=0;st[0]=0;sl[0]=nl-1;sp=1;int hit=-1;
        while(sp&&hit<0){--sp;int o=st[sp],l=sl[sp];u32 m=ov(lev[l][o],ql,qh);
          if(l){while(m){int s=31-__builtin_clz(m);m^=1u<<s;st[sp]=o*16+s;sl[sp]=l-1;sp++;}}
          else while(m){int s=__builtin_ctz(m);m&=m-1;int e=o*16+s;if(e==a||e==b)continue;
            if(e==pa){if(pa==c)continue;if(fabs(dot(nn,at(pa)-A))<1e-9){hit=e;break;}continue;}
            if(e==c){if(fabs(dot(nn,at(nx[c])-A))<1e-9){hit=e;break;}continue;}
            if(segtri(A,B,C,nn,at(e),at(nx[e]))){hit=e;break;}}}
        if(hit>=0){bl[b]=hit;continue;}
        dead[b]=1;nx[a]=c;pv[c]=a;alive--;removed++;
        empt(lev[0][b>>4],b&15);float l2[3],h2[3];ebox(a,c,l2,h2);Node&N=lev[0][a>>4];for(int k=0;k<3;k++){N.lo[k][a&15]=l2[k];N.hi[k][a&15]=h2[k];}
        int ia=a>>4,ib=b>>4;for(int l=1;l<nl&&ia!=ib;l++){Node&Q=lev[l][ia>>4];int s=ia&15;for(int k=0;k<3;k++){if(l2[k]<Q.lo[k][s])Q.lo[k][s]=l2[k];if(h2[k]>Q.hi[k][s])Q.hi[k][s]=h2[k];}ia>>=4;ib>>=4;}
      }
      if(!removed)break;
      mp.resize(n);int w=0,lastAlive=-1;for(int i=0;i<n;i++)if(!dead[i])lastAlive=i;
      // new index of the edge covering old edge i
      {int cnt=0;for(int i=0;i<n;i++){if(!dead[i])cnt++;mp[i]=cnt-1;}for(int i=0;i<n;i++)if(mp[i]<0)mp[i]=cnt-1;}
      for(int i=0;i<n;i++)if(!dead[i]){X[w]=X[i];Y[w]=Y[i];Z[w]=Z[i];I[w]=I[i];bl[w]=bl[i]>=0?mp[bl[i]]:-1;if(keep)kp[w]=kp[i];w++;}
      n=w;(void)lastAlive;}
  }
};
template<int ND> struct Reducer{
  int lg=0;std::vector<u64>occ,sty;u64 TM=0;std::vector<u64>P;std::vector<u8>D,d,pd;std::vector<u32>I,ix,pi;std::vector<int>A;int m=0;u64 v0;Kmt K;Rng r;
  int KM=24,NP=3;long c0=0,c1=0,c2=0,c3=0;double tl=0,tk=0,ti=0;
  Reducer(u64 seed):r(seed){}
  inline u32 tx(u64 p)const{return _pext_u64(p,TM);}
  inline bool get(u64 p)const{u32 t=tx(p);return occ[t>>6]>>(t&63)&1;}
  inline void st(u64 p){u32 t=tx(p);occ[t>>6]|=1ULL<<(t&63);}
  inline void cl(u64 p){u32 t=tx(p);occ[t>>6]&=~(1ULL<<(t&63))|sty[t>>6];}
  static inline int dirOf(u64 df){const u64*DL=DLT<ND>();for(int k=0;k<ND;k++)if(DL[k]==df)return k;return -1;}
  int pass6(){const u64*DL=DL6;if((int)P.size()<m+2){P.resize(m+2);D.resize(m+2);I.resize(m+2);A.resize(m+2);}
    pd.resize(m+2);pi.resize(m+2);int t=0,last[3]={0,0,0},np=0,q=0;P[0]=v0;
    while(true){u8 e;u32 id;if(np){--np;e=pd[np];id=pi[np];}else if(q<m){e=d[q];id=ix[q];q++;}else break;
      int ax=e>>1,j=last[ax];
      if(j&&D[j]==(e^1)&&t-j<=KM){u64 del=DL[e];bool ok=true;for(int k=t-1;k>j;k--)if(get(P[k]+del)){ok=false;break;}
        if(ok){for(int k=j;k<=t;k++)cl(P[k]);for(int k=j+1;k<t;k++)st(P[k]+del);
          for(int k=t;k>j;k--){pd[np]=D[k];pi[np]=I[k];np++;last[D[k]>>1]=A[k];}last[ax]=A[j];t=j-1;continue;}}
      ++t;P[t]=P[t-1]+DL[e];D[t]=e;I[t]=id;A[t]=last[ax];last[ax]=t;}
    // rotate the base to the middle for the next pass
    int h=t/2;v0=P[h];for(int k=0;k<t;k++){int s=1+(k+h)%t;d[k]=D[s];ix[k]=I[s];}return m=t;}
  int pass12(){const u64*DL=DL12;static int8_t T3[12][12];static bool init=false;if(!init){for(int a=0;a<12;a++)for(int b=0;b<12;b++)T3[a][b]=(int8_t)dirOf(DL[a]+DL[b]);init=true;}
    if((int)P.size()<m+2){P.resize(m+2);D.resize(m+2);I.resize(m+2);}P[0]=v0;int t=0;
    for(int q=0;q<m;q++){int e=d[q];u32 id=ix[q];while(t&&T3[D[t]][e]>=0){e=T3[D[t]][e];t--;}if(t&&D[t]==(e^1)){t--;continue;}++t;P[t]=P[t-1]+DL[e];D[t]=e;I[t]=id;}
    int h=t/2;v0=P[h];for(int k=0;k<t;k++){int s=1+(k+h)%t;d[k]=D[s];ix[k]=I[s];}return m=t;}
  // v[0..L-1]: closed polygon.  Leaves reduced polygon in K.  Labels = index of original step (0..L-1).
  void load(const u64*v,u32 L){const u64*DL=DLT<ND>();(void)DL;m=L;v0=v[0];if(d.size()<L){d.resize(L);ix.resize(L);}
    if(ND==6){for(u32 k=0;k<L;k++){u64 df=v[k+1<L?k+1:0]-v[k];// decode direction
        u8 e=(u8)(((_tzcnt_u64(df)>>4)<<1)|(df>>63));d[k]=e;ix[k]=k;}}
    else for(u32 k=0;k<L;k++){d[k]=dirOf(v[k+1<L?k+1:0]-v[k]);ix[k]=k;}}
  void lattice(const u64*v,u32 L){
    if(ND==6){int g=L<=65536?7:L<=524288?8:9;if(g!=lg){lg=g;occ.assign(1ULL<<(3*g-6),0);sty.assign(1ULL<<(3*g-6),0);u64 q=(1ULL<<g)-1;TM=q|q<<21|q<<42;}
      for(u32 k=0;k<L;k++){u32 t=tx(v[k]);u64 b=1ULL<<(t&63);if(occ[t>>6]&b)sty[t>>6]|=b;else occ[t>>6]|=b;}
      int m0=m;for(int p=0;p<NP;p++){int a=m;pass6();if(m<4)break;if(m>0.93*a)break;}(void)m0;
      for(u32 k=0;k<L;k++){u32 t=tx(v[k]);occ[t>>6]=0;sty[t>>6]=0;}u64 p=v0;for(int k=0;k<m;k++){p+=DL6[d[k]];u32 t=tx(p);occ[t>>6]=0;}}
    else {for(int p=0;p<4;p++){int a=m;pass12();if(m<4)break;if(m==a)break;}}}
  // corners of the current lattice polygon -> K, perturbed
  void corners(){const u64*DL=DLT<ND>();K.X.clear();K.Y.clear();K.Z.clear();K.I.clear();long x=0,y=0,z=0;const double e=0.1;
    for(int k=0;k<m;k++){u64 dl=DL[d[k]];int nxd=d[k+1<m?k+1:0];x+=px(dl+pk(0,0,0));y+=py(dl+pk(0,0,0));z+=pz(dl+pk(0,0,0));
      if(nxd==d[k])continue;K.X.push_back(x+e*(r.u()-.5));K.Y.push_back(y+e*(r.u()-.5));K.Z.push_back(z+e*(r.u()-.5));K.I.push_back(ix[k+1<m?k+1:0]);}
    K.n=K.X.size();}
  void poly(std::vector<V3>&Q)const{Q.resize(K.n);for(int i=0;i<K.n;i++)Q[i]=K.at(i);}
  static double now(){timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
  Inv classify(const u64*v,u32 L){double a=now();load(v,L);c0+=L;lattice(v,L);double b=now();tl+=b-a;c1+=m;if(m<4)return {1,1,1,0};
    corners();c2+=K.n;K.run();c3+=K.n;double c=now();tk+=c-b;if(K.n<6)return {1,1,1,0};
    std::vector<V3>Q;poly(Q);Inv I=invariants(Q,r);ti+=now()-c;return I;}
};
