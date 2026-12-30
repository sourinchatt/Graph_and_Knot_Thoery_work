// Wilson's algorithm on an N^3 box.  mode 0: free boundary (uniform spanning tree), statistics of fundamental cycles.
// mode 1: walk killed on leaving the box, statistics of the popped cycles.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <map>
#include <cstdint>
#include <chrono>
typedef unsigned long long u64;
struct Rng{u64 s[4];static u64 sm(u64&x){u64 z=(x+=0x9e3779b97f4a7c15ULL);z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;return z^(z>>31);}
 Rng(u64 a){for(int i=0;i<4;i++)s[i]=sm(a);}static u64 rot(u64 x,int k){return (x<<k)|(x>>(64-k));}
 u64 next(){u64 r=rot(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rot(s[3],45);return r;}
 int dir(){int d;do d=next()>>61;while(d>5);return d;}};
int main(int ac,char**av){
  FILE*f=fopen(av[1],"r");int mode=atoi(av[2]);long T=atol(av[3]);u64 seed=atoll(av[4]);int N,K;if(fscanf(f,"%d %d",&N,&K)!=2)return 1;int n=N*N*N;
  // step form: st[v*6+d][k] : value of a along the step from v in direction d
  std::vector<int>nb(n*6,-1);std::vector<std::vector<int>>A(K,std::vector<int>(n*6,0));
  auto id=[&](int x,int y,int z){return (x*N+y)*N+z;};
  int D[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
  for(int x=0;x<N;x++)for(int y=0;y<N;y++)for(int z=0;z<N;z++)for(int d=0;d<6;d++){int X=x+D[d][0],Y=y+D[d][1],Z=z+D[d][2];if(X>=0&&Y>=0&&Z>=0&&X<N&&Y<N&&Z<N)nb[id(x,y,z)*6+d]=id(X,Y,Z);}
  for(int k=0;k<K;k++)for(int d=0;d<3;d++)for(int v=0;v<n;v++){int a;if(fscanf(f,"%d",&a)!=1)return 1;int w=nb[v*6+2*d];if(w>=0){A[k][v*6+2*d]=a;A[k][w*6+2*d+1]=-a;}}
  Rng r(seed);std::vector<int>nxt(n,-1),dep(n,0),pos(n,-1);std::vector<char>done(n);std::vector<int>path;path.reserve(n);
  std::vector<std::vector<int>>h(K,std::vector<int>(n,0));
  auto t0=std::chrono::steady_clock::now();
  if(mode==0){
    std::vector<double>s1(K,0),q1(K,0),s2(K,0),q2(K,0),mm(K*K,0),mq(K*K,0);double cyc=0,inv=0;
    std::vector<int>ord;ord.reserve(n);
    for(long t=0;t<T;t++){
      std::fill(done.begin(),done.end(),0);int root=r.next()%n;done[root]=1;dep[root]=0;nxt[root]=-1;for(int k=0;k<K;k++)h[k][root]=0;
      for(int s=0;s<n;s++){if(done[s])continue;
        int v=s;while(!done[v]){int d,w;do{d=r.dir();w=nb[v*6+d];}while(w<0);nxt[v]=d;v=w;}
        path.clear();v=s;while(!done[v]){path.push_back(v);done[v]=1;v=nb[v*6+nxt[v]];}
        for(int i=(int)path.size()-1;i>=0;i--){int u=path[i],w=nb[u*6+nxt[u]];dep[u]=dep[w]+1;for(int k=0;k<K;k++)h[k][u]=h[k][w]+A[k][u*6+nxt[u]];}} // h[u] = a summed along u->root
      std::vector<double>a1(K,0),a2(K,0),am(K*K,0);
      for(int v=0;v<n;v++)for(int d=0;d<6;d+=2){int w=nb[v*6+d];if(w<0)continue;if(nb[v*6+(nxt[v]<0?0:nxt[v])]==w&&nxt[v]==d)continue;if(nxt[w]==d+1)continue;
        // cycle: v->w (edge) , w->root , root->v
        bool any=false;int L[16];for(int k=0;k<K;k++){L[k]=A[k][v*6+d]+h[k][w]-h[k][v];any|=L[k]!=0;}
        int a=v,b=w;int len=1;while(a!=b){if(dep[a]>=dep[b])a=nb[a*6+nxt[a]];else b=nb[b*6+nxt[b]];len++;}
        cyc+=1;inv+=1.0/len;if(!any)continue;
        for(int k=0;k<K;k++){a1[k]+=(double)L[k]*L[k]/len;a2[k]+=A[k][v*6+d]*L[k];for(int j=0;j<K;j++)am[k*K+j]+=(double)L[k]*L[j]/len;}}
      for(int k=0;k<K;k++){s1[k]+=a1[k];q1[k]+=a1[k]*a1[k];s2[k]+=a2[k];q2[k]+=a2[k]*a2[k];for(int j=0;j<K;j++){mm[k*K+j]+=am[k*K+j];mq[k*K+j]+=am[k*K+j]*am[k*K+j];}}}
    printf("free N=%d samples=%ld non-tree edges per sample %.3f sum 1/|g| %.5f\n",N,T,cyc/T,inv/T);
    for(int k=0;k<K;k++){double m1=s1[k]/T,e1=sqrt((q1[k]/T-m1*m1)/T),m2=s2[k]/T,e2=sqrt((q2[k]/T-m2*m2)/T);printf("curve %d  E[sum lk^2/|g|] = %.5f +- %.5f   E[sum_S lk] = %.5f +- %.5f\n",k,m1,e1,m2,e2);}
    for(int k=0;k<K;k++)for(int j=k+1;j<K;j++){double m=mm[k*K+j]/T,e=sqrt((mq[k*K+j]/T-m*m)/T);printf("mutual %d %d  %.5f +- %.5f\n",k,j,m,e);}
  }else{
    std::vector<std::map<int,long>>H(K);std::vector<double>s2(K,0),q2(K,0),x2(K,0),x4(K,0);double npop=0;std::vector<double>nl(K,0);
    std::vector<std::vector<int>>P(K,std::vector<int>(n+1));
    for(long t=0;t<T;t++){
      std::fill(done.begin(),done.end(),0);std::vector<int>X(K,0),Y(K,0);
      for(int s=0;s<n;s++){if(done[s])continue;path.clear();path.push_back(s);pos[s]=0;for(int k=0;k<K;k++)P[k][0]=0;int v=s;
        while(true){int d=r.dir();int w=nb[v*6+d];if(w<0||done[w])break;int m=path.size();
          if(pos[w]>=0){int i=pos[w];if(m-i>2)npop++;for(int k=0;k<K;k++){int l=P[k][m-1]+A[k][v*6+d]-P[k][i];X[k]+=l;Y[k]+=l*l;nl[k]+=l!=0;}
            for(int j=i+1;j<m;j++)pos[path[j]]=-1;path.resize(i+1);}
          else{for(int k=0;k<K;k++)P[k][m]=P[k][m-1]+A[k][v*6+d];pos[w]=m;path.push_back(w);}
          v=w;}
        for(int u:path){done[u]=1;pos[u]=-1;}}
      for(int k=0;k<K;k++){H[k][X[k]]++;s2[k]+=Y[k];q2[k]+=(double)Y[k]*Y[k];double x=X[k];x2[k]+=x*x;x4[k]+=x*x*x*x;}}
    printf("killed N=%d samples=%ld popped cycles (length>2) per sample %.4f\n",N,T,npop/T);
    for(int k=0;k<K;k++){double v=x2[k]/T,ev=sqrt((x4[k]/T-v*v)/T),w=s2[k]/T,ew=sqrt((q2[k]/T-w*w)/T);
      printf("curve %d Var X = %.5f +- %.5f   E sum lk(g)^2 = %.5f +- %.5f  linked loops per sample %.5f\n hist",k,v,ev,w,ew,nl[k]/T);for(auto&p:H[k])printf(" %d:%ld",p.first,p.second);printf("\n");}
  }
  fprintf(stderr,"%.1f s\n",std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count());
}
