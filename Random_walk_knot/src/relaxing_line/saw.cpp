// Uniform self-avoiding walks on Z^3 by the pivot algorithm: contacts between the end and earlier vertices.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <cmath>
#include <ctime>
typedef uint64_t u64;typedef uint32_t u32;
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
struct Rng{u64 s[4];Rng(u64 seed){for(int i=0;i<4;i++){seed+=0x9e3779b97f4a7c15ull;u64 z=seed;z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;z=(z^(z>>27))*0x94d049bb133111ebull;s[i]=z^(z>>31);}}
 inline u64 next(){u64 r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}};
struct P{int x,y,z;};
int main(int ac,char**av){u64 seed=atoll(av[1]);int N=atoi(av[2]);double secs=atof(av[3]);Rng R(seed);
 std::vector<P> v(N+1),w(N+1);for(int i=0;i<=N;i++)v[i]={i,0,0};
 // 48 signed permutations
 int g[48][3][3];int ng=0;int pe[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 for(int p=0;p<6;p++)for(int s=0;s<8;s++){for(int a=0;a<3;a++)for(int b=0;b<3;b++)g[ng][a][b]=0;for(int a=0;a<3;a++)g[ng][a][pe[p][a]]=(s>>a&1)?-1:1;ng++;}
 const int HB=16;u32 HM=(1u<<HB)-1;std::vector<u32> st(1u<<HB,0);std::vector<P> hp(1u<<HB);u32 stamp=0;
 auto h=[&](P q){u32 k=(u32)q.x*73856093u^(u32)q.y*19349663u^(u32)q.z*83492791u;return (k^(k>>15))&HM;};
 std::vector<double> c(N+2,0);double samp=0,acc=0,tot=0;clock_t t0=clock();double re=0;
 for(u64 it=1;;it++){int i=1+(int)((R.next()>>32)*(u64)(N-1)>>32);int k=R.next()%48;P o=v[i];
  // transform the shorter side; keep both sides in one array
  bool tail=(i>=N/2);int a=tail?i+1:0,b=tail?N:i-1;bool ok=true;stamp++;
  // insert the fixed side outward from the pivot and test the moved side outward from the pivot
  int nf=tail?i+1:N-i+1;for(int s=0;s<nf;s++){P q=tail?v[i-s]:v[i+s];u32 j=h(q);while(st[j]==stamp)j=(j+1)&HM;st[j]=stamp;hp[j]=q;}
  int nm=b-a+1;for(int s=1;s<=nm&&ok;s++){int id=tail?i+s:i-s;P d={v[id].x-o.x,v[id].y-o.y,v[id].z-o.z};
   P q={o.x+g[k][0][0]*d.x+g[k][0][1]*d.y+g[k][0][2]*d.z,o.y+g[k][1][0]*d.x+g[k][1][1]*d.y+g[k][1][2]*d.z,o.z+g[k][2][0]*d.x+g[k][2][1]*d.y+g[k][2][2]*d.z};
   u32 j=h(q);while(st[j]==stamp){if(hp[j].x==q.x&&hp[j].y==q.y&&hp[j].z==q.z){ok=false;break;}j=(j+1)&HM;}w[id]=q;}
  tot++;if(ok){acc++;for(int id=a;id<=b;id++)v[id]=w[id];}
  if(it>20*(u64)N&&it%8==0){samp+=2;for(int j=3;j<=N;j+=2){P d={v[N].x-v[N-j].x,v[N].y-v[N-j].y,v[N].z-v[N-j].z};if(abs(d.x)+abs(d.y)+abs(d.z)==1)c[j]++;
     P e={v[0].x-v[j].x,v[0].y-v[j].y,v[0].z-v[j].z};if(abs(e.x)+abs(e.y)+abs(e.z)==1)c[j]++;}
     P d={v[N].x-v[0].x,v[N].y-v[0].y,v[N].z-v[0].z};re+=d.x*(double)d.x+d.y*(double)d.y+d.z*(double)d.z;}
  if((it&255)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>secs)break;}
 printf("# N %d samples %.4g accept %.3f R2/N^1.17520 %.4f\n",N,samp,acc/tot,re/(samp/2)/pow(N,1.1752));
 for(int j=3;j<=N;j+=2)printf("%d %.0f\n",j+1,c[j]);}
