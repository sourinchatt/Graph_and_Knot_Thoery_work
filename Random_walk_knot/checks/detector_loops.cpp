// Test of the knot detector on erased loops of the walk with 512 to 3000 edges (Appendix B).
// Every loop that the program of the simulation calls knotted, and after it the next loop that it calls unknotted, is classified again in two other ways:
// by the older program (triangle moves only) and without any simplification, from the crossings of the polygon itself.
// Usage: detector_loops <seed> <seconds>
#include "reduce.h"
int main(int ac,char**av){initTab();u64 seed=ac>1?atoll(av[1]):77;double tmax=ac>2?atof(av[2]):60;
  Walker<6> W(seed);Reducer<6> R(seed^0x5bd1e995);R.KM=20;R.NP=2;Rng r(seed+5);long loops=0,kn=0,un=0,badOld=0,badRaw=0,maxcr=0,epochs=0;bool want=false;double t0=R.now();
  auto same=[](const Inv&a,const Inv&b){return a.det==b.det&&a.d1==b.d1&&a.d2==b.d2;};
  auto f=[&](const u64*v,u32 L){if(L>3000)return;loops++;Inv I=R.classify(v,L);bool k=!(I.d1==1&&I.det==1&&I.d2==1);if(!k&&!want)return;if(k){kn++;want=true;}else{un++;want=false;}
    std::vector<int>x(3*L);for(u32 j=0;j<L;j++){x[3*j]=px(v[j]);x[3*j+1]=py(v[j]);x[3*j+2]=pz(v[j]);}
    Inv A=classify(x,r);badOld+=!same(I,A);
    std::vector<V3>P;const double e=0.1;for(u32 i=0;i<L;i++){u32 p=(i+L-1)%L,q=(i+1)%L;bool col=true;for(int c=0;c<3;c++)if(x[3*i+c]-x[3*p+c]!=x[3*q+c]-x[3*i+c])col=false;
      if(!col)P.push_back({x[3*i]+e*(r.u()-.5),x[3*i+1]+e*(r.u()-.5),x[3*i+2]+e*(r.u()-.5)});}
    Inv B=invariants(P,r);badRaw+=!same(I,B);if(B.ncr>maxcr)maxcr=B.ncr;};
  while(R.now()-t0<tmax){W.reset();for(int ep=1;ep<=4096&&R.now()-t0<tmax;ep++){W.epoch<false>(512,f);epochs++;int K=0;while(K<7&&(ep&((1L<<(2*(K+1)))-1))==0)K++;W.gc(K);}}
  printf("%.3g steps, %ld loops with 512 to 3000 edges\nclassified again: %ld knotted and %ld unknotted loops; disagreements with the older program: %ld, with the calculation on the unsimplified polygon (up to %ld crossings): %ld\n",
    epochs*16384.0,loops,kn,un,badOld,maxcr,badRaw);return badOld+badRaw;}
