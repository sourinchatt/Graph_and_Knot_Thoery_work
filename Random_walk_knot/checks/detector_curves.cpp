// Test of the knot detector on eight curves of known type (Appendix B). Each curve is classified as it is ("raw") and after the simplification by triangle moves.
// Usage: detector_curves
#include "knot.h"
#include <cstdio>
int main(){initTab();Rng r(7);int bad=0;
  // alex: coefficients a0, a1, ... of the symmetric Alexander polynomial a0 + sum a_k (t^k + t^-k); the detector returns the products of its values at t and 1/t
  auto run=[&](const char*nm,const char*type,std::vector<int>alex,std::vector<V3>P){Inv a=invariants(P,r);std::vector<V3>Q=P;kmt(Q);Inv b=invariants(Q,r);
    u64 e1=evalSym(alex,T1),e2=evalSym(alex,T2),d=evalSym(alex,MP-1);e1=mulp(e1,e1);e2=mulp(e2,e2);d=std::min(d,MP-d);bool ok=a.d1==e1&&b.d1==e1&&a.d2==e2&&b.d2==e2&&a.det==d&&b.det==d;bad+=!ok;
    printf("%-20s is of type %-4s  raw: det %llu (%d crossings)   simplified %zu -> %zu vertices: det %llu (%d crossings)   Alexander polynomial %s\n",nm,type,a.det,a.ncr,P.size(),Q.size(),b.det,b.ncr,ok?"correct":"WRONG");};
  auto torus=[&](int p,int q){std::vector<V3>P;int n=150;for(int i=0;i<n;i++){double t=2*M_PI*i/n;P.push_back({(2+cos(q*t))*cos(p*t),(2+cos(q*t))*sin(p*t),sin(q*t)});}return P;};
  auto lis=[&](int a,int b,int c,double x,double y){std::vector<V3>P;int n=200;for(int i=0;i<n;i++){double t=2*M_PI*i/n;P.push_back({cos(a*t+x),cos(b*t+y),cos(c*t)});}return P;};
  run("torus knot (2,3)","3_1",{-1,1},torus(2,3));run("torus knot (2,5)","5_1",{1,-1,1},torus(2,5));run("torus knot (2,7)","7_1",{-1,1,-1,1},torus(2,7));run("torus knot (3,4)","8_19",{1,0,-1,1},torus(3,4));run("torus curve (1,5)","0_1",{1},torus(1,5));
  {std::vector<V3>P;int n=150;for(int i=0;i<n;i++){double t=2*M_PI*i/n;P.push_back({(2+cos(2*t))*cos(3*t),(2+cos(2*t))*sin(3*t),sin(4*t)});}run("figure-eight curve","4_1",{3,-1},P);}
  run("Lissajous (3,2,7)","5_2",{-3,2},lis(3,2,7,0.7,0.2));run("Lissajous (3,2,5)","6_1",{5,-2},lis(3,2,5,1.5,0.2));
  printf("%d of 8 wrong\n",bad);return bad;}
