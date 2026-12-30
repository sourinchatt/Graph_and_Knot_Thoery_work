// PV formulas for v2 (unbased symmetric form: 1/2 sum over interlaced pairs with one ascending...) and v3 (1/2 T1 + T2), O(n^3)
// input: n, then n lines: po pu eps  (positions 0..2n-1 of over and under passage)
#include <stdio.h>
#include <stdlib.h>
int main(){int n; if(scanf("%d",&n)!=1) return 1; int *po=malloc(n*sizeof(int)),*pu=malloc(n*sizeof(int)),*e=malloc(n*sizeof(int));
 for(int i=0;i<n;i++) scanf("%d %d %d",&po[i],&pu[i],&e[i]); int L=2*n;
 double s1=0,s2=0;
 // T1: relative to tail of arrow1 (a1s=0): 0<a2s<a3e<a1e<a3s<a2e ; T2: 0<a2e<a3s<a1e<a2s<a3e ; T2 has 3-fold symmetry -> divide by 3
 for(int i=0;i<n;i++){int o=po[i]; int a1e=(pu[i]-o+L)%L;
  for(int j=0;j<n;j++){ if(j==i) continue; int a2s=(po[j]-o+L)%L, a2e=(pu[j]-o+L)%L;
   for(int k=0;k<n;k++){ if(k==i||k==j) continue; int a3s=(po[k]-o+L)%L, a3e=(pu[k]-o+L)%L;
     if(a2s<a3e && a3e<a1e && a1e<a3s && a3s<a2e) s1+=e[i]*e[j]*e[k];
     if(a2e<a3s && a3s<a1e && a1e<a2s && a2s<a3e) s2+=e[i]*e[j]*e[k]; }}}
 printf("%.1f\n", s1/2+s2/3); return 0;}
