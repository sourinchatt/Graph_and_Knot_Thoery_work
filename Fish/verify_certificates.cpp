// First verifier for the flag-algebra certificates of the paper "The asymptotic Willerton fish" (Section 6).
// Build: g++ -O2 -frounding-math -o verify_certificates verify_certificates.cpp
// Run:   ./verify_certificates certificates/NAME.txt [smallest cell width]
// All graphs, types, flags, functionals and kernel vectors are computed here from their definitions.  A case constraint
// sgn*(q-q0) >= 0, where q is the mass of the negative vertices, enters through linear multipliers (one for every 4-vertex
// graph) and, optionally, through localizing matrices for small flags.
// Interval arithmetic with directed rounding (all operations rounded upwards; an interval [a,b] is stored as (-a,b)).
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <numeric>
#include <set>
#include <string>
#include <vector>
using namespace std;
typedef vector<int> vi;
struct I {
  double L, H;
  I(double a = 0) : L(-a), H(a) {}
  I(double l, double h, int) : L(l), H(h) {}
}; // [-L,H]
static inline I operator+(I a, I b) { return I(a.L + b.L, a.H + b.H, 0); }
static inline I operator-(I a) { return I(a.H, a.L, 0); }
static inline I operator-(I a, I b) { return I(a.L + b.H, a.H + b.L, 0); }
static inline I operator*(I a, I b) {
  double nLa = -a.L, nHa = -a.H, nLb = -b.L;
  double h = max(max(a.H * b.H, a.L * b.L), max(nLa * b.H, a.H * nLb)), l = max(max(a.L * b.H, a.H * b.L), max(nHa * b.H, nLa * b.L));
  return I(l, h, 0);
}
static void die(const char *m) {
  printf("ERROR: %s\n", m);
  exit(2);
}
static inline I inv(I a) {
  if (!(a.L < 0)) die("division by an interval that is not positive");
  double lo = -a.L;
  return I((-1.0) / a.H, 1.0 / lo, 0);
}
static inline I isqrt(I a) {
  double lo = -a.L;
  if (!(lo >= 0)) die("sqrt of a negative number");
  double h = sqrt(a.H);
  double l = lo > 0 ? (-lo) / sqrt(lo) : 0;
  return I(l, h, 0);
}
static inline double lo(I a) { return -a.L; }
static inline double mid(I a) { return 0.5 * (a.H - a.L); }
static inline double mag(I a) { return max(a.L, a.H); }
static inline double rad(I a) {
  double m = mid(a);
  return max(a.H - m, m + a.L);
} // upper bound of the radius about mid(a)
// ---------- polynomials in up to 3 variables with integer coefficients
typedef array<int, 3> E3;
typedef map<E3, long> Poly;
static void addto(Poly &p, const Poly &q, long c) {
  for (auto &t : q) {
    long v = (p[t.first] += c * t.second);
    if (!v) p.erase(t.first);
  }
}
static Poly mul(const Poly &p, const Poly &q) {
  Poly r;
  for (auto &a : p)
    for (auto &b : q) {
      E3 e = {a.first[0] + b.first[0], a.first[1] + b.first[1], a.first[2] + b.first[2]};
      long v = (r[e] += a.second * b.second);
      if (!v) r.erase(e);
    }
  return r;
}
static bool divvar(Poly &p, int v) {
  for (auto &t : p)
    if (t.first[v] < 1) return false;
  Poly r;
  for (auto t : p) {
    E3 e = t.first;
    e[v]--;
    r[e] = t.second;
  }
  p = r;
  return true;
}
struct Ev {
  I pw[3][7];
  void set(const I *x) {
    for (int v = 0; v < 3; v++) {
      pw[v][0] = I(1);
      for (int k = 1; k < 7; k++) pw[v][k] = pw[v][k - 1] * x[v];
    }
  }
  I operator()(const Poly &p) const {
    I s(0);
    for (auto &t : p) s = s + I((double)t.second) * pw[0][t.first[0]] * pw[1][t.first[1]] * pw[2][t.first[2]];
    return s;
  }
};
// ---------- 2-coloured graphs on n labelled vertices, coded as integers: colours (1 = plus), then edges in lexicographic order
struct G5 {
  int c[5];
  int e[5][5];
};
static int code(const G5 &g, const vi &v) {
  int r = 0, k = 0, n = v.size();
  for (int i = 0; i < n; i++) r |= g.c[v[i]] << k++;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) r |= g.e[v[i]][v[j]] << k++;
  return r;
}
static int canon(const G5 &g, vi v, int fixed) {
  sort(v.begin() + fixed, v.end());
  int b = 1 << 30;
  do b = min(b, code(g, v));
  while (next_permutation(v.begin() + fixed, v.end()));
  return b;
}
static G5 decode(int m) {
  G5 g;
  int k = 0;
  for (int i = 0; i < 5; i++) g.c[i] = m >> k++ & 1;
  for (int i = 0; i < 5; i++) {
    g.e[i][i] = 0;
    for (int j = i + 1; j < 5; j++) g.e[i][j] = g.e[j][i] = m >> k++ & 1;
  }
  return g;
}
static int trip(const G5 &g, int a, int b, int c) {
  int s = (g.c[a] + g.c[b] + g.c[c]) % 2 ? 1 : -1;
  int e = g.e[a][b] + g.e[a][c] + g.e[b][c];
  return s * max(e - 1, 0);
}
struct Ent {
  int i, j, h;
  long c;
};
struct Block {
  int t, f, ty;
  vi fl;
  map<int, int> ix;
  vector<Ent> ent;
};
static vector<int> Hs;
static map<int, int> Hix;
static vector<long> obj;
static vector<int> rowk;
static vector<vector<long>> RA, RB;
static vector<Block> BL;
static vector<int> canonOf;
// case data: 4-vertex graphs L (canonical codes, sorted), counts over the 120 orders of each 5-vertex graph H of
// [first four vertices induce L and the fifth is negative] (LQ) and [first four vertices induce L] (LA)
static vector<int> L4;
static map<int, int> L4ix;
static vector<vector<long>> LQ, LA;
static vector<int> canon4;
// localizing blocks: type sigma on t roots, flags on f vertices, 2f-t+1 <= 5; entries (i,j,h, count with z negative, count)
struct LEnt {
  int i, j, h;
  long cn, ca;
};
struct LBlock {
  int t, f, ty;
  vi fl;
  map<int, int> ix;
  vector<LEnt> ent;
};
static vector<LBlock> LB;
static void setup() {
  canonOf.assign(1 << 15, 0);
  vi all = {0, 1, 2, 3, 4};
  set<int> S;
  for (int m = 0; m < 1 << 15; m++) {
    int c = canon(decode(m), all, 0);
    canonOf[m] = c;
    S.insert(c);
  }
  Hs.assign(S.begin(), S.end());
  int N = Hs.size();
  for (int i = 0; i < N; i++) Hix[Hs[i]] = i;
  obj.assign(N, 0);
  map<int, pair<vector<long>, vector<long>>> R;
  map<int, map<array<int, 3>, long>> ent[2];
  for (int h = 0; h < N; h++) {
    G5 g = decode(Hs[h]);
    vi p = all;
    do { // average over all 120 orders; every density below is multiplied by 120
      obj[h] += trip(g, p[0], p[1], p[2]);
      int k = canon(g, {p[0], p[1], p[2]}, 0);
      auto &r = R[k];
      if (r.first.empty()) {
        r.first.assign(N, 0);
        r.second.assign(N, 0);
      }
      r.first[h]++;
      r.second[h] += ((g.c[p[3]] == g.c[p[4]]) ? 1 : -1) * g.e[p[3]][p[4]];
      for (int w = 0; w < 2; w++) {
        int t = w ? 3 : 1, f = w ? 4 : 3;
        vi root(p.begin(), p.begin() + t);
        int ty = code(g, root);
        if (ty != canon(g, root, 0)) continue;
        vi A(p.begin(), p.begin() + f), B = root;
        for (int i = f; i < 5; i++) B.push_back(p[i]);
        ent[w][ty][{canon(g, A, t), canon(g, B, t), h}]++;
      }
    } while (next_permutation(p.begin(), p.end()));
  }
  for (auto &r : R) {
    rowk.push_back(r.first);
    RA.push_back(r.second.first);
    RB.push_back(r.second.second);
  }
  // ---- case rows and localizing blocks
  {
    map<int, pair<vector<long>, vector<long>>> lin;
    map<array<int, 3>, map<array<int, 3>, array<long, 2>>> le;
    const int TF[4][2] = {{0, 1}, {0, 2}, {1, 2}, {2, 3}};
    for (int h = 0; h < N; h++) {
      G5 g = decode(Hs[h]);
      vi p = all;
      do {
        int k = canon(g, {p[0], p[1], p[2], p[3]}, 0);
        auto &r = lin[k];
        if (r.first.empty()) {
          r.first.assign(N, 0);
          r.second.assign(N, 0);
        }
        r.first[h] += !g.c[p[4]];
        r.second[h] += 1;
        for (auto &tf : TF) {
          int t = tf[0], f = tf[1];
          vi root(p.begin(), p.begin() + t);
          int ty = t ? code(g, root) : 0;
          if (t && ty != canon(g, root, 0)) continue;
          vi A(p.begin(), p.begin() + f), B = root;
          for (int i = f; i < 2 * f - t; i++) B.push_back(p[i]);
          int zz = p[2 * f - t];
          auto &x = le[{t, f, ty}][{canon(g, A, t), canon(g, B, t), h}];
          x[0] += !g.c[zz];
          x[1] += 1;
        }
      } while (next_permutation(p.begin(), p.end()));
    }
    for (auto &r : lin) {
      L4ix[r.first] = L4.size();
      L4.push_back(r.first);
      LQ.push_back(r.second.first);
      LA.push_back(r.second.second);
    }
    for (auto &T : le) {
      LBlock B;
      B.t = T.first[0];
      B.f = T.first[1];
      B.ty = T.first[2];
      set<int> F;
      for (auto &x : T.second) {
        F.insert(x.first[0]);
        F.insert(x.first[1]);
      }
      B.fl.assign(F.begin(), F.end());
      for (size_t i = 0; i < B.fl.size(); i++) B.ix[B.fl[i]] = i;
      for (auto &x : T.second) B.ent.push_back({B.ix[x.first[0]], B.ix[x.first[1]], x.first[2], x.second[0], x.second[1]});
      LB.push_back(B);
    }
  }
  for (int w = 0; w < 2; w++)
    for (auto &T : ent[w]) {
      Block B;
      B.t = w ? 3 : 1;
      B.f = w ? 4 : 3;
      B.ty = T.first;
      set<int> F;
      for (auto &x : T.second) {
        F.insert(x.first[0]);
        F.insert(x.first[1]);
      }
      B.fl.assign(F.begin(), F.end());
      for (size_t i = 0; i < B.fl.size(); i++) B.ix[B.fl[i]] = i;
      for (auto &x : T.second) B.ent.push_back({B.ix[x.first[0]], B.ix[x.first[1]], x.first[2], x.second});
      BL.push_back(B);
    }
}
// ---------- the families of block graphs
struct Fam {
  string name;
  int k;
  int K[4][4];
  int e[4];
  int var[4];
  int nv;
  int sdiv;
};
static Fam getfam(const string &n) {
  Fam F;
  memset(F.K, 0, sizeof F.K);
  F.name = n;
  F.sdiv = -1;
  auto E = [&](int i, int j) { F.K[i][j] = F.K[j][i] = 1; };
  if (n == "S3") {
    F.k = 4;
    int e[] = {1, -1, -1, -1}, v[] = {0, 1, 1, 1};
    copy(e, e + 4, F.e);
    copy(v, v + 4, F.var);
    for (int i = 1; i < 4; i++) {
      E(0, i);
      E(i, i);
    }
    F.nv = 2;
  } else if (n == "S2") {
    F.k = 3;
    int e[] = {1, -1, -1, 0}, v[] = {0, 1, 1, 0};
    copy(e, e + 4, F.e);
    copy(v, v + 4, F.var);
    for (int i = 1; i < 3; i++) {
      E(0, i);
      E(i, i);
    }
    F.nv = 2;
  } else if (n == "H") {
    F.k = 3;
    int e[] = {1, 1, -1, 0}, v[] = {0, 1, 2, 0};
    copy(e, e + 4, F.e);
    copy(v, v + 4, F.var);
    E(0, 0);
    E(1, 2);
    F.nv = 3;
  } else if (n == "B") {
    F.k = 4;
    int e[] = {1, 1, 1, -1}, v[] = {0, 1, 0, 2};
    copy(e, e + 4, F.e);
    copy(v, v + 4, F.var);
    E(0, 1);
    E(1, 1);
    E(1, 2);
    E(2, 3);
    F.nv = 3;
    F.sdiv = 2;
  } else
    die("unknown family");
  return F;
}
static void weights(const Fam &F, I t, I *x) {
  x[2] = I(0);
  if (F.name == "S3") {
    x[0] = I(1) - t;
    x[1] = t * inv(I(3));
  } // t = q
  else if (F.name == "S2") {
    x[0] = I(1) - t;
    x[1] = t * inv(I(2));
  } // t = q
  else if (F.name == "H") {
    I A = I(5) * t + I(1), B = I(1) + I(4) * t - t * t, C = t * (I(1) - t * t);
    I b = I(2) * C * inv(B + isqrt(B * B - I(4) * A * C));
    x[0] = t;
    x[1] = b;
    x[2] = I(1) - t - b;
  } // t = a ; (5a+1)b^2-(1+4a-a^2)b+a(1-a^2)=0
  else {
    I p = (I(1) + t - isqrt(I(5) * t * t - I(2) * t + I(1))) * I(0.5);
    x[0] = t;
    x[1] = p;
    x[2] = I(1) - I(2) * t - p;
  }
} // t = u ; p^2-(1+u)p+u-u^2=0
static Poly monom(const Fam &F, const vi &bl) {
  E3 e = {0, 0, 0};
  for (int b : bl) e[F.var[b]]++;
  Poly p;
  p[e] = 1;
  return p;
}
static int fcode(const Fam &F, const vi &phi, const vi &psi) {
  G5 g;
  vi b = phi;
  b.insert(b.end(), psi.begin(), psi.end());
  int n = b.size();
  for (int i = 0; i < n; i++) {
    g.c[i] = F.e[b[i]] > 0;
    for (int j = 0; j < n; j++) g.e[i][j] = (i != j) && F.K[b[i]][b[j]];
  }
  vi v(n);
  iota(v.begin(), v.end(), 0);
  return canon(g, v, phi.size());
}
template <class T> static void tuples(int k, int n, T f) {
  vi a(n, 0);
  while (1) {
    f(a);
    int i = n - 1;
    while (i >= 0 && ++a[i] == k) a[i--] = 0;
    if (i < 0) break;
  }
}
struct FamData {
  Fam F;
  Poly x8, y48;
  vector<vector<vector<Poly>>> ker, lker;
  vector<char> supp4;
  vector<vector<Poly>> drow;
  vector<char> tight;
  int d;
};
static FamData famdata(const string &name) {
  FamData D;
  Fam F = D.F = getfam(name);
  int k = F.k, N = Hs.size();
  for (int i = 0; i < k; i++)
    for (int j = 0; j < k; j++)
      if (F.K[i][j]) {
        addto(D.x8, monom(F, {i, j}), F.e[i] * F.e[j]);
        for (int l = 0; l < k; l++) {
          if (F.K[i][l]) addto(D.y48, monom(F, {i, j, l}), 3 * F.e[i] * F.e[j] * F.e[l] * 1);
          if (F.K[i][l] && F.K[j][l]) addto(D.y48, monom(F, {i, j, l}), -F.e[i] * F.e[j] * F.e[l]);
        }
      }
  // kernel vectors: one for every embedding of the type into the block graph (moment blocks, then localizing blocks)
  auto kernels = [&](int bt, int bf, int bty, const map<int, int> &bix, int nfl) {
    vector<vector<Poly>> ks;
    tuples(k, bt, [&](const vi &phi) {
      G5 g;
      for (int i = 0; i < bt; i++) {
        g.c[i] = F.e[phi[i]] > 0;
        for (int j = 0; j < bt; j++) g.e[i][j] = i != j && F.K[phi[i]][phi[j]];
      }
      vi v(bt);
      iota(v.begin(), v.end(), 0);
      if (bt && code(g, v) != bty) return;
      vector<Poly> r(nfl);
      tuples(k, bf - bt, [&](const vi &psi) {
        int c = fcode(F, phi, psi);
        if (!bix.count(c)) die("flag");
        addto(r[bix.at(c)], monom(F, psi), 1);
      });
      ks.push_back(r);
    });
    vector<vector<Poly>> u;
    for (auto &r : ks)
      if (find(u.begin(), u.end(), r) == u.end()) u.push_back(r);
    if (F.sdiv >= 0) {
      vector<char> rep(u.size(), 0);
      for (size_t i = 0; i < u.size(); i++)
        for (size_t j = 0; j < i; j++)
          if (!rep[j]) {
            vector<Poly> df = u[i];
            bool ok = true;
            for (size_t a = 0; a < df.size(); a++) {
              addto(df[a], u[j][a], -1);
              ok = ok && divvar(df[a], F.sdiv);
            }
            if (ok) {
              u[i] = df;
              rep[i] = 1;
              break;
            }
          }
    }
    return u;
  };
  for (auto &B : LB) D.lker.push_back(kernels(B.t, B.f, B.ty, B.ix, B.fl.size()));
  // 4-vertex graphs that occur in the block graph
  D.supp4.assign(L4.size(), 0);
  tuples(k, 4, [&](const vi &b) {
    G5 g;
    for (int i = 0; i < 4; i++) {
      g.c[i] = F.e[b[i]] > 0;
      for (int j = 0; j < 4; j++) g.e[i][j] = i != j && F.K[b[i]][b[j]];
    }
    int c = canon(g, {0, 1, 2, 3}, 0);
    if (!L4ix.count(c)) die("4-vertex graph");
    D.supp4[L4ix[c]] = 1;
  });
  for (auto &B : BL) {
    vector<vector<Poly>> ks;
    tuples(k, B.t, [&](const vi &phi) {
      vi none;
      G5 g;
      for (int i = 0; i < B.t; i++) {
        g.c[i] = F.e[phi[i]] > 0;
        for (int j = 0; j < B.t; j++) g.e[i][j] = i != j && F.K[phi[i]][phi[j]];
      }
      vi v(B.t);
      iota(v.begin(), v.end(), 0);
      if (code(g, v) != B.ty) return;
      vector<Poly> r(B.fl.size());
      tuples(k, B.f - B.t, [&](const vi &psi) {
        int c = fcode(F, phi, psi);
        if (!B.ix.count(c)) die("flag");
        addto(r[B.ix[c]], monom(F, psi), 1);
      });
      ks.push_back(r);
    });
    vector<vector<Poly>> u;
    for (auto &r : ks)
      if (find(u.begin(), u.end(), r) == u.end()) u.push_back(r);
    if (F.sdiv >= 0) {
      vector<char> rep(u.size(), 0);
      for (size_t i = 0; i < u.size(); i++)
        for (size_t j = 0; j < i; j++)
          if (!rep[j]) {
            vector<Poly> df = u[i];
            bool ok = true;
            for (size_t a = 0; a < df.size(); a++) {
              addto(df[a], u[j][a], -1);
              ok = ok && divvar(df[a], F.sdiv);
            }
            if (ok) {
              u[i] = df;
              rep[i] = 1;
              break;
            }
          }
    }
    D.ker.push_back(u);
  }
  // densities p_H of the 5-vertex graphs, and their derivatives in the block weights
  vector<Poly> p(N);
  vector<vector<Poly>> dp(k, vector<Poly>(N));
  tuples(k, 5, [&](const vi &b) {
    G5 g;
    for (int i = 0; i < 5; i++) {
      g.c[i] = F.e[b[i]] > 0;
      for (int j = 0; j < 5; j++) g.e[i][j] = i != j && F.K[b[i]][b[j]];
    }
    int h = Hix[canonOf[code(g, {0, 1, 2, 3, 4})]];
    addto(p[h], monom(F, b), 1);
    for (int i = 0; i < 5; i++) {
      vi r = b;
      r.erase(r.begin() + i);
      addto(dp[b[i]][h], monom(F, r), 1);
    }
  });
  D.tight.assign(N, 0);
  for (int h = 0; h < N; h++) D.tight[h] = !p[h].empty();
  D.drow.push_back(p);
  // tangent directions tau with sum tau = 0 and d(8x)(tau) = 0
  auto V = [&](int v, long c) {
    Poly q;
    E3 e = {0, 0, 0};
    e[v] = 1;
    q[e] = c;
    return q;
  };
  auto S = [&](Poly a, Poly b) {
    addto(a, b, 1);
    return a;
  };
  auto comb = [&](vector<Poly> tau, int divide) {
    Poly s0, s1;
    for (int i = 0; i < k; i++) {
      addto(s0, tau[i], 1);
      Poly h;
      for (int j = 0; j < k; j++)
        if (F.K[i][j]) addto(h, monom(F, {j}), 2 * F.e[i] * F.e[j]);
      addto(s1, mul(tau[i], h), 1);
    }
    if (!s0.empty() || !s1.empty()) die("tau is not tangent");
    vector<Poly> r(N);
    for (int h = 0; h < N; h++) {
      for (int i = 0; i < k; i++) addto(r[h], mul(tau[i], dp[i][h]), 1);
      if (divide >= 0 && !divvar(r[h], divide)) die("not divisible");
    }
    D.drow.push_back(r);
  };
  if (name == "H") comb({S(V(1, 1), V(2, -1)), S(V(0, -1), V(1, -1)), S(V(0, 1), V(2, 1))}, -1);
  if (name == "B") {
    Poly A = S(V(0, 6), V(1, 2)), mA = S(V(0, -6), V(1, -2)), C = S(V(0, 8), V(2, 2)), z;
    comb({A, V(2, -2), mA, V(2, 2)}, 2);
    Poly t1 = mul(A, Poly());
    Poly m2A;
    addto(m2A, A, -2);
    Poly mC;
    addto(mC, C, -1);
    comb({A, S(m2A, C), A, mC}, -1);
  }
  D.d = D.drow.size();
  return D;
}
// ---------- interval linear systems A X = R : enclosure of X, or false
static bool isolve(const vector<vector<I>> &A, const vector<vector<I>> &R, vector<vector<I>> &X) {
  int n = A.size();
  if (!n) {
    X.clear();
    return true;
  }
  int m = R[0].size();
  vector<vector<double>> a(n, vector<double>(2 * n, 0));
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) a[i][j] = mid(A[i][j]);
    a[i][n + i] = 1;
  }
  for (int c = 0; c < n; c++) {
    int p = c;
    for (int i = c; i < n; i++)
      if (fabs(a[i][c]) > fabs(a[p][c])) p = i;
    if (a[p][c] == 0) return false;
    swap(a[p], a[c]);
    double f = 1 / a[c][c];
    for (auto &v : a[c]) v *= f;
    for (int i = 0; i < n; i++)
      if (i != c) {
        double g = a[i][c];
        if (g != 0)
          for (int j = c; j < 2 * n; j++) a[i][j] -= g * a[c][j];
      }
  }
  double kap = 0;
  for (int i = 0; i < n; i++) {
    double s = 0;
    for (int j = 0; j < n; j++) {
      I v(i == j ? 1. : 0.);
      for (int l = 0; l < n; l++) v = v - I(a[i][n + l]) * A[l][j];
      s += mag(v);
    }
    kap = max(kap, s);
  }
  if (!(kap < 0.9)) return false;
  double den = -(kap - 1); // den <= 1-kap
  X.assign(n, vector<I>(m));
  for (int k = 0; k < m; k++) {
    vector<double> x(n);
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int l = 0; l < n; l++) s += a[i][n + l] * mid(R[l][k]);
      x[i] = s;
    }
    vector<I> r(n);
    for (int i = 0; i < n; i++) {
      I v = R[i][k];
      for (int j = 0; j < n; j++) v = v - A[i][j] * I(x[j]);
      r[i] = v;
    }
    double e = 0;
    vector<I> cr(n);
    for (int i = 0; i < n; i++) {
      I v(0);
      for (int l = 0; l < n; l++) v = v + I(a[i][n + l]) * r[l];
      cr[i] = v;
      e = max(e, mag(v));
    }
    double b = e / den;
    double rest = kap * b; // X-x = C r + (I-CA)(X-x)
    for (int i = 0; i < n; i++) X[i][k] = I(x[i]) + cr[i] + I(rest, rest, 0);
  }
  return true;
}
static bool posdef(const vector<vector<I>> &R) {
  int n = R.size();
  double shift = 0;
  vector<vector<I>> A(n, vector<I>(n));
  for (int i = 0; i < n; i++) {
    double s = 0;
    for (int j = 0; j < n; j++) {
      double m = mid(R[min(i, j)][max(i, j)]);
      A[i][j] = I(m);
      s += rad(R[min(i, j)][max(i, j)]);
    }
    shift = max(shift, s);
  }
  for (int i = 0; i < n; i++) A[i][i] = A[i][i] - I(shift);
  for (int c = 0; c < n; c++) {
    if (!(lo(A[c][c]) > 0)) return false;
    I f = inv(A[c][c]);
    for (int i = c + 1; i < n; i++) {
      I g = A[i][c] * f;
      for (int j = i; j < n; j++) {
        A[i][j] = A[i][j] - g * A[c][j];
        A[j][i] = A[i][j];
      }
    }
  }
  return true;
}
// ---------- certificate
struct Node {
  double t;
  vector<double> z;
};
struct Seg {
  vi P, drop;
};
struct Case {
  int sgn;
  double q0;
};
struct Cert {
  string fam;
  double eta;
  vector<Case> cs;
  int useloc;
  vector<vi> piv, lpiv;
  vector<Node> nd;
  vector<Seg> sg;
};
static Cert readc(const char *fn) {
  FILE *f = fopen(fn, "r");
  if (!f) die("cannot open certificate");
  Cert C;
  char b[64];
  int nn;
  long eta;
  int ncs;
  if (fscanf(f, "%63s %ld %d %d %d", b, &eta, &nn, &ncs, &C.useloc) != 5) die("header");
  C.fam = b;
  C.eta = ldexp((double)eta, -40);
  for (int i = 0; i < ncs; i++) {
    Case c;
    long q;
    if (fscanf(f, "%d %ld", &c.sgn, &q) != 2 || (c.sgn != 1 && c.sgn != -1)) die("case");
    c.q0 = ldexp((double)q, -40);
    C.cs.push_back(c);
  }
  auto rv = [&]() {
    int n;
    if (fscanf(f, "%d", &n) != 1) die("list");
    vi v(n);
    for (int &x : v)
      if (fscanf(f, "%d", &x) != 1) die("list");
    return v;
  };
  for (size_t i = 0; i < BL.size(); i++) C.piv.push_back(rv());
  if (C.useloc)
    for (size_t i = 0; i < LB.size(); i++) C.lpiv.push_back(rv());
  int nz = rowk.size();
  for (size_t i = 0; i < BL.size(); i++) {
    int m = BL[i].fl.size() - C.piv[i].size();
    nz += m * (m + 1) / 2;
  }
  for (size_t c = 0; c < C.cs.size(); c++) {
    nz += L4.size();
    if (C.useloc)
      for (size_t i = 0; i < LB.size(); i++) {
        int m = LB[i].fl.size() - C.lpiv[i].size();
        nz += m * (m + 1) / 2;
      }
  }
  for (int i = 0; i < nn; i++) {
    Node n;
    long long v;
    if (fscanf(f, "%lld", &v) != 1) die("node");
    n.t = ldexp((double)v, -50);
    n.z.resize(nz);
    for (double &x : n.z) {
      if (fscanf(f, "%lld", &v) != 1) die("node");
      x = ldexp((double)v, -30);
    }
    C.nd.push_back(n);
  }
  for (int i = 0; i + 1 < nn; i++) {
    Seg s;
    s.P = rv();
    s.drop = rv();
    C.sg.push_back(s);
  }
  fclose(f);
  return C;
}
struct Ver {
  Cert C;
  FamData D;
  int N, M;
  vector<vi> rest, lrest;
  vi off, nuoff;
  vector<vi> loff;
  vector<vector<int>> vb;
  bool exact;
  double worst;
  const char *why;
  vector<vector<vector<pair<int, long>>>> dens;
  Ver(const char *fn) {
    C = readc(fn);
    D = famdata(C.fam);
    N = Hs.size();
    M = rowk.size();
    exact = (C.eta == 0);
    int o = M;
    for (size_t b = 0; b < BL.size(); b++) {
      vi r;
      for (int i = 0; i < (int)BL[b].fl.size(); i++)
        if (find(C.piv[b].begin(), C.piv[b].end(), i) == C.piv[b].end()) r.push_back(i);
      rest.push_back(r);
      off.push_back(o);
      o += r.size() * (r.size() + 1) / 2;
      if (exact && C.piv[b].size() != D.ker[b].size()) die("pivot count");
    }
    if (C.useloc)
      for (size_t b = 0; b < LB.size(); b++) {
        vi r;
        for (int i = 0; i < (int)LB[b].fl.size(); i++)
          if (find(C.lpiv[b].begin(), C.lpiv[b].end(), i) == C.lpiv[b].end()) r.push_back(i);
        lrest.push_back(r);
        if (exact && C.lpiv[b].size() != D.lker[b].size()) die("localizing pivot count");
        if (!exact && C.lpiv[b].size()) die("localizing pivots in a certificate that is not tight");
      }
    for (size_t c = 0; c < C.cs.size(); c++) {
      nuoff.push_back(o);
      o += L4.size();
      vi lo_;
      if (C.useloc)
        for (size_t b = 0; b < LB.size(); b++) {
          lo_.push_back(o);
          o += lrest[b].size() * (lrest[b].size() + 1) / 2;
        }
      loff.push_back(lo_);
    }
    if (o != (int)C.nd[0].z.size()) die("length of the certificate vector");
    if (!exact) D.tight.assign(N, 0);
    // multipliers of the case constraints: nonnegative at every node (they are linear between nodes, so nonnegative
    // everywhere), and zero for the 4-vertex graphs that occur in the block graph if the certificate is tight
    for (auto &n : C.nd)
      for (size_t c = 0; c < C.cs.size(); c++)
        for (size_t l = 0; l < L4.size(); l++) {
          double v = n.z[nuoff[c] + l];
          if (v < 0) die("negative multiplier of a case constraint");
          if (exact && D.supp4[l] && v != 0) die("nonzero multiplier of a case constraint on a graph of the block graph");
        }
  }
  // Q = B R B^T with B from the kernel vectors (pivot rows solved so that k B = 0); used for moment and localizing blocks
  bool reduce(const vector<vector<Poly>> &ker, const vi &piv, const vi &rs, int m, const Ev &ev, const vector<I> &z, int q0, vector<vector<I>> &Q,
              vector<vector<I>> *Bout) {
    int r = piv.size(), n = rs.size();
    vector<vector<I>> Bm(m, vector<I>(n, I(0)));
    for (int a = 0; a < n; a++) Bm[rs[a]][a] = I(1);
    if (r) {
      vector<vector<I>> A(r, vector<I>(r)), R(r, vector<I>(n)), X;
      for (int i = 0; i < r; i++) {
        for (int j = 0; j < r; j++) A[i][j] = ev(ker[i][piv[j]]);
        for (int j = 0; j < n; j++) R[i][j] = -ev(ker[i][rs[j]]);
      }
      if (!isolve(A, R, X)) return false;
      for (int i = 0; i < r; i++)
        for (int j = 0; j < n; j++) Bm[piv[i]][j] = X[i][j];
    }
    vector<vector<I>> Rm(n, vector<I>(n)), BR(m, vector<I>(n));
    int q = q0;
    for (int j = 0; j < n; j++)
      for (int i = 0; i <= j; i++) Rm[i][j] = Rm[j][i] = z[q++];
    for (int i = 0; i < m; i++)
      for (int a = 0; a < n; a++) {
        I s(0);
        for (int c = 0; c < n; c++) s = s + Bm[i][c] * Rm[c][a];
        BR[i][a] = s;
      }
    Q.assign(m, vector<I>(m));
    for (int i = 0; i < m; i++)
      for (int j = i; j < m; j++) {
        I s(0);
        for (int c = 0; c < n; c++) s = s + BR[i][c] * Bm[j][c];
        Q[i][j] = Q[j][i] = s;
      }
    if (Bout) *Bout = Bm;
    return true;
  }
  // evaluates slacks s_H for the variables z at parameter interval t (weights x); if P given also the columns of the pivots
  struct Out {
    vector<I> s;
    vector<vector<I>> col;
  };
  bool eval(I t, const vector<I> &z, const vi *P, Out &o) {
    I x[3];
    weights(D.F, t, x);
    Ev ev;
    ev.set(x);
    I x8 = ev(D.x8), U = ev(D.y48) + I(C.eta);
    const I w = inv(I(120));
    o.s.assign(N, I(0));
    for (int h = 0; h < N; h++) o.s[h] = I(120) * U - I((double)obj[h]);
    for (int k = 0; k < M; k++)
      for (int h = 0; h < N; h++)
        if (RA[k][h] || RB[k][h]) o.s[h] = o.s[h] + z[k] * (I((double)RB[k][h]) - x8 * I((double)RA[k][h]));
    if (P) {
      o.col.assign(P->size(), vector<I>());
      for (size_t a = 0; a < P->size(); a++)
        if ((*P)[a] < M) {
          int k = (*P)[a];
          o.col[a].assign(N, I(0));
          for (int h = 0; h < N; h++) o.col[a][h] = (I((double)RB[k][h]) - x8 * I((double)RA[k][h])) * w;
        }
    }
    for (size_t b = 0; b < BL.size(); b++) {
      auto &B = BL[b];
      int m = B.fl.size(), r = C.piv[b].size(), n = rest[b].size();
      vector<vector<I>> Bm(m, vector<I>(n, I(0)));
      for (int a = 0; a < n; a++) Bm[rest[b][a]][a] = I(1);
      if (r) {
        vector<vector<I>> A(r, vector<I>(r)), R(r, vector<I>(n)), X;
        for (int i = 0; i < r; i++) {
          for (int j = 0; j < r; j++) A[i][j] = ev(D.ker[b][i][C.piv[b][j]]);
          for (int j = 0; j < n; j++) R[i][j] = -ev(D.ker[b][i][rest[b][j]]);
        }
        if (!isolve(A, R, X)) {
          why = "kernel";
          return false;
        }
        for (int i = 0; i < r; i++)
          for (int j = 0; j < n; j++) Bm[C.piv[b][i]][j] = X[i][j];
      }
      vector<vector<I>> Rm(n, vector<I>(n)), BR(m, vector<I>(n)), Q(m, vector<I>(m));
      int q = off[b];
      for (int j = 0; j < n; j++)
        for (int i = 0; i <= j; i++) Rm[i][j] = Rm[j][i] = z[q++];
      vector<char> isp(m, 0);
      for (int i : C.piv[b]) isp[i] = 1;
      vi pos(m, -1);
      for (int a = 0; a < n; a++) pos[rest[b][a]] = a;
      for (int i = 0; i < m; i++)
        for (int a = 0; a < n; a++)
          if (isp[i]) {
            I s(0);
            for (int c = 0; c < n; c++) s = s + Bm[i][c] * Rm[c][a];
            BR[i][a] = s;
          } else
            BR[i][a] = Rm[pos[i]][a];
      for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++) {
          if (isp[j]) {
            if (isp[i]) {
              I s(0);
              for (int c = 0; c < n; c++) s = s + BR[i][c] * Bm[j][c];
              Q[i][j] = s;
            }
          } else
            Q[i][j] = BR[i][pos[j]];
        }
      for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
          if (isp[j] && !isp[i]) Q[i][j] = Q[j][i];
      for (auto &e : B.ent) o.s[e.h] = o.s[e.h] - Q[e.i][e.j] * I((double)e.c);
      if (P)
        for (size_t a = 0; a < P->size(); a++) {
          int v = (*P)[a];
          if (v < off[b] || v >= off[b] + n * (n + 1) / 2) continue;
          int k = v - off[b], j = 0;
          while ((j + 1) * (j + 2) / 2 <= k) j++;
          int i = k - j * (j + 1) / 2;
          auto &cl = o.col[a];
          cl.assign(N, I(0));
          vector<vector<I>> dQ(m, vector<I>(m));
          for (int p = 0; p < m; p++)
            for (int l = 0; l < m; l++) {
              dQ[p][l] = Bm[p][i] * Bm[l][j];
              if (i != j) dQ[p][l] = dQ[p][l] + Bm[p][j] * Bm[l][i];
            }
          for (auto &e : B.ent)
            if (mag(dQ[e.i][e.j]) > 0) cl[e.h] = cl[e.h] - dQ[e.i][e.j] * I((double)e.c);
          for (auto &c : cl) c = c * w;
        }
    }
    // case constraints: linear multipliers and localizing matrices
    for (size_t c = 0; c < C.cs.size(); c++) {
      const Case &cs = C.cs[c];
      I sg((double)cs.sgn), q0(cs.q0);
      for (size_t l = 0; l < L4.size(); l++) {
        I nu = z[nuoff[c] + l];
        if (mag(nu) == 0) continue;
        for (int h = 0; h < N; h++)
          if (LA[l][h]) o.s[h] = o.s[h] - nu * sg * (I((double)LQ[l][h]) - q0 * I((double)LA[l][h]));
      }
      if (C.useloc)
        for (size_t b = 0; b < LB.size(); b++) {
          vector<vector<I>> Lm;
          if (!reduce(D.lker[b], exact ? C.lpiv[b] : vi(), lrest[b], LB[b].fl.size(), ev, z, loff[c][b], Lm, 0)) {
            why = "localizing kernel";
            return false;
          }
          for (auto &e : LB[b].ent) o.s[e.h] = o.s[e.h] - Lm[e.i][e.j] * sg * (I((double)e.cn) - q0 * I((double)e.ca));
        }
    }
    for (auto &s : o.s) s = s * w;
    return true;
  }
  bool cell(int g, double a, double b) {
    double t0 = C.nd[g].t, t1 = C.nd[g + 1].t;
    const Seg &S = C.sg[g];
    int np = S.P.size();
    vector<char> drop(N, 0);
    for (int h : S.drop) drop[h] = 1;
    vi keep;
    for (int h = 0; h < N; h++)
      if (D.tight[h] && !drop[h]) keep.push_back(h);
    if ((int)keep.size() != np || (exact && (int)S.drop.size() != D.d)) die("pivot/dropped counts");
    for (int h : S.drop)
      if (!D.tight[h]) die("dropped graph is not tight");
    I t(-a, b, 0), tm(0.5 * (a + b));
    auto zz = [&](I t) {
      I l = (t - I(t0)) * inv(I(t1) - I(t0));
      vector<I> z(C.nd[g].z.size());
      for (size_t i = 0; i < z.size(); i++) z[i] = I(C.nd[g].z[i]) + l * (I(C.nd[g + 1].z[i]) - I(C.nd[g].z[i]));
      return z;
    };
    vector<I> z = zz(t);
    Out o;
    if (exact) {
      vector<I> zm = zz(tm);
      if (!eval(tm, zm, &S.P, o)) return false;
      vector<vector<I>> A(np, vector<I>(np)), R(np, vector<I>(1)), X;
      for (int i = 0; i < np; i++) {
        for (int j = 0; j < np; j++) A[i][j] = o.col[j][keep[i]];
        R[i][0] = -o.s[keep[i]];
      }
      if (!isolve(A, R, X)) {
        why = "pivot system (midpoint)";
        return false;
      }
      for (int j = 0; j < np; j++) z[S.P[j]] = I(mid(zm[S.P[j]]) + mid(X[j][0])); // a floating-point guess, treated as an exact number
      if (!eval(t, z, &S.P, o)) return false;
      for (int i = 0; i < np; i++) {
        for (int j = 0; j < np; j++) A[i][j] = o.col[j][keep[i]];
        R[i][0] = -o.s[keep[i]];
      }
      if (!isolve(A, R, X)) {
        why = "pivot system";
        return false;
      }
      for (int h = 0; h < N; h++)
        if (!D.tight[h])
          for (int j = 0; j < np; j++) o.s[h] = o.s[h] + o.col[j][h] * X[j][0];
      for (int j = 0; j < np; j++) z[S.P[j]] = z[S.P[j]] + X[j][0];
      for (int h : S.drop) {
        I v = o.s[h];
        for (int j = 0; j < np; j++) v = v + o.col[j][h] * X[j][0];
        if (!(lo(v) <= 0 && v.H >= 0)) die("a dropped slack does not enclose 0");
      } // consistency test only
      I x[3];
      weights(D.F, t, x);
      Ev ev;
      ev.set(x);
      int d = D.d;
      vector<vector<I>> A2(d, vector<I>(d)), R2(d, vector<I>(1));
      for (int i = 0; i < d; i++)
        for (int j = 0; j < d; j++) A2[i][j] = ev(D.drow[i][S.drop[j]]);
      if (!isolve(A2, R2, X)) {
        why = "dropped rows";
        return false;
      }
    } else if (!eval(t, z, 0, o))
      return false;
    for (int h = 0; h < N; h++)
      if (!D.tight[h] && !(lo(o.s[h]) > 0)) {
        why = "slack";
        return false;
      }
    for (size_t b = 0; b < BL.size(); b++) {
      int n = rest[b].size(), q = off[b];
      vector<vector<I>> R(n, vector<I>(n));
      for (int j = 0; j < n; j++)
        for (int i = 0; i <= j; i++) R[i][j] = R[j][i] = z[q++];
      if (!posdef(R)) {
        why = "positive definiteness";
        return false;
      }
    }
    if (C.useloc)
      for (size_t c = 0; c < C.cs.size(); c++)
        for (size_t b = 0; b < LB.size(); b++) {
          int n = lrest[b].size(), q = loff[c][b];
          if (!n) continue;
          vector<vector<I>> R(n, vector<I>(n));
          for (int j = 0; j < n; j++)
            for (int i = 0; i <= j; i++) R[i][j] = R[j][i] = z[q++];
          if (!posdef(R)) {
            why = "positive definiteness (localizing)";
            return false;
          }
        }
    return true;
  }
};
int main(int c, char **v) {
  if (c == 2 && string(v[1]) == "--dump") { // prints the case data, for comparison with other implementations
    setup();
    printf("%d\n", (int)L4.size());
    for (size_t l = 0; l < L4.size(); l++) {
      printf("%d", L4[l]);
      for (size_t h = 0; h < Hs.size(); h++) printf(" %ld %ld", LQ[l][h], LA[l][h]);
      printf("\n");
    }
    printf("%d\n", (int)LB.size());
    for (auto &B : LB) {
      printf("%d %d %d %d", B.t, B.f, B.ty, (int)B.fl.size());
      for (int x : B.fl) printf(" %d", x);
      printf(" %d", (int)B.ent.size());
      for (auto &e : B.ent) printf(" %d %d %d %ld %ld", e.i, e.j, e.h, e.cn, e.ca);
      printf("\n");
    }
    return 0;
  }
  if (c < 2) die("usage: verify certificate [min cell width]");
  double wmin = c > 2 ? atof(v[2]) : 1e-9;
  fesetround(FE_UPWARD);
  setup();
  printf("%d graphs, %d multipliers, %d moment blocks, %d graphs on 4 vertices, %d localizing blocks\n", (int)Hs.size(), (int)rowk.size(), (int)BL.size(),
         (int)L4.size(), (int)LB.size());
  Ver V(v[1]);
  long tot = 0;
  clock_t T = clock();
  bool all = true;
  int nt = 0;
  for (char q : V.D.tight) nt += q;
  printf("family %s, %d nodes, %d tight graphs, eta = %.4g\n", V.C.fam.c_str(), (int)V.C.nd.size(), nt, V.C.eta);
  for (auto &cs : V.C.cs) printf("case constraint %s(q - %.12f) >= 0%s\n", cs.sgn > 0 ? "+" : "-", cs.q0, V.C.useloc ? ", with localizing matrices" : "");
  for (size_t g = 0; g + 1 < V.C.nd.size(); g++) {
    double a = V.C.nd[g].t, b = V.C.nd[g + 1].t;
    long n = 0;
    double pos = a, w = (b - a) / 8, mw = 1;
    bool ok = true;
    while (pos < b) {
      double e = min(b, pos + w);
      if (b - e < 0.25 * w) e = b;
      V.why = "";
      if (V.cell((int)g, pos, e)) {
        n++;
        mw = min(mw, e - pos);
        pos = e;
        w *= 1.4;
      } else {
        w = (e - pos) * 0.6;
        if (w < wmin) {
          printf("  FAILED near t=%.10f (%s)\n", pos, V.why);
          ok = false;
          break;
        }
      }
    }
    tot += n;
    all = all && ok;
    I x[3], y[3];
    weights(V.D.F, I(a), x);
    Ev ev;
    ev.set(x);
    I xa = ev(V.D.x8) * I(0.125);
    weights(V.D.F, I(b), y);
    ev.set(y);
    I xb = ev(V.D.x8) * I(0.125);
    printf("  t in [%.10f, %.10f]  x from %.12f to %.12f  %s, %ld cells, smallest %.1e, %.0fs\n", a, b, mid(xa), mid(xb),
           ok ? "verified" : "NOT VERIFIED", n, mw, double(clock() - T) / CLOCKS_PER_SEC);
    fflush(stdout);
  }
  printf("%s  (%ld cells)\n", all ? "ALL VERIFIED" : "FAILURE", tot);
  return all ? 0 : 1;
}
