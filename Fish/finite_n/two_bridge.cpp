// The conjecture of Section 1.3 of the paper for all 2-bridge knots with N0 <= n <= N1 crossings (not part of any proof).
// Build: g++ -O2 -std=c++17 -o two_bridge two_bridge.cpp       Run: ./two_bridge 3 23
// Every 2-bridge knot is C(a_1,...,a_k) with a_1+...+a_k = n, a_1 >= 2, a_k >= 2 (a_1 = n >= 3 if k = 1), up to reversal and
// mirror image.  Its Gauss diagram is read off from the 4-plat; v_2 and v_3 are computed in integers by the formulas of
// Section 2.  Printed: the number of knots, the largest value of |v_3|-n^3 Y(v_2/n^2)-(n-1)/48, the number of knots for which it
// is 0, the largest value of |v_3|-n^3 Y(v_2/n^2), and the smallest value of |v_3|-n^3 Ymin(v_2/n^2) for v_2 > n^2/16.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
typedef long long ll;
typedef std::vector<int> vi;
struct Crossing { int p, top; }; // of the strands at heights p and p+1; top = 1 if the strand that goes up is over
// passages (over, under) and signs of all crossings; false if the plat is a link with several components
static bool gauss(const std::vector<Crossing> &c, const int *capL, const int *capR, vi &o, vi &u, vi &e) {
  int m = c.size(), pos = 0, t = 0; vi d1(m, 0), d2(m, 0); o.assign(m, 0); u.assign(m, 0); e.assign(m, 0);
  do {
    for (int i = 0; i < m; i++) {
      if (pos == c[i].p) { (c[i].top == 1 ? o : u)[i] = t++; d1[i] = 1; pos++; }
      else if (pos == c[i].p + 1) { (c[i].top == 1 ? u : o)[i] = t++; d2[i] = 1; pos--; }
    }
    pos = capR[pos];
    for (int i = m - 1; i >= 0; i--) {
      if (pos == c[i].p + 1) { (c[i].top == 1 ? o : u)[i] = t++; d1[i] = -1; pos--; }
      else if (pos == c[i].p) { (c[i].top == 1 ? u : o)[i] = t++; d2[i] = -1; pos++; }
    }
    pos = capL[pos];
  } while (pos != 0);
  if (t != 2 * m) return false;
  for (int k = 0; k < m; k++) e[k] = c[k].top * d1[k] * d2[k];
  return true;
}
static void invariants(int n, const vi &o, const vi &u, const vi &e, ll &v2, ll &v3) {
  static vi s, t, tau; static std::vector<char> A; s.assign(n, 0); t.assign(n, 0); tau.assign(n, 0); A.assign(n * n, 0);
  for (int i = 0; i < n; i++) { s[i] = std::min(o[i], u[i]); t[i] = std::max(o[i], u[i]); tau[i] = o[i] < u[i] ? e[i] : -e[i]; }
  auto in = [&](int x, int i) { return x > s[i] && x < t[i]; };
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (i != j) A[i * n + j] = in(s[j], i) != in(t[j], i);
  ll Et = 0, Ee = 0, hh = 0, tri = 0, lin = 0; // Et = -def/2
  for (int i = 0; i < n; i++) for (int j = 0; j < i; j++) if (A[i * n + j]) { Et += tau[i] * tau[j]; Ee += e[i] * e[j]; for (int k = 0; k < j; k++) if (A[i * n + k] && A[j * n + k]) tri += e[i] * e[j] * e[k]; }
  for (int i = 0; i < n; i++) {
    ll h = 0, a = 0; for (int j = 0; j < n; j++) if (A[i * n + j]) h += e[j];
    hh += e[i] * h * h;
    for (int j = 0; j < n; j++) if (j != i && !A[i * n + j]) for (int k = 0; k < j; k++) if (k != i && !A[i * n + k] && A[j * n + k] && in(s[j], i) == in(s[k], i)) a += tau[j] * tau[k];
    lin += e[i] * (a - Et);
  }
  ll x4 = Ee - Et, y48 = 3 * hh - 6 * tri + 6 * lin; assert(x4 % 4 == 0 && y48 % 48 == 0); v2 = x4 / 4; v3 = y48 / 48;
}
template <class F> static double root(F f, double lo, double hi) { for (int i = 0; i < 60; i++) { double m = (lo + hi) / 2; (f(m) < 0 ? lo : hi) = m; } return lo; }
static double Y48(double x) { // 48 Y(x) as the largest of the curves of Theorem 1
  double y = x <= 0 ? 12 * fabs(x) * sqrt(std::max(0., 1 + 16 * x)) : 24 * x - 1 + pow(std::max(0., 1 - 8 * x), 1.5);
  for (int m = 1; m < 400; m++) { double z = 1. / m, d = 1 + 8 * x * (2 + z); if (d < 0 || 8 * x > z + 1e-15) continue; double q = (1 + sqrt(d)) / (2 + z), p = 1 - q; y = std::max(y, 3 * p * q * (q - p) + 3 * z * p * q * q - 2 * z * z * q * q * q); }
  auto B = [](double a) { double A = 5 * a + 1, b = 1 + 4 * a - a * a, c = a * (1 - a * a); return (b - sqrt(b * b - 4 * A * c)) / (2 * A); }; auto P = [](double u) { return .5 * (1 + u - sqrt(5 * u * u - 2 * u + 1)); };
  if (x > .0028 && x < .0296) { double a = root([&](double a) { double b = B(a); return a * a - 2 * b * (1 - a - b) - 8 * x; }, .41, .57), b = B(a), c = 1 - a - b; y = std::max(y, 2 * a * a * a + 3 * b * c * (c - b)); }
  if (x > .0223 && x < .045) { double u = root([&](double u) { double p = P(u); return 4 * u * p - 2 * u * (1 - 2 * u - p) + p * p - 8 * x; }, .32, .4), p = P(u), s = 1 - 2 * u - p; y = std::max(y, 2 * p * p * p + 12 * u * p * p + 12 * u * u * p - 6 * u * p * s + 3 * u * s * s - 3 * u * u * s); }
  return y;
}
int main(int argc, char **argv) {
  if (argc < 3) { printf("usage: two_bridge N0 N1\n"); return 1; }
  const int L[4] = {1, 0, 3, 2}, odd[4] = {1, 0, 3, 2}, even[4] = {3, 2, 1, 0}; bool ok = true;
  for (int n = atoi(argv[1]); n <= atoi(argv[2]); n++) {
    ll count = 0, equal = 0; double n3 = (double)n * n * n, outer = -1e9, gap = 1e9; std::map<ll, double> cache; vi o, u, e;
    for (ll mask = 0; mask < (1LL << (n - 1)); mask++) {
      vi a(1, 1); for (int i = 0; i < n - 1; i++) if (mask >> i & 1) a.push_back(1); else a.back()++;
      if (a[0] == 1 || a.back() == 1 || vi(a.rbegin(), a.rend()) < a) continue;
      std::vector<Crossing> c; for (size_t i = 0; i < a.size(); i++) for (int j = 0; j < a[i]; j++) c.push_back(i % 2 ? Crossing{0, -1} : Crossing{1, 1});
      if (!gauss(c, L, a.size() % 2 ? odd : even, o, u, e)) continue;
      ll v2, v3; invariants(n, o, u, e, v2, v3); v3 = llabs(v3); count++; if (!cache.count(v2)) cache[v2] = n3 * Y48((double)v2 / n / n) / 48;
      double d = v3 - cache[v2] - (n - 1) / 48.; outer = std::max(outer, d); equal += fabs(d) < 1e-6; if (16 * v2 > n * n) { double s = sqrt(16. * v2 / n / n - 1); gap = std::min(gap, v3 - n3 * s * (3 + s * s) / 96); }
    }
    // equality only for T(2,n), n odd; for even n the inequality holds without the last term
    ok = ok && outer < 1e-6 && gap > -1e-6 && equal == n % 2 && (n % 2 || outer + (n - 1) / 48. < 1e-6);
    printf("n=%d: %lld knots, outer %.6f (0 for %lld knots), without last term %.6f, gap %.6f\n", n, count, outer, equal, outer + (n - 1) / 48., gap); fflush(stdout);
  }
  printf(ok ? "NO COUNTEREXAMPLE\n" : "COUNTEREXAMPLE\n"); return !ok;
}
