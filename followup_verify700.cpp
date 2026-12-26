// Independent follow-up verifier for Erdos #700 (written 2026-12-26).
// Recomputes f(n)=min_{1<k<=n/2} gcd(n,C(n,k)) for EVERY composite
// n <= 10^7, from scratch, and compares: composite count, #{f>sqrt(n)},
// #{f=n/P(n)}, #{f=n/Q(n)}, max f and its argmax, and the full list of
// (n,f(n)) with f(n)>sqrt(n) against f_gt_sqrt_1e7.txt byte-for-byte
// (as parsed pairs).  Also: direct all-k brute force (Legendre exponents) for n<=200
// (boost::multiprecision), known-value checks, tamper negative control.
// Method: f(n) divides n; if gcd(n,C(n,k))=d then n/d | k (from
// k*C(n,k)=n*C(n-1,k-1)), so testing divisors d of n in increasing order
// with k=(n/d)*t, 1<=t<=d/2, the first d attained is f(n); search is
// capped by f(n) <= n/Q(n) (Q = largest prime-power divisor, attained at
// k=Q) for n not a prime power, and f(p^a)=p.  gcd(n,C(n,k)) is evaluated
// prime-by-prime via Kummer's theorem.  Parallel over n-blocks (OpenMP).
// Build: g++ -O3 -fopenmp -o followup_verify700 followup_verify700.cpp
// Run:   nice -n 10 ./followup_verify700 [f_gt_sqrt_1e7.txt]
#include <bits/stdc++.h>
using namespace std;

static int vp_binom(int n, int k, int p) { // Kummer: carries adding k, n-k base p
  int a = k, b = n - k, carry = 0, v = 0;
  while (a || b) {
    int s = a % p + b % p + carry;
    carry = s >= p ? 1 : 0;
    v += carry;
    a /= p; b /= p;
  }
  return v;
}

int main(int argc, char** argv) {
  const int N = argc > 2 ? atoi(argv[2]) : 10000000;
  const char* listpath = argc > 1 ? argv[1] : "f_gt_sqrt_1e7.txt";
  // spf sieve
  vector<int> spf(N + 1, 0), primes;
  for (int i = 2; i <= N; i++) {
    if (!spf[i]) { spf[i] = i; primes.push_back(i); }
    for (int p : primes) {
      long long v = 1LL * i * p;
      if (v > N) break;
      spf[v] = p;
      if (p == spf[i]) break;
    }
  }
  spf[1] = 1;
  auto factorize = [&](int n, vector<pair<int,int>>& fac) {
    fac.clear();
    while (n > 1) { int p = spf[n], e = 0; while (n % p == 0) { n /= p; e++; } fac.push_back({p, e}); }
  };
  auto f_fast = [&](int n) -> int {
    int pf[8], pe_[8], nf = 0, m = n;
    while (m > 1) { int p = spf[m], e = 0; while (m % p == 0) { m /= p; e++; } pf[nf] = p; pe_[nf] = e; nf++; }
    if (nf == 1) return pf[0]; // prime power
    int Q = 1;
    for (int i = 0; i < nf; i++) { int q = 1; for (int j = 0; j < pe_[i]; j++) q *= pf[i]; Q = max(Q, q); }
    int bound = n / Q;
    int divs[512]; int nd = 1; divs[0] = 1;
    for (int i = 0; i < nf; i++) {
      int sz = nd, mul = 1;
      for (int e = 1; e <= pe_[i]; e++) { mul *= pf[i]; for (int j = 0; j < sz; j++) divs[nd++] = divs[j] * mul; }
    }
    sort(divs, divs + nd);
    for (int di = 0; di < nd; di++) {
      int d = divs[di];
      if (d > bound) break;
      if (d == 1) continue;
      int step = n / d;
      for (int t = 1; t <= d / 2; t++) {
        int k = step * t;
        long long g = 1; bool ok = true;
        for (int i = 0; i < nf; i++) {
          int v = min(pe_[i], vp_binom(n, k, pf[i]));
          for (int j = 0; j < v; j++) g *= pf[i];
          if (g > d || d % g != 0) { ok = false; break; }
        }
        if (ok && g == d) return d;
      }
    }
    return bound; // attained at k=Q
  };
  int fails = 0;
  // brute-force control n<=200 with exact binomials
  for (int n = 4; n <= 200; n++) {
    if (spf[n] == n) continue;
    int best = n;
    vector<pair<int,int>> fac; factorize(n, fac);
    for (int k = 1; k <= n / 2; k++) {
      long long g = 1;
      for (auto& pe : fac) { // Legendre exponent of p in C(n,k)
        int v = 0;
        for (long long q = pe.first; q <= n; q *= pe.first)
          v += n / q - k / q - (n - k) / q;
        v = min(v, pe.second);
        for (int i = 0; i < v; i++) g *= pe.first;
      }
      best = min(best, (int)g);
    }
    if (best != f_fast(n)) { printf("BRUTE MISMATCH n=%d brute=%d fast=%d\n", n, best, f_fast(n)); fails++; }
  }
  printf("[control] direct all-k brute force composite n<=200: %s\n", fails ? "FAIL" : "PASS");
  // known values (incl. minima not at a divisor k)
  vector<pair<int,int>> known = {{30,6},{195,13},{225,5},{252,9},{340,17},{12,3},{36,4}};
  for (auto& kv : known) if (f_fast(kv.first) != kv.second) { printf("KNOWN FAIL f(%d)\n", kv.first); fails++; }
  printf("[control] known values: done\n");

  auto t0 = chrono::steady_clock::now();
  long long composite = 0, gt = 0, eqP = 0, eqQ = 0;
  int maxf = 0, argmax = 0;
  vector<pair<int,int>> big;
  #pragma omp parallel
  {
    long long c_comp = 0, c_gt = 0, c_P = 0, c_Q = 0; int c_max = 0, c_arg = 0;
    vector<pair<int,int>> c_big;
    #pragma omp for schedule(dynamic, 20000)
    for (int n = 4; n <= N; n++) {
      if (spf[n] == n) continue;
      c_comp++;
      int f = f_fast(n);
      // P(n), Q(n)
      int m = n, P = 1, Q = 1;
      while (m > 1) { int p = spf[m], q = 1; while (m % p == 0) { m /= p; q *= p; } P = max(P, p); Q = max(Q, q); }
      if ((long long)f * f > n) { c_gt++; c_big.push_back({n, f}); }
      if (f == n / P) c_P++;
      if (f == n / Q) c_Q++;
      if (f > c_max) { c_max = f; c_arg = n; }
    }
    #pragma omp critical
    {
      composite += c_comp; gt += c_gt; eqP += c_P; eqQ += c_Q;
      if (c_max > maxf) { maxf = c_max; argmax = c_arg; }
      big.insert(big.end(), c_big.begin(), c_big.end());
    }
  }
  sort(big.begin(), big.end());
  double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  printf("[full] composite=%lld f>sqrt=%lld f=n/P=%lld f=n/Q=%lld maxf=%d at n=%d (%.1fs)\n",
         composite, gt, eqP, eqQ, maxf, argmax, sec);
  bool ok = N != 10000000 || (composite == 9335420 && gt == 157823 && eqP == 4589754 && eqQ == 4612695
            && maxf == 92825 && argmax == 9375325);
  printf("  headline counts %s\n", ok ? "PASS" : "FAIL");
  if (!ok) fails++;
  // compare full f>sqrt list
  if (N != 10000000) { printf("  (list comparison skipped for N<10^7)\n"); printf(fails ? "OVERALL FAIL (%d)\n" : "OVERALL PASS\n", fails); return fails ? 1 : 0; }
  ifstream in(listpath);
  if (!in) { printf("  cannot open %s\n", listpath); fails++; }
  else {
    vector<pair<int,int>> filelist; int a, b;
    while (in >> a >> b) filelist.push_back({a, b});
    bool lok = (filelist == big);
    printf("  f>sqrt list vs %s (%zu pairs): %s\n", listpath, filelist.size(), lok ? "PASS" : "FAIL");
    if (!lok) fails++;
    // negative control: tamper one entry
    if (!filelist.empty()) {
      auto tampered = filelist; tampered[0].second++;
      printf("[negative control] tampered list %s\n", tampered != big ? "DETECTED" : "MISSED");
      if (tampered == big) fails++;
    }
  }
  printf(fails ? "OVERALL FAIL (%d)\n" : "OVERALL PASS\n", fails);
  return fails ? 1 : 0;
}
