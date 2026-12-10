// sub.c -- full lift of a ROW SUB-CONFIGURATION of an orbit matrix (independent of cf.c / cfpy / SAT models).
// Model (o19fullSAT notation): k rows a of K (each a full row: sum 18, sum of squares 36 for p = 19), columns j,
// cells S_aj subset of Z_p^*, |S_aj| = K_aj.  Conditions on the k rows ONLY:
//   rows partition Z_p^* (each label once per row), R1 (differences inside the cells of a row: each d != 0 exactly once),
//   R2 for every pair a < b (each d != 0 exactly once as y - x, x in S_aj, y in S_bj, same j), column disjointness.
// Search: exact-cover style.  Constraints = (row a, label x), (row a, R1 difference d), (pair a<b, R2 difference d).
// Options: label -> column; R1 d -> (column, x) placing {x, x+d} in cell (a,j); R2 d -> (column, x) placing x in (a,j), x+d in (b,j).
// Every constraint must be met by exactly one option, so branching on the constraint with the fewest options is complete.
// Symmetry: (i) multipliers: WLOG label 1 of row 0 is in cell (0,j0) (j0 = first largest cell of row 0) [proved: multiply by x^-1];
//           (ii) columns with the same K column vector and the same current contents are interchangeable: one option per class.
// usage: sub.exe ROW,ROW,...  [nodelim=N] [print]   (rows as digit strings, all of the same length MM)
// output: "SAT nodes N" (with the solution if print) | "UNSAT nodes N" | "UNKNOWN nodes N"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifndef P
#define P 19
#endif
#define MAXK 8
#define MAXM 20
typedef uint32_t U;
static const U ZS = ((1u << P) - 1) & ~1u;
static int k, MM, Kc[MAXK][MAXM];
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
static inline U bit(int d) { return 1u << md(d); }
static inline int pc(U x) { return __builtin_popcount(x); }
typedef struct { U cell[MAXK][MAXM]; U rowU[MAXK]; U colU[MAXM]; U r1[MAXK]; U r2[MAXK][MAXK]; } St;
static long long nodes, nodelim; static int aborted, printflag;
static int pidx(int a, int b) { return a < b ? 0 : 1; }
// check adding n (<=2) new elements; returns 1 if valid.
static int check_adds(const St *s, int n, const int *A, const int *J, const int *X) {
  U nr1[MAXK] = {0}, nr2[MAXK][MAXK]; memset(nr2, 0, sizeof nr2);
  for (int i = 0; i < n; i++) {
    int a = A[i], j = J[i], x = X[i];
    if (!x || !Kc[a][j]) return 0;
    if ((s->rowU[a] >> x & 1) || (s->colU[j] >> x & 1)) return 0;
    int incell = pc(s->cell[a][j]);
    for (int q = 0; q < i; q++) {
      if (X[q] == x && (A[q] == a || J[q] == j)) return 0;
      if (A[q] == a && J[q] == j) incell++;
    }
    if (incell + 1 > Kc[a][j]) return 0;
    // R1
    U cm = s->cell[a][j]; for (int q = 0; q < i; q++) if (A[q] == a && J[q] == j) cm |= 1u << X[q];
    for (U m = cm; m; m &= m - 1) { int e = __builtin_ctz(m); U d = bit(x - e) | bit(e - x);
      if ((s->r1[a] | nr1[a]) & d) return 0; nr1[a] |= d; }
    // R2
    for (int b = 0; b < k; b++) if (b != a && Kc[b][j]) {
      U om = s->cell[b][j]; for (int q = 0; q < i; q++) if (A[q] == b && J[q] == j) om |= 1u << X[q];
      int lo = a < b ? a : b, hi = a < b ? b : a;
      for (U m = om; m; m &= m - 1) { int y = __builtin_ctz(m); U d = a < b ? bit(y - x) : bit(x - y);
        if ((s->r2[lo][hi] | nr2[lo][hi]) & d) return 0; nr2[lo][hi] |= d; }
    }
  }
  return 1;
}
static void do_add(St *s, int a, int j, int x) {
  for (U m = s->cell[a][j]; m; m &= m - 1) { int e = __builtin_ctz(m); s->r1[a] |= bit(x - e) | bit(e - x); }
  for (int b = 0; b < k; b++) if (b != a) for (U m = s->cell[b][j]; m; m &= m - 1) { int y = __builtin_ctz(m);
    if (a < b) s->r2[a][b] |= bit(y - x); else s->r2[b][a] |= bit(x - y); }
  s->cell[a][j] |= 1u << x; s->rowU[a] |= 1u << x; s->colU[j] |= 1u << x;
}
static int rep[MAXM];
static void classes(const St *s) {
  for (int j = 0; j < MM; j++) { rep[j] = j;
    for (int i = 0; i < j; i++) { if (rep[i] != i) continue; int same = 1;
      for (int a = 0; a < k && same; a++) if (Kc[a][i] != Kc[a][j] || s->cell[a][i] != s->cell[a][j]) same = 0;
      if (same) { rep[j] = i; break; } } }
}
// option enumeration for a constraint: type 0 label (a,x), 1 R1 (a,d), 2 R2 (a,b,d).
// mode 0: count (stop at lim), mode 1: recurse
static int solve(const St *s);
static St sol;
static int tieR[MAXK][32], tieX[MAXK][32], useTie;   // tie: label x of row a must share its column with label tieX of row tieR
static int expand(const St *s, int *n, int *A, int *J, int *X) {
  if (!useTie) return 1;
  int n0 = *n;
  for (int i = 0; i < n0; i++) { int a = A[i], x = X[i], j = J[i]; int b = tieR[a][x]; if (b < 0) continue; int y = tieX[a][x];
    if (s->cell[b][j] >> y & 1) continue;
    if (s->rowU[b] >> y & 1) return 0;
    int inl = 0; for (int q = 0; q < *n; q++) if (A[q] == b && X[q] == y) { if (J[q] != j) return 0; inl = 1; }
    if (!inl) { A[*n] = b; J[*n] = j; X[*n] = y; (*n)++; } }
  return 1;
}
static int options(const St *s, int type, int a, int b, int v, int mode, int lim) {
  int cnt = 0; int A[4], J[4], X[4];
  for (int j = 0; j < MM; j++) {
    if (rep[j] != j) continue;
    if (type == 0) {
      if (!Kc[a][j]) continue;
      A[0] = a; J[0] = j; X[0] = v; int n = 1;
      if (!expand(s, &n, A, J, X) || !check_adds(s, n, A, J, X)) continue;
      if (!mode) { if (++cnt >= lim) return cnt; continue; }
      St z = *s; for (int q = 0; q < n; q++) do_add(&z, A[q], J[q], X[q]); if (solve(&z)) return 1;
    } else if (type == 1) {
      if (Kc[a][j] < 2) continue;
      for (int x = 1; x < P; x++) { int y = md(x + v); if (!y) continue;
        int n = 0; if (!(s->cell[a][j] >> x & 1)) { A[n] = a; J[n] = j; X[n] = x; n++; }
        if (!(s->cell[a][j] >> y & 1)) { A[n] = a; J[n] = j; X[n] = y; n++; }
        if (n == 0) continue;
        if (!expand(s, &n, A, J, X) || !check_adds(s, n, A, J, X)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        St z = *s; for (int q = 0; q < n; q++) do_add(&z, A[q], J[q], X[q]); if (solve(&z)) return 1; }
    } else {
      if (!Kc[a][j] || !Kc[b][j]) continue;
      for (int x = 1; x < P; x++) { int y = md(x + v); if (!y) continue;
        int n = 0; if (!(s->cell[a][j] >> x & 1)) { A[n] = a; J[n] = j; X[n] = x; n++; }
        if (!(s->cell[b][j] >> y & 1)) { A[n] = b; J[n] = j; X[n] = y; n++; }
        if (n == 0) continue;
        if (!expand(s, &n, A, J, X) || !check_adds(s, n, A, J, X)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        St z = *s; for (int q = 0; q < n; q++) do_add(&z, A[q], J[q], X[q]); if (solve(&z)) return 1; }
    }
  }
  return mode ? 0 : cnt;
}
static int solve(const St *s) {
  if (aborted) return 1;
  if (++nodes > nodelim) { aborted = 1; return 1; }
  int done = 1;
  for (int a = 0; a < k && done; a++) if (s->rowU[a] != ZS) done = 0;
  if (done) { sol = *s; return 1; }   // all cells full and no duplicate difference => all covers exact (counts match)
  classes(s);
  int bt = -1, ba = 0, bb = 0, bv = 0, best = 1 << 30;
  for (int a = 0; a < k; a++) for (int x = 1; x < P; x++) if (!(s->rowU[a] >> x & 1)) {
    int c = options(s, 0, a, 0, x, 0, best); if (c < best) { best = c; bt = 0; ba = a; bv = x; if (!c) return 0; } }
  for (int a = 0; a < k; a++) for (int d = 1; d <= (P - 1) / 2; d++) if (!(s->r1[a] >> d & 1)) {
    int c = options(s, 1, a, 0, d, 0, best); if (c < best) { best = c; bt = 1; ba = a; bv = d; if (!c) return 0; } }
  for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) for (int d = 1; d < P; d++) if (!(s->r2[a][b] >> d & 1)) {
    int c = options(s, 2, a, b, d, 0, best); if (c < best) { best = c; bt = 2; ba = a; bb = b; bv = d; if (!c) return 0; } }
  return options(s, bt, ba, bb, bv, 1, 0);
}
static int px[MAXM], py[MAXM], npr, PA, PB, shc[MAXM], nshc; static long long nsig;
// place pair t (in order) into an SH column; columns with the same K vector are interchangeable: pair t goes to the first
// free column of its class, and pairs going to the same class are in increasing order (multiset of pairs per class).
static int lastInClass[MAXM];
static int assign(St *s, int t, int dummy) {
  if (t == npr) { nsig++; St z = *s; return solve(&z); }
  for (int c = 0; c < nshc; c++) {
    int j = shc[c]; if (s->cell[PA][j]) continue;
    // class rep: first column (in shc order) with the same K vector that is still free
    int first = 1; for (int c2 = 0; c2 < c; c2++) { int j2 = shc[c2]; if (s->cell[PA][j2]) continue; int same = 1; for (int a = 0; a < k; a++) if (Kc[a][j2] != Kc[a][j]) same = 0; if (same) { first = 0; break; } }
    if (!first) continue;
    int A_[2] = {PA, PB}, J_[2] = {j, j}, X_[2] = {px[t], py[t]};
    if (!check_adds(s, 2, A_, J_, X_)) continue;
    St z = *s; do_add(&z, PA, j, px[t]); do_add(&z, PB, j, py[t]);
    if (assign(&z, t + 1, 0)) return 1;
    if (aborted) return 1;
  }
  return 0;
}
static int verify(const St *s) {   // independent full check of a solution
  for (int a = 0; a < k; a++) { U u = 0; for (int j = 0; j < MM; j++) { if (pc(s->cell[a][j]) != Kc[a][j]) return 0; if (u & s->cell[a][j]) return 0; u |= s->cell[a][j]; } if (u != ZS) return 0; }
  for (int j = 0; j < MM; j++) { U u = 0; for (int a = 0; a < k; a++) { if (u & s->cell[a][j]) return 0; u |= s->cell[a][j]; } }
  for (int a = 0; a < k; a++) { int c[P] = {0}; for (int j = 0; j < MM; j++) for (int x = 1; x < P; x++) for (int y = 1; y < P; y++) if (x != y && (s->cell[a][j] >> x & 1) && (s->cell[a][j] >> y & 1)) c[md(y - x)]++;
    for (int d = 1; d < P; d++) if (c[d] != 1) return 0; }
  for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) { int c[P] = {0}; for (int j = 0; j < MM; j++) for (int x = 1; x < P; x++) for (int y = 1; y < P; y++) if ((s->cell[a][j] >> x & 1) && (s->cell[b][j] >> y & 1)) c[md(y - x)]++;
    for (int d = 1; d < P; d++) if (c[d] != 1) return 0; }
  return 1;
}
int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: sub.exe ROW,ROW,... [nodelim=N] [print] [nosym]\n"); return 1; }
  nodelim = 4000000000LL; int nosym = 0;
  for (int i = 2; i < argc; i++) { if (!strncmp(argv[i], "nodelim=", 8)) nodelim = atoll(argv[i] + 8); if (!strcmp(argv[i], "print")) printflag = 1; if (!strcmp(argv[i], "nosym")) nosym = 1; }
  k = 0; MM = 0; const char *p = argv[1];
  while (*p) { int j = 0; while (*p && *p != ',') { Kc[k][j++] = *p - '0'; p++; } if (!MM) MM = j; if (j != MM) { fprintf(stderr, "bad row\n"); return 1; } k++; if (*p) p++; }
  for (int a = 0; a < k; a++) { int s1 = 0, s2 = 0; for (int j = 0; j < MM; j++) { s1 += Kc[a][j]; s2 += Kc[a][j] * Kc[a][j]; } if (s1 != P - 1 || s2 != 2 * (P - 1)) { fprintf(stderr, "row %d: sum %d sumsq %d\n", a, s1, s2); return 1; } }
  for (int a = 0; a < k; a++) for (int b = a + 1; b < k; b++) { int s = 0; for (int j = 0; j < MM; j++) s += Kc[a][j] * Kc[b][j]; if (s != P - 1) { fprintf(stderr, "rows %d,%d inner %d\n", a, b, s); return 1; } }
  St s; memset(&s, 0, sizeof s);
  // fixed placements fix=a:j:x,x;a:j:x  (rows indexed in the given order) and tied pairs pairs=a,b:x/y,x/y
  const char *fixs = 0, *prs = 0;
  for (int i = 2; i < argc; i++) { if (!strncmp(argv[i], "fix=", 4)) fixs = argv[i] + 4; if (!strncmp(argv[i], "pairs=", 6)) prs = argv[i] + 6; }
  if (fixs) { nosym = 1; const char *q = fixs;
    while (*q) { int a = atoi(q); while (*q != ':') q++; q++; int j = atoi(q); while (*q != ':') q++; q++;
      while (*q && *q != ';') { int x = atoi(q); int A_[1] = {a}, J_[1] = {j}, X_[1] = {x};
        if (!check_adds(&s, 1, A_, J_, X_)) { printf("UNSAT nodes 0 (fixed part inconsistent)\n"); return 0; }
        do_add(&s, a, j, x); while (*q && *q != ',' && *q != ';') q++; if (*q == ',') q++; }
      if (*q == ';') q++; } }
  if (!nosym) { int j0 = 0; for (int j = 0; j < MM; j++) if (Kc[0][j] > Kc[0][j0]) j0 = j; do_add(&s, 0, j0, 1); }
  int r;
  for (int a = 0; a < MAXK; a++) for (int x = 0; x < 32; x++) tieR[a][x] = -1;
  for (int i = 2; i < argc; i++) if (!strncmp(argv[i], "tie=", 4)) {
    const char *q = argv[i] + 4; int ta = atoi(q); while (*q != ',') q++; q++; int tb = atoi(q); while (*q != ':') q++; q++;
    while (*q) { int x = atoi(q); while (*q != '/') q++; q++; int y = atoi(q);
      tieR[ta][x] = tb; tieX[ta][x] = y; tieR[tb][y] = ta; tieX[tb][y] = x; while (*q && *q != ',') q++; if (*q) q++; }
    useTie = 1; }
  if (prs) {   // enumerate the assignment of the pairs to the columns where rows pa, pb are both 1, up to column classes
    int pa = atoi(prs); while (*prs != ',') prs++; prs++; int pb = atoi(prs); while (*prs != ':') prs++; prs++;
    while (*prs) { px[npr] = atoi(prs); while (*prs != '/') prs++; prs++; py[npr] = atoi(prs); npr++; while (*prs && *prs != ',') prs++; if (*prs) prs++; }
    PA = pa; PB = pb; nshc = 0;
    for (int j = 0; j < MM; j++) if (Kc[pa][j] == 1 && Kc[pb][j] == 1) shc[nshc++] = j;
    if (nshc != npr) { fprintf(stderr, "pairs %d vs columns %d\n", npr, nshc); return 1; }
    nsig = 0; r = assign(&s, 0, 0);
    fprintf(stderr, "sigma assignments tried %lld\n", nsig);
  } else r = solve(&s);
  if (aborted) { printf("UNKNOWN nodes %lld\n", nodes); return 0; }
  if (!r) { printf("UNSAT nodes %lld\n", nodes); return 0; }
  printf("SAT nodes %lld verify %d\n", nodes, verify(&sol));
  if (printflag) for (int a = 0; a < k; a++) { for (int j = 0; j < MM; j++) { printf(j ? ";" : ""); for (int x = 1; x < P; x++) if (sol.cell[a][j] >> x & 1) printf("%d.", x); } printf("\n"); }
  return 0;
}
