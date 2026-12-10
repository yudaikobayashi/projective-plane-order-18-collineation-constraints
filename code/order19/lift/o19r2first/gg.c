// gg.c -- "R2 first": column-free enumeration of the two-row lifts of rows A, B with GENERALIZED GROUPS, then the
// star filter (cf.c) generalized to items with big cells.
// Model (o19fullSAT notation): rows a, columns j, S_aj subset of Z_p^*, |S_aj| = K_aj; R1 (differences inside the cells
// of a row partition Z_p^*), R2 (for a != b, each d != 0 exactly once as y - x, x in S_aj, y in S_bj, same j),
// column disjointness.
// Groups: columns with the same (K_A, K_B) (not both 0).  Inside a group the columns are interchangeable for R1(A),
// R1(B), R2(A,B) [proved: these conditions only see the multiset of column contents].  An ITEM = (S_A, S_B) of one column.
// Stage 1 enumerates the multisets of items per group (no column labels) by exact cover over
//   R2(A,B) differences, R1(A) and R1(B) difference classes, labels of A and of B
// (branching on the uncovered item with the fewest options; items of a group are unordered, an option either extends an
//  existing partial item or opens a new one -> every two-row solution is produced exactly once per normalisation).
// Multiplier normalisation [proved]: label 1 of side s0 lies in some item of group g0 (multiply by e^-1 for an element e
// of that part).  Redundancy factor = n_g0 * k_s0(g0) (1 if g0 is a single column with k = 1).
// Stage 2 (star, as cf.c sec 1, NOTES o19r4cut2): for every other row r, R1(r), R2(A,r), R2(B,r), disjointness,
// with a common assignment sigma of items to the columns of each group.  Necessary condition [proved].
// usage: gg.exe KSTRING A B MODE [opts]
//   KSTRING: rows separated by ',' (MM digits each).  opts: T (transpose K), rows=r1,r2,.. (star rows; default none),
//   g0=G s0=S (normalisation; default automatic), split=D W w (work split at decision depth D), done=FILE out=FILE,
//   nodelim=N (per star check), leafprint
//   MODE count : stage 1 only, count two-row solutions
//   MODE run   : stage 1 + star; prints survivors
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#ifndef P
#define P 19
#endif
#define MM (P - 2)
typedef uint32_t U; typedef uint64_t U64;
static const U FULL = (1u << P) - 1;
static const U ZS = ((1u << P) - 1) & ~1u;
static int K[MM][MM];
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
static inline U bit(int d) { return 1u << md(d); }
static inline int pc(U x) { return __builtin_popcount(x); }

// ---------------- groups ----------------
static int RA, RB; static int goff[MM];
static int NGR, gka[MM], gkb[MM], gn[MM], gcols[MM][MM], colgrp[MM], cgi[MM], NG;
static void setup_groups(void) {
  NGR = 0; NG = 0;
  for (int j = 0; j < MM; j++) {
    int a = K[RA][j], b = K[RB][j]; colgrp[j] = -1;
    if (!a && !b) continue;
    int g; for (g = 0; g < NGR; g++) if (gka[g] == a && gkb[g] == b) break;
    if (g == NGR) { gka[g] = a; gkb[g] = b; gn[g] = 0; NGR++; }
    gcols[g][gn[g]++] = j; colgrp[j] = g;
  }
  for (int g = 0; g < NGR; g++) for (int t = 0; t < gn[g]; t++) cgi[gcols[g][t]] = NG++;
  for (int g = 0, o = 0; g < NGR; g++) { goff[g] = o; o += gn[g]; }
}

// ---------------- stage 1: two-row solutions ----------------
typedef struct { U usedA, usedB, r1A, r1B, r2; signed char ni[MM]; U iA[MM], iB[MM]; } PS;

// add x to A-part (if x) and y to B-part (if y) of item i of group g (i == ni: new item).  apply: modify ps.
static int add_xy(PS *ps, int g, int i, int x, int y, int apply) {
  U a = i < ps->ni[g] ? ps->iA[goff[g]+i] : 0, b = i < ps->ni[g] ? ps->iB[goff[g]+i] : 0;
  U r1a = ps->r1A, r1b = ps->r1B, r2 = ps->r2;
  if (x) {
    if ((ps->usedA >> x & 1) || pc(a) >= gka[g] || (b >> x & 1)) return 0;
    U nd = 0; int c = 0; for (U m = a; m; m &= m - 1) { int e = __builtin_ctz(m); nd |= bit(x - e) | bit(e - x); c += 2; }
    if (pc(nd) != c || (nd & r1a)) return 0; r1a |= nd;
    U n2 = 0; c = 0; for (U m = b; m; m &= m - 1) { int e = __builtin_ctz(m); n2 |= bit(e - x); c++; }
    if (pc(n2) != c || (n2 & r2)) return 0; r2 |= n2;
    a |= 1u << x;
  }
  if (y) {
    if ((ps->usedB >> y & 1) || pc(b) >= gkb[g] || (a >> y & 1)) return 0;
    U nd = 0; int c = 0; for (U m = b; m; m &= m - 1) { int e = __builtin_ctz(m); nd |= bit(y - e) | bit(e - y); c += 2; }
    if (pc(nd) != c || (nd & r1b)) return 0; r1b |= nd;
    U n2 = 0; c = 0; for (U m = a; m; m &= m - 1) { int e = __builtin_ctz(m); n2 |= bit(y - e); c++; }
    if (pc(n2) != c || (n2 & r2)) return 0; r2 |= n2;
    b |= 1u << y;
  }
  if (apply) {
    if (i == ps->ni[g]) ps->ni[g]++;
    ps->iA[goff[g]+i] = a; ps->iB[goff[g]+i] = b; ps->r1A = r1a; ps->r1B = r1b; ps->r2 = r2;
    if (x) ps->usedA |= 1u << x; if (y) ps->usedB |= 1u << y;
  }
  return 1;
}

// check (no apply): add x and/or y (nonzero) to side s (0 = A, 1 = B) of item i of group g
static int add_same(const PS *ps, int g, int i, int s, int x, int y) {
  int isnew = i >= ps->ni[g];
  U a = isnew ? 0 : ps->iA[goff[g] + i], b = isnew ? 0 : ps->iB[goff[g] + i];
  U me = s ? b : a, ot = s ? a : b, used = s ? ps->usedB : ps->usedA, r1 = s ? ps->r1B : ps->r1A, r2 = ps->r2; int cap = s ? gkb[g] : gka[g];
  int add[2] = {x, y}, na = 0;
  for (int q = 0; q < 2; q++) { int t = add[q]; if (!t) continue; na++;
    if ((used >> t & 1) || (ot >> t & 1) || (me >> t & 1)) return 0;
    U nd = 0; int c = 0; for (U m = me; m; m &= m - 1) { int e = __builtin_ctz(m); nd |= bit(t - e) | bit(e - t); c += 2; }
    if (pc(nd) != c || (nd & r1)) return 0; r1 |= nd;
    U n2 = 0; c = 0; for (U m = ot; m; m &= m - 1) { int e = __builtin_ctz(m); n2 |= s ? bit(t - e) : bit(e - t); c++; }
    if (pc(n2) != c || (n2 & r2)) return 0; r2 |= n2;
    me |= 1u << t; }
  if (pc(me) > cap) return 0;
  return 1;
}
static long long n1nodes, n1leaves, n1lim = (long long)4e18; static int ab1, exactMRV;
static long long nsurv, nunk;
static inline U rot(U m, int a) { a = md(a); if (!a) return m; return ((m << a) | (m >> (P - a))) & FULL; }
static int splitD = -1, splitW = 1, splitw = 0; static long long subid; static char *doneSet; static long long doneCap;
static FILE *doneF;
static int leaf_pair(const PS *ps);
static int rec1(PS *ps, int depth);
static int inner; static int compRec(PS *ps, int t, int cnt, U cm, int last, int minPrev); static int completeB(PS *ps); static int bOracle(const PS *ps); static int finalFill(PS *ps);
// option loop for one exact-cover item. kind 0: R2 diff d; 1: R1A class d; 2: R1B class d; 3: label d of A; 4: label d of B.
// mode 0: count (stop at lim); mode 1: recurse
static int opts(PS *ps, int kind, int d, int mode, int lim, int depth) {
  int cnt = 0;
  for (int g = 0; g < NGR; g++) {
    if (kind == 0 && (!gka[g] || !gkb[g])) continue;
    if (kind == 1 && gka[g] < 2) continue;
    if (kind == 2 && gkb[g] < 2) continue;
    if (kind == 3 && !gka[g]) continue;
    if (kind == 4 && !gkb[g]) continue;
    int imax = ps->ni[g] < gn[g] ? ps->ni[g] : ps->ni[g] - 1;
    for (int i = 0; i <= imax; i++) {
      U a = i < ps->ni[g] ? ps->iA[goff[g]+i] : 0, b = i < ps->ni[g] ? ps->iB[goff[g]+i] : 0;
      if (kind >= 3) {
        int x = kind == 3 ? d : 0, y = kind == 4 ? d : 0;
        if (!add_xy(ps, g, i, x, y, 0)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        PS z = *ps; add_xy(&z, g, i, x, y, 1); if (rec1(&z, depth + 1)) return 1; continue;
      }
      for (int x = 1; x < P; x++) {
        int y = md(x + d); if (!y) continue;
        int x2, y2;   // what to add
        if (kind == 0) {
          int inA = a >> x & 1, inB = b >> y & 1; if (inA && inB) continue;
          x2 = inA ? 0 : x; y2 = inB ? 0 : y;
          if (!add_xy(ps, g, i, x2, y2, 0)) continue;
          if (!mode) { if (++cnt >= lim) return cnt; continue; }
          PS z = *ps; add_xy(&z, g, i, x2, y2, 1); if (rec1(&z, depth + 1)) return 1;
        } else {
          U m = kind == 1 ? a : b; int in1 = m >> x & 1, in2 = m >> y & 1; if (in1 && in2) continue;
          // add the missing ones (one or two elements of the same part)
          PS z; int ok = 1;
          if (!mode) { if (!add_same(ps, g, i, kind == 2, in1 ? 0 : x, in2 ? 0 : y)) continue; }
          else { z = *ps;
            if (!in1) ok = kind == 1 ? add_xy(&z, g, i, x, 0, 1) : add_xy(&z, g, i, 0, x, 1);
            if (ok && !in2) { int ii = i; ok = kind == 1 ? add_xy(&z, g, ii, y, 0, 1) : add_xy(&z, g, ii, 0, y, 1); }
            if (!ok) continue; }
          if (!mode) { if (++cnt >= lim) return cnt; continue; }
          if (rec1(&z, depth + 1)) return 1;
        }
      }
    }
  }
  return mode ? 0 : cnt;
}
static int rec1(PS *ps, int depth) {
  if (ab1) return 1;
  if (++n1nodes > n1lim) { ab1 = 1; return 1; }
  if (depth == splitD) {
    long long id = subid++;
    if (id % splitW != splitw) return 0;
    if (doneSet && id < doneCap && doneSet[id]) return 0;
    splitD = -splitD - 1000;   // disable while inside
    int r = rec1(ps, depth + 1);
    splitD = -(splitD + 1000);
    if (doneF && !ab1) { fprintf(doneF, "%lld\n", id); fflush(doneF); }
    return r;
  }
  if (inner) {   // outer-A mode: only R2(A,B) differences are branched; B-only cells are completed at the end
    if (inner == 3) { if (ps->r2 == ZS) return finalFill(ps); }
    else if (inner == 4) { if (ps->r2 == ZS) return compRec(ps, 0, 0, 0, 0, 0); }
    else if (inner == 1) {
      if (ps->r2 == ZS) return completeB(ps);
      if (!bOracle(ps)) return 0;
    } else if (ps->r2 == ZS && ps->r1B == ZS && ps->usedB == ZS) return completeB(ps);
    int bd = -1, bk = 0, best = 1 << 30;
    if (inner >= 3) {   // fast bit-parallel upper bounds
      U fA = ZS & ~ps->usedA, fB = ZS & ~ps->usedB; U XA[MM + MM], XB[MM + MM]; int n = 0;
      for (int g = 0; g < NGR; g++) { if (!gka[g] || !gkb[g]) continue;
        for (int i = 0; i < ps->ni[g]; i++) { U a = ps->iA[goff[g] + i], b = ps->iB[goff[g] + i];
          U xa = pc(a) < gka[g] ? (a | fA) & ~b : a, xb = pc(b) < gkb[g] ? (b | fB) & ~a : b;
          if (xa == a && xb == b) continue; XA[n] = xa; XB[n] = xb; n++; }
        if (ps->ni[g] < gn[g]) { XA[n] = fA; XB[n] = fB; n++; } }
      for (U m = ZS & ~ps->r2; m; m &= m - 1) { int d = __builtin_ctz(m); int c = 0;
        for (int t = 0; t < n && c < best; t++) c += pc(XA[t] & rot(XB[t], -d));
        if (c < best) { best = c; bd = d; if (!c) return 0; } }
    } else
    for (U m = ZS & ~ps->r2; m; m &= m - 1) { int d = __builtin_ctz(m); int c = opts(ps, 0, d, 0, best, depth); if (c < best) { best = c; bd = d; if (!c) return 0; } }
    if (inner == 2) {
      for (int d = 1; d <= (P - 1) / 2; d++) if (!(ps->r1B >> d & 1)) { int c = opts(ps, 2, d, 0, best, depth); if (c < best) { best = c; bk = 2; bd = d; if (!c) return 0; } }
      if (best > 1) for (U m = ZS & ~ps->usedB; m; m &= m - 1) { int d = __builtin_ctz(m); int c = opts(ps, 4, d, 0, best, depth); if (c < best) { best = c; bk = 4; bd = d; if (!c) return 0; } }
    }
    if ((n1nodes & 0xFFFFFF) == 0) fprintf(stderr, "  progress nodes %lld pairs %lld surv %lld\n", n1nodes, n1leaves, nsurv);
    if (bd < 0) return 0;
    return opts(ps, bk, bd, 1, 0, depth);
  }
  if (ps->usedA == ZS && ps->usedB == ZS) { n1leaves++; return leaf_pair(ps); }
  // MRV with fast upper bounds (bit-parallel, ignores the secondary difference clashes); exact count only if exactMRV.
  int bk = -1, bd = -1, best = 1 << 30;
  if (exactMRV) {
    for (U m = ZS & ~ps->r2; m; m &= m - 1) { int d = __builtin_ctz(m); int c = opts(ps, 0, d, 0, best, depth); if (c < best) { best = c; bk = 0; bd = d; if (!c) return 0; } }
  } else {
    U fA = ZS & ~ps->usedA, fB = ZS & ~ps->usedB;
    U XA[MM][MM + 1], XB[MM][MM + 1]; int nx[MM];
    for (int g = 0; g < NGR; g++) { int n = 0;
      for (int i = 0; i < ps->ni[g]; i++) { U a = ps->iA[goff[g]+i], b = ps->iB[goff[g]+i];
        U xa = pc(a) < gka[g] ? (a | fA) & ~b : a, xb = pc(b) < gkb[g] ? (b | fB) & ~a : b;
        if (xa == a && xb == b) continue;   // full item
        XA[g][n] = xa; XB[g][n] = xb; n++; }
      if (ps->ni[g] < gn[g]) { XA[g][n] = gka[g] ? fA : 0; XB[g][n] = gkb[g] ? fB : 0; n++; }
      nx[g] = n; }
    for (U m = ZS & ~ps->r2; m; m &= m - 1) { int d = __builtin_ctz(m); int c = 0;
      for (int g = 0; g < NGR && c < best; g++) if (gka[g] && gkb[g]) for (int t = 0; t < nx[g]; t++) c += pc(XA[g][t] & rot(XB[g][t], -d));
      if (c < best) { best = c; bk = 0; bd = d; if (!c) return 0; } }
    for (int s = 0; s < 2; s++) { U r1 = s ? ps->r1B : ps->r1A;
      for (int d = 1; d <= (P - 1) / 2; d++) if (!(r1 >> d & 1)) { int c = 0;
        for (int g = 0; g < NGR && c < best; g++) if ((s ? gkb[g] : gka[g]) >= 2) for (int t = 0; t < nx[g]; t++) { U X = s ? XB[g][t] : XA[g][t]; c += pc(X & rot(X, -d)); }
        if (c < best) { best = c; bk = 1 + s; bd = d; if (!c) return 0; } } }
  }
  if (best > 1) {
    for (U m = ZS & ~ps->usedA; m; m &= m - 1) { int d = __builtin_ctz(m); int c = opts(ps, 3, d, 0, best, depth); if (c < best) { best = c; bk = 3; bd = d; if (!c) return 0; } }
    for (U m = ZS & ~ps->usedB; m; m &= m - 1) { int d = __builtin_ctz(m); int c = opts(ps, 4, d, 0, best, depth); if (c < best) { best = c; bk = 4; bd = d; if (!c) return 0; } }
  }
  if (bk < 0) return 0;   // nothing left to cover but labels unused: impossible
  if ((n1nodes & 0xFFFFFF) == 0) fprintf(stderr, "  progress nodes %lld pairs %lld surv %lld subid %lld\n", n1nodes, n1leaves, nsurv, subid);
  return opts(ps, bk, bd, 1, 0, depth);
}

// ---------------- stage 2: star (cf.c generalised to mask items) ----------------
static int nItem[MM]; static U imA[MM][MM], imB[MM][MM];
typedef struct {
  int r;
  int ne; int ek[10];
  int nbg; int bgcol[MM];
  int n1g[MM], n0g[MM]; int onecols[MM][MM], zerocols[MM][MM];
  U64 *hk; unsigned char *hv; int hcap, hcnt;
} Row;
static Row rows[MM]; static int nrows;
static void setup_row(Row *R, int r) {
  memset(R, 0, sizeof *R); R->r = r;
  for (int j = 0; j < MM; j++) if (K[r][j] >= 2 && colgrp[j] >= 0) R->bgcol[R->nbg++] = j;
  for (int j = 0; j < MM; j++) if (K[r][j] >= 2 && colgrp[j] < 0) R->ek[R->ne++] = K[r][j];
  for (int a = 0; a < R->ne; a++) for (int b = a + 1; b < R->ne; b++) if (R->ek[b] > R->ek[a]) { int t = R->ek[a]; R->ek[a] = R->ek[b]; R->ek[b] = t; }
  for (int j = 0; j < MM; j++) if (colgrp[j] >= 0) {
    int g = colgrp[j];
    if (K[r][j] == 1) R->onecols[g][R->n1g[g]++] = j; else if (K[r][j] == 0) R->zerocols[g][R->n0g[g]++] = j;
  }
  R->hcap = 1 << 16; R->hk = calloc(R->hcap, sizeof(U64)); R->hv = calloc(R->hcap, 1); R->hcnt = 0;
}
static int ph4_k[10], ph4_n;
static int ph4_rec(int ci, int cnt, U cm, int last, U used, U R1) {
  if (ci == ph4_n) return R1 == ZS;
  if (cnt == ph4_k[ci]) return ph4_rec(ci + 1, 0, 0, 0, used | cm, R1);
  for (int t = last + 1; t < P; t++) {
    if ((used | cm) >> t & 1) continue;
    U nd = 0; int ok = 1;
    for (int e = 1; e < P && ok; e++) if (cm >> e & 1) { U a = bit(t - e), b = bit(e - t); if ((nd | R1) & (a | b)) ok = 0; nd |= a | b; }
    if (!ok) continue;
    if (ph4_rec(ci, cnt + 1, cm | (1u << t), t, used, R1 | nd)) return 1;
  }
  return 0;
}
static int ph4(Row *R, U used, U R1) {
  if (R->ne == 0) return R1 == ZS;
  U64 key = ((U64)used << 20) | R1 | (1ull << 62);
  U64 h = key * 0x9E3779B97F4A7C15ull; int idx = (int)(h >> 40) & (R->hcap - 1);
  while (R->hk[idx]) { if (R->hk[idx] == key) return R->hv[idx]; idx = (idx + 1) & (R->hcap - 1); }
  ph4_n = R->ne; memcpy(ph4_k, R->ek, sizeof ph4_k);
  int res = ph4_rec(0, 0, 0, 0, used, R1);
  if (R->hcnt * 2 > R->hcap) {
    int oc = R->hcap; U64 *ok = R->hk; unsigned char *ov = R->hv;
    R->hcap *= 2; R->hk = calloc(R->hcap, sizeof(U64)); R->hv = calloc(R->hcap, 1);
    for (int i = 0; i < oc; i++) if (ok[i]) { U64 hh = ok[i] * 0x9E3779B97F4A7C15ull; int id = (int)(hh >> 40) & (R->hcap - 1); while (R->hk[id]) id = (id + 1) & (R->hcap - 1); R->hk[id] = ok[i]; R->hv[id] = ov[i]; }
    free(ok); free(ov);
    idx = (int)(h >> 40) & (R->hcap - 1); while (R->hk[idx]) idx = (idx + 1) & (R->hcap - 1);
  }
  R->hk[idx] = key; R->hv[idx] = (unsigned char)res; R->hcnt++;
  return res;
}
typedef struct {
  U used, L1, L2, R1;
  U bm[MM]; signed char bcap[MM], bitem[MM];
  U itFree[MM], itOne[MM];
  signed char n1rem[MM];
} St;
static long long totEx, totExists, totLeaf2, totPh4;
static int grpEnum = 1, printSpec, exactStar;
static inline U rotS(U m, int a) { a = md(a); if (!a) return m; return ((m << a) | (m >> (P - a))) & FULL; }
static Row *CR; static const U *CDOM; static U oneMask[MM];
static long long nodes, nodelim; static int aborted, bad_leaf;
static inline int place_ok(const St *s, int t, U sa, U sb, U cm, U *n1, U *n2, U *nr) {
  if ((s->used | sa | sb) >> t & 1) return 0;
  U a1 = 0, a2 = 0, ar = 0; int c1 = 0, c2 = 0, cr = 0;
  for (U m = sa; m; m &= m - 1) { int a = __builtin_ctz(m); a1 |= bit(t - a); c1++; }
  if (pc(a1) != c1 || (a1 & s->L1)) return 0;
  for (U m = sb; m; m &= m - 1) { int b = __builtin_ctz(m); a2 |= bit(t - b); c2++; }
  if (pc(a2) != c2 || (a2 & s->L2)) return 0;
  for (U m = cm; m; m &= m - 1) { int e = __builtin_ctz(m); ar |= bit(t - e) | bit(e - t); cr += 2; }
  if (pc(ar) != cr || (ar & s->R1)) return 0;
  *n1 = a1; *n2 = a2; *nr = ar; return 1;
}
static int match_cols(const int *cols, int ncol, U items) {
  if (pc(items) != ncol) return 0;
  int matchItem[32]; for (int i = 0; i < 32; i++) matchItem[i] = -1;
  for (int t = 0; t < ncol; t++) {
    int qcol[32], qh = 0, qt = 0, parentCol[32], viaItem[32]; U seen = 0, vis = 1u << t; int found = 0, endItem = -1, endCol = -1;
    qcol[qt++] = t; parentCol[t] = -1; viaItem[t] = -1;
    while (qh < qt && !found) {
      int c = qcol[qh++]; U al = CDOM[cgi[cols[c]]] & items & ~seen;
      while (al) { int it = __builtin_ctz(al); al &= al - 1; seen |= 1u << it;
        if (matchItem[it] < 0) { found = 1; endItem = it; endCol = c; break; }
        int c2 = matchItem[it]; if (!(vis >> c2 & 1)) { vis |= 1u << c2; parentCol[c2] = c; viaItem[c2] = it; qcol[qt++] = c2; } }
    }
    if (!found) return 0;
    int c = endCol, it = endItem;
    while (c >= 0) { int prev = viaItem[c]; matchItem[it] = c; it = prev; c = parentCol[c]; }
  }
  return 1;
}
static int leaf2(const St *s) {
  totLeaf2++;
  for (int b = 0; b < CR->nbg; b++) if (s->bcap[b] || s->bitem[b] < 0) { bad_leaf++; return 0; }
  for (int g = 0; g < NGR; g++) {
    if (s->n1rem[g]) { bad_leaf++; return 0; }
    if (!match_cols(CR->onecols[g], CR->n1g[g], s->itOne[g])) return 0;
    if (!match_cols(CR->zerocols[g], CR->n0g[g], s->itFree[g])) return 0;
  }
  return ph4(CR, s->used, s->R1);
}
static int ex_rec(const St *s);
static int cover(const St *s, int u, int d, int mode, int lim) {
  int cnt = 0; U n1, n2, nr;
  for (int b = 0; b < CR->nbg; b++) if (s->bcap[b] > 0) {
    int j = CR->bgcol[b], g = colgrp[j], gi = cgi[j];
    if (s->bitem[b] >= 0) {
      int i = s->bitem[b]; U X = u ? imB[g][i] : imA[g][i];
      for (U mx = X; mx; mx &= mx - 1) { int x = __builtin_ctz(mx); int t = md(x + d); if (!t) continue;
        if (!place_ok(s, t, imA[g][i], imB[g][i], s->bm[b], &n1, &n2, &nr)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] |= 1u << t; z.bcap[b]--;
        if (ex_rec(&z)) return 1; }
    } else {
      for (U m = s->itFree[g] & CDOM[gi]; m; m &= m - 1) { int i = __builtin_ctz(m); U X = u ? imB[g][i] : imA[g][i];
        for (U mx = X; mx; mx &= mx - 1) { int x = __builtin_ctz(mx); int t = md(x + d); if (!t) continue;
          if (!place_ok(s, t, imA[g][i], imB[g][i], 0, &n1, &n2, &nr)) continue;
          if (!mode) { if (++cnt >= lim) return cnt; continue; }
          St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] = 1u << t; z.bcap[b]--; z.bitem[b] = (signed char)i; z.itFree[g] &= ~(1u << i);
          if (ex_rec(&z)) return 1; } }
    }
  }
  for (int g = 0; g < NGR; g++) if (s->n1rem[g] > 0) {
    for (U m = s->itFree[g] & oneMask[g]; m; m &= m - 1) { int i = __builtin_ctz(m); U X = u ? imB[g][i] : imA[g][i];
      for (U mx = X; mx; mx &= mx - 1) { int x = __builtin_ctz(mx); int t = md(x + d); if (!t) continue;
        if (!place_ok(s, t, imA[g][i], imB[g][i], 0, &n1, &n2, &nr)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.itFree[g] &= ~(1u << i); z.itOne[g] |= 1u << i; z.n1rem[g]--;
        if (ex_rec(&z)) return 1; } }
  }
  return mode ? 0 : cnt;
}
static int ex_rec(const St *s) {
  totEx++;
  if (aborted) return 1;
  if (++nodes > nodelim) { aborted = 1; return 1; }
  if (s->L1 == ZS && s->L2 == ZS) return leaf2(s);
  int bu = -1, bd = -1, best = 1 << 30;
  if (exactStar) {
  for (int u = 0; u < 2; u++) { U unc = ZS & ~(u ? s->L2 : s->L1);
    for (U m = unc; m; m &= m - 1) { int d = __builtin_ctz(m); int c = cover(s, u, d, 0, best);
      if (c < best) { best = c; bu = u; bd = d; if (!c) return 0; } } }
  } else {   // bit-parallel upper bounds (ignore secondary clashes); exact enumeration only for the chosen difference
    U Xs[2][64], Ex[64]; int ns = 0;
    for (int b = 0; b < CR->nbg; b++) if (s->bcap[b] > 0) { int j = CR->bgcol[b], g = colgrp[j], gi = cgi[j];
      if (s->bitem[b] >= 0) { int i = s->bitem[b]; Xs[0][ns] = imA[g][i]; Xs[1][ns] = imB[g][i]; Ex[ns] = s->used | imA[g][i] | imB[g][i] | s->bm[b]; ns++; }
      else for (U m = s->itFree[g] & CDOM[gi]; m && ns < 64; m &= m - 1) { int i = __builtin_ctz(m); Xs[0][ns] = imA[g][i]; Xs[1][ns] = imB[g][i]; Ex[ns] = s->used | imA[g][i] | imB[g][i]; ns++; } }
    for (int g = 0; g < NGR; g++) if (s->n1rem[g] > 0) for (U m = s->itFree[g] & oneMask[g]; m && ns < 64; m &= m - 1) { int i = __builtin_ctz(m); Xs[0][ns] = imA[g][i]; Xs[1][ns] = imB[g][i]; Ex[ns] = s->used | imA[g][i] | imB[g][i]; ns++; }
    for (int u = 0; u < 2; u++) { U unc = ZS & ~(u ? s->L2 : s->L1);
      for (U m = unc; m; m &= m - 1) { int d = __builtin_ctz(m); int c = 0;
        for (int t = 0; t < ns && c < best; t++) c += pc(rotS(Xs[u][t], d) & ~Ex[t] & ZS);
        if (c < best) { best = c; bu = u; bd = d; if (!c) return 0; } } }
  }
  return cover(s, bu, bd, 1, 0);
}

// as cf.c: big cells of r in single-column groups (content known) by set enumeration first, then exact cover
static int fixbig(St *s, int b, int last) {
  if (aborted) return 1;
  while (b < CR->nbg && ((!grpEnum && gn[colgrp[CR->bgcol[b]]] != 1) || s->bcap[b] == 0)) { b++; last = 0; }
  if (b == CR->nbg) return ex_rec(s);
  if (++nodes > nodelim) { aborted = 1; return 1; }
  int j = CR->bgcol[b], g = colgrp[j], gi = cgi[j];
  if (s->bitem[b] < 0 && gn[g] > 1) {   // choose the item of this group column first
    for (U m = s->itFree[g] & CDOM[gi]; m; m &= m - 1) { int i = __builtin_ctz(m);
      St z = *s; z.bitem[b] = (signed char)i; z.itFree[g] &= ~(1u << i); if (fixbig(&z, b, 0)) return 1; }
    return 0;
  }
  int it = s->bitem[b] < 0 ? 0 : s->bitem[b];
  U sa = imA[g][it], sb = imB[g][it], n1, n2, nr;
  for (int t = last + 1; t < P; t++) {
    if (!place_ok(s, t, sa, sb, s->bm[b], &n1, &n2, &nr)) continue;
    St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] |= 1u << t; z.bcap[b]--;
    if (z.bitem[b] < 0) { z.bitem[b] = 0; z.itFree[g] &= ~1u; }   // single-column group
    if (fixbig(&z, b, z.bcap[b] ? t : 0)) return 1;
  }
  return 0;
}
static int exists_row(Row *R, const U *dom) {
  totExists++;
  CR = R; CDOM = dom;
  for (int g = 0; g < NGR; g++) { oneMask[g] = 0; for (int t = 0; t < R->n1g[g]; t++) oneMask[g] |= dom[cgi[R->onecols[g][t]]]; }
  St s; memset(&s, 0, sizeof s);
  for (int b = 0; b < R->nbg; b++) { s.bcap[b] = (signed char)K[R->r][R->bgcol[b]]; s.bitem[b] = -1; }
  for (int g = 0; g < NGR; g++) { s.itFree[g] = (1u << nItem[g]) - 1; s.n1rem[g] = (signed char)R->n1g[g]; }
  return fixbig(&s, 0, 0);
}
static long long snodes;
static int dom_ok(const U *dom) {
  for (int i = 0; i < NG; i++) if (!dom[i]) return 0;
  for (int g = 0; g < NGR; g++) { if (gn[g] < 2) continue; U all = (1u << nItem[g]) - 1;
    const U *save = CDOM; CDOM = dom; int ok = match_cols(gcols[g], gn[g], all); CDOM = save; if (!ok) return 0; }
  return 1;
}
static int lastDead;
static int sigma_rec(U *dom, int depth) {
  if (++snodes > nodelim) { aborted = 1; return 1; }
  int bc = -1, bs = 99;
  for (int i = 0; i < NG; i++) { int c = pc(dom[i]); if (c > 1 && c < bs) { bs = c; bc = i; } }
  for (int k = 0; k < nrows; k++) { long long sv = nodes; nodes = 0; aborted = 0;
    int e = exists_row(&rows[k], dom); nodes = sv;
    if (aborted) return 1;
    if (!e) { if (depth == 0) lastDead = rows[k].r; return 0; }
  }
  if (bc < 0) return 1;
  int g = -1; for (int gg = 0; gg < NGR && g < 0; gg++) for (int t = 0; t < gn[gg]; t++) if (cgi[gcols[gg][t]] == bc) g = gg;
  for (U m = dom[bc]; m; m &= m - 1) { int i = __builtin_ctz(m);
    U nd[MM]; memcpy(nd, dom, sizeof nd); nd[bc] = 1u << i;
    for (int t = 0; t < gn[g]; t++) { int gi = cgi[gcols[g][t]]; if (gi != bc) nd[gi] &= ~(1u << i); }
    if (!dom_ok(nd)) continue;
    if (sigma_rec(nd, depth + 1)) return 1; }
  if (depth == 0) lastDead = 200;
  return 0;
}
static long long killrow[MM + 2]; static int leafprint; static FILE *outF;
static void print_pair(FILE *f, const PS *ps) {
  for (int g = 0; g < NGR; g++) { fprintf(f, " g%d:", g);
    for (int i = 0; i < ps->ni[g]; i++) { fprintf(f, "%s", i ? "|" : "");
      for (int x = 1; x < P; x++) if (ps->iA[goff[g]+i] >> x & 1) fprintf(f, "%d.", x);
      fprintf(f, "/");
      for (int x = 1; x < P; x++) if (ps->iB[goff[g]+i] >> x & 1) fprintf(f, "%d.", x); } }
}
static int leaf_pair(const PS *ps) {
  // sanity: all items full
  for (int g = 0; g < NGR; g++) { if (ps->ni[g] != gn[g]) { fprintf(stderr, "BUG ni\n"); exit(3); }
    for (int i = 0; i < gn[g]; i++) if (pc(ps->iA[goff[g]+i]) != gka[g] || pc(ps->iB[goff[g]+i]) != gkb[g]) { fprintf(stderr, "BUG item\n"); exit(3); } }
  if (ps->r1A != ZS || ps->r1B != ZS || ps->r2 != ZS) { fprintf(stderr, "BUG cover\n"); exit(3); }
  if (leafprint) { printf("PAIR"); print_pair(stdout, ps); printf("\n"); }
  if (!nrows) return 0;
  for (int g = 0; g < NGR; g++) { nItem[g] = gn[g]; for (int i = 0; i < gn[g]; i++) { imA[g][i] = ps->iA[goff[g]+i]; imB[g][i] = ps->iB[goff[g]+i]; } }
  U dom[MM]; for (int g = 0; g < NGR; g++) for (int t = 0; t < gn[g]; t++) dom[cgi[gcols[g][t]]] = (1u << nItem[g]) - 1;
  int ok = 1, saven = nrows; aborted = 0; lastDead = -1;
  for (int k = 1; k <= saven && ok; k++) { nrows = k; snodes = 0; aborted = 0; ok = sigma_rec(dom, 0); if (aborted) break; }
  nrows = saven;
  if (aborted) { nunk++; ok = 1; }
  else if (!ok) killrow[lastDead >= 200 ? MM + 1 : lastDead]++;
  if (ok) { nsurv++; FILE *f = outF ? outF : stdout; fprintf(f, "%s", aborted ? "UNK" : "SURV"); print_pair(f, ps); fprintf(f, "\n"); fflush(f); }
  if (bad_leaf) { fprintf(stderr, "WARNING bad leaf %d\n", bad_leaf); bad_leaf = 0; }
  return 0;
}


// [proved necessary] once every big B cell in a core group (k_A >= 1) is full, R1(B) must be completable by the B-only
// big cells using labels not yet used by B (later B singletons only remove labels).  Memoised on (usedB, r1B).
static int obk[10], nobk; static U64 *ohk; static unsigned char *ohv; static int ohcap = 1 << 20, ohcnt; static long long noracle, noracleFail;
static int orc_rec(int ci, int cnt, U cm, int last, U used, U R1, int minPrev) {
  if (ci == nobk) return R1 == ZS;
  if (cnt == obk[ci]) { int same = ci + 1 < nobk && obk[ci + 1] == obk[ci]; return orc_rec(ci + 1, 0, 0, 0, used | cm, R1, same ? __builtin_ctz(cm) : 0); }
  for (int t = last + 1; t < P; t++) {
    if ((used | cm) >> t & 1) continue;
    if (cnt == 0 && t <= minPrev) continue;
    U nd = 0; int ok = 1;
    for (U m = cm; m && ok; m &= m - 1) { int e = __builtin_ctz(m); U a = bit(t - e), b = bit(e - t); if ((nd | R1) & (a | b)) ok = 0; nd |= a | b; }
    if (!ok) continue;
    if (orc_rec(ci, cnt + 1, cm | (1u << t), t, used, R1 | nd, minPrev)) return 1;
  }
  return 0;
}
static int coreBig[MM][2], ncoreBig;  // (group, unused)
static int bOracle(const PS *ps) {
  for (int g = 0; g < NGR; g++) if (gka[g] >= 1 && gkb[g] >= 2) {
    if (ps->ni[g] < gn[g]) return 1;
    for (int i = 0; i < gn[g]; i++) if (pc(ps->iB[goff[g]+i]) < gkb[g]) return 1;
  }
  if (!ohk) { ohk = calloc(ohcap, sizeof(U64)); ohv = calloc(ohcap, 1);
    nobk = 0; for (int g = 0; g < NGR; g++) if (gka[g] == 0 && gkb[g] >= 2) for (int i = 0; i < gn[g]; i++) obk[nobk++] = gkb[g];
    for (int a = 0; a < nobk; a++) for (int b = a + 1; b < nobk; b++) if (obk[b] > obk[a]) { int t = obk[a]; obk[a] = obk[b]; obk[b] = t; } }
  U64 key = ((U64)ps->usedB << 20) | ps->r1B | (1ull << 62);
  U64 h = key * 0x9E3779B97F4A7C15ull; int idx = (int)(h >> 40) & (ohcap - 1);
  while (ohk[idx]) { if (ohk[idx] == key) return ohv[idx]; idx = (idx + 1) & (ohcap - 1); }
  noracle++;
  int r = orc_rec(0, 0, 0, 0, ps->usedB, ps->r1B, 0);
  if (!r) noracleFail++;
  if (ohcnt * 2 < ohcap) { ohk[idx] = key; ohv[idx] = (unsigned char)r; ohcnt++; }
  return r;
}
// ---------------- outer-A mode ----------------
// B-only groups (k_A = 0): big cells by increasing elements, cells of one group in increasing order of their minimum;
// R1(B) must become exact.  (0,1) and (1,0) groups take the leftover labels (one way).
static int bog[MM], nbog;  // B-only big groups
static long long ncomp;
static int compRec(PS *ps, int t, int cnt, U cm, int last, int minPrev) {
  if (t == nbog) {
    if (ps->r1B != ZS) return 0;
    if (inner == 3) { PS z3 = *ps; return rec1(&z3, 0); }
    PS z = *ps; U LB = ZS & ~z.usedB, LA = ZS & ~z.usedA;
    for (int g = 0; g < NGR; g++) {
      if (gka[g] == 0 && gkb[g] == 1) { for (int i = 0; i < gn[g]; i++) { int y = __builtin_ctz(LB); LB &= LB - 1; z.iA[goff[g]+i] = 0; z.iB[goff[g]+i] = 1u << y; } z.ni[g] = gn[g]; }
      if (gka[g] == 1 && gkb[g] == 0) { for (int i = 0; i < gn[g]; i++) { int x = __builtin_ctz(LA); LA &= LA - 1; z.iA[goff[g]+i] = 1u << x; z.iB[goff[g]+i] = 0; } z.ni[g] = gn[g]; }
    }
    if (LA || LB) { fprintf(stderr, "BUG leftovers\n"); exit(3); }
    z.usedA = z.usedB = ZS; n1leaves++; ncomp++;
    return leaf_pair(&z);
  }
  int g = bog[t], i = ps->ni[g];
  if (cnt == gkb[g]) {   // cell complete
    PS z = *ps; z.iA[goff[g]+i] = 0; z.iB[goff[g]+i] = cm; z.ni[g]++; z.usedB |= cm;
    int mn = __builtin_ctz(cm);
    if (z.ni[g] == gn[g]) return compRec(&z, t + 1, 0, 0, 0, 0);
    return compRec(&z, t, 0, 0, mn, mn);
  }
  for (int y = last + 1; y < P; y++) {
    if ((ps->usedB | cm) >> y & 1) continue;
    if (cnt == 0 && y <= minPrev) continue;
    U nd = 0; int c = 0; for (U m = cm; m; m &= m - 1) { int e = __builtin_ctz(m); nd |= bit(y - e) | bit(e - y); c += 2; }
    if (pc(nd) != c || (nd & ps->r1B)) continue;
    PS z = *ps; z.r1B |= nd;
    if (compRec(&z, t, cnt + 1, cm | (1u << y), y, minPrev)) return 1;
  }
  return 0;
}
static long long ncores;

static int finalFill(PS *ps) {
  PS z = *ps; U LA = ZS & ~z.usedA, LB = ZS & ~z.usedB;
  for (int g = 0; g < NGR; g++) {
    if (gka[g] == 1 && gkb[g] == 0) { for (int i = z.ni[g]; i < gn[g]; i++) { if (!LA) return 0; int x = __builtin_ctz(LA); LA &= LA - 1; z.iA[goff[g] + i] = 1u << x; z.iB[goff[g] + i] = 0; } z.ni[g] = gn[g]; }
    if (gka[g] == 0 && gkb[g] == 1) { for (int i = z.ni[g]; i < gn[g]; i++) { if (!LB) return 0; int y = __builtin_ctz(LB); LB &= LB - 1; z.iA[goff[g] + i] = 0; z.iB[goff[g] + i] = 1u << y; } z.ni[g] = gn[g]; }
  }
  if (LA || LB) return 0;
  z.usedA = z.usedB = ZS; n1leaves++; ncores++; return leaf_pair(&z);
}
// phase 1 (inner 3): B big cells in core groups (k_A >= 1, k_B >= 2), element by element (increasing); in groups with
// k_A = 1 the items are created in increasing order of their A label.  Then phase 2: the R1(B) oracle and the B-only
// big cells (compRec), then phase 3: remaining R2 differences (singletons) by exact cover.
static int coreG[MM], ncoreG; static long long nph1;
static int ph1(PS *ps, int t, int i, int cnt, int last, int prevx) {
  if (t == ncoreG) { if (!bOracle(ps)) return 0; nph1++; if (inner == 4) return rec1(ps, 0); return compRec(ps, 0, 0, 0, 0, 0); }
  int g = coreG[t];
  if (i == gn[g]) return ph1(ps, t + 1, 0, 0, 0, 0);
  if (cnt == gkb[g]) { int nx = gka[g] == 1 ? __builtin_ctz(ps->iA[goff[g] + i]) : 0; return ph1(ps, t, i + 1, 0, 0, nx); }
  if (gka[g] == 1 && i >= ps->ni[g]) {   // new item: choose its A label
    for (int x = prevx + 1; x < P; x++) { if (!add_xy(ps, g, i, x, 0, 0)) continue;
      PS z = *ps; add_xy(&z, g, i, x, 0, 1); if (ph1(&z, t, i, 0, 0, prevx)) return 1; }
    return 0;
  }
  for (int y = last + 1; y < P; y++) { if (!add_xy(ps, g, i, 0, y, 0)) continue;
    PS z = *ps; add_xy(&z, g, i, 0, y, 1); if (ph1(&z, t, i, cnt + 1, y, prevx)) return 1; }
  return 0;
}
static int completeB(PS *ps) {
  ncores++;
  if (inner == 1) return compRec(ps, 0, 0, 0, 0, 0);
  PS z = *ps; U LA = ZS & ~z.usedA;
  for (int g = 0; g < NGR; g++) if (gka[g] == 1 && gkb[g] == 0) { for (int i = z.ni[g]; i < gn[g]; i++) { if (!LA) return 0; int x = __builtin_ctz(LA); LA &= LA - 1; z.iA[goff[g]+i] = 1u << x; z.iB[goff[g]+i] = 0; } z.ni[g] = gn[g]; }
  if (LA) return 0;
  z.usedA = ZS; n1leaves++; return leaf_pair(&z);
}
// A skeletons: labelled list (cells in column order), kept iff cells inside each group increase (as masks) and the
// group-sorted form is minimal under all multipliers  [proved: one representative per orbit of multipliers x group perms]
static U mulmask(U m, int u) { U r = 0; for (int x = 1; x < P; x++) if (m >> x & 1) r |= 1u << md(x * u); return r; }
static int bcN, bcCol[10], bcK[10], prevSame[10]; static U bcM[10];
typedef struct { U m[10]; } Sk; static Sk *SL; static long long nSL, capSL;
static void sortrep(const U *m, U *out) {   // group-sorted representation: for each column position, cells of a group sorted
  memcpy(out, m, sizeof(U) * bcN);
  for (int i = 0; i < bcN; i++) for (int j = i + 1; j < bcN; j++) if (colgrp[bcCol[i]] == colgrp[bcCol[j]] && out[j] < out[i]) { U t = out[i]; out[i] = out[j]; out[j] = t; }
}
static void skrec(int ci, int cnt, U cm, int last, U used, U R1) {
  if (ci == bcN) {
    if (R1 != ZS) return;
    for (int i = 0; i < bcN; i++) for (int j = i + 1; j < bcN; j++) if (colgrp[bcCol[i]] == colgrp[bcCol[j]] && bcM[j] < bcM[i]) return;
    for (int u = 2; u < P; u++) { U im[10], s2[10]; for (int i = 0; i < bcN; i++) im[i] = mulmask(bcM[i], u); sortrep(im, s2);
      for (int i = 0; i < bcN; i++) { if (s2[i] < bcM[i]) return; if (s2[i] > bcM[i]) break; } }
    if (nSL == capSL) { capSL = capSL ? 2 * capSL : 1024; SL = realloc(SL, capSL * sizeof(Sk)); }
    memcpy(SL[nSL].m, bcM, sizeof bcM); nSL++; return;
  }
  if (cnt == bcK[ci]) { if (prevSame[ci] >= 0 && bcM[prevSame[ci]] > cm) return; bcM[ci] = cm; skrec(ci + 1, 0, 0, 0, used | cm, R1); return; }
  for (int t = last + 1; t < P; t++) {
    if ((used | cm) >> t & 1) continue;
    U nd = 0; int ok = 1;
    for (int e = 1; e < P && ok; e++) if (cm >> e & 1) { U a = bit(t - e), b = bit(e - t); if ((nd | R1) & (a | b)) ok = 0; nd |= a | b; }
    if (!ok) continue;
    skrec(ci, cnt + 1, cm | (1u << t), t, used, R1 | nd);
  }
}
static void gen_outer(void) {
  bcN = 0; for (int j = 0; j < MM; j++) if (K[RA][j] >= 2) { bcCol[bcN] = j; bcK[bcN] = K[RA][j]; bcN++; }
  for (int i = 0; i < bcN; i++) { prevSame[i] = -1; for (int q = 0; q < i; q++) if (colgrp[bcCol[q]] == colgrp[bcCol[i]]) prevSame[i] = q; }
  nSL = 0; skrec(0, 0, 0, 0, 0, 0);
  nbog = 0; for (int g = 0; g < NGR; g++) if (gka[g] == 0 && gkb[g] >= 2) bog[nbog++] = g;
  ncoreG = 0; for (int g = 0; g < NGR; g++) if (gka[g] >= 1 && gkb[g] >= 2) coreG[ncoreG++] = g;
}
static int setup_outer_ps(PS *ps, long long s) {
  memset(ps, 0, sizeof *ps);
  for (int i = 0; i < bcN; i++) { int g = colgrp[bcCol[i]]; int k = ps->ni[g]++; ps->iA[goff[g]+k] = SL[s].m[i]; ps->iB[goff[g]+k] = 0; ps->usedA |= SL[s].m[i]; }
  ps->r1A = ZS;
  return 1;
}
int main(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "usage: gg.exe KSTRING A B count|run [T] [rows=..] [g0=G s0=S] [split=D,W,w] [done=F] [out=F] [nodelim=N] [leafprint]\n"); return 1; }
  int tr = 0; for (int i = 5; i < argc; i++) if (!strcmp(argv[i], "T")) tr = 1;
  { const char *s = argv[1]; int a = 0, j = 0;
    for (; *s; s++) { if (*s == ',') { a++; j = 0; continue; } if (*s < '0' || *s > '9') continue; if (a < MM && j < MM) { if (tr) K[j][a] = *s - '0'; else K[a][j] = *s - '0'; } j++; } }
  RA = atoi(argv[2]); RB = atoi(argv[3]); const char *mode = argv[4];
  for (int a = 0; a < MM; a++) { int s1 = 0, s2 = 0; for (int j = 0; j < MM; j++) { s1 += K[a][j]; s2 += K[a][j] * K[a][j]; }
    if ((a == RA || a == RB) && (s1 != P - 1 || s2 != 2 * (P - 1))) { fprintf(stderr, "row %d bad sums %d %d\n", a, s1, s2); return 1; } }
  setup_groups();
  int g0 = -1, s0 = 0; nodelim = 2000000000LL; const char *donefile = 0, *outfile = 0;
  int rl[MM], nrl = 0;
  for (int i = 5; i < argc; i++) {
    if (!strncmp(argv[i], "rows=", 5)) { const char *p = argv[i] + 5; while (*p) { rl[nrl++] = atoi(p); while (*p && *p != ',') p++; if (*p) p++; } }
    if (!strncmp(argv[i], "g0=", 3)) g0 = atoi(argv[i] + 3);
    if (!strncmp(argv[i], "s0=", 3)) s0 = atoi(argv[i] + 3);
    if (!strncmp(argv[i], "split=", 6)) sscanf(argv[i] + 6, "%d,%d,%d", &splitD, &splitW, &splitw);
    if (!strncmp(argv[i], "done=", 5)) donefile = argv[i] + 5;
    if (!strncmp(argv[i], "out=", 4)) outfile = argv[i] + 4;
    if (!strncmp(argv[i], "nodelim=", 8)) nodelim = atoll(argv[i] + 8);
    if (!strncmp(argv[i], "n1lim=", 6)) n1lim = atoll(argv[i] + 6);
    if (!strcmp(argv[i], "leafprint")) leafprint = 1;
    if (!strcmp(argv[i], "exact")) exactMRV = 1;
    if (!strcmp(argv[i], "nogrpenum")) grpEnum = 0;
    if (!strcmp(argv[i], "printspec")) printSpec = 1;
    if (!strcmp(argv[i], "exactstar")) exactStar = 1;
  }
  if (g0 < 0) {   // automatic: minimise n_g * k_s
    int best = 1 << 30;
    for (int g = 0; g < NGR; g++) for (int s = 0; s < 2; s++) { int k = s ? gkb[g] : gka[g]; if (k && gn[g] * k < best) { best = gn[g] * k; g0 = g; s0 = s; } }
  }
  for (int i = 0; i < nrl; i++) setup_row(&rows[nrows++], rl[i]);
  fprintf(stderr, "rows %d,%d%s groups %d:", RA, RB, tr ? " (T)" : "", NGR);
  for (int g = 0; g < NGR; g++) fprintf(stderr, " (%d,%d)x%d", gka[g], gkb[g], gn[g]);
  fprintf(stderr, "; normalise label 1 in side %c of group %d (redundancy %d); star rows %d\n", s0 ? 'B' : 'A', g0, gn[g0] * (s0 ? gkb[g0] : gka[g0]), nrows);
  if (donefile) {
    doneCap = 1 << 24; doneSet = calloc(doneCap, 1);
    FILE *f = fopen(donefile, "r"); if (f) { char ln[256]; long long id; while (fgets(ln, sizeof ln, f)) if (sscanf(ln, "%lld", &id) == 1 && id >= 0 && id < doneCap) doneSet[id] = 1; fclose(f); }
    doneF = fopen(donefile, "a");
  }
  if (outfile) outF = fopen(outfile, "a");
  PS ps; memset(&ps, 0, sizeof ps);
  if (!strcmp(mode, "count") || !strcmp(mode, "ocount")) nrows = 0;
  clock_t c0 = clock();
  if (mode[0] == 'o') {   // outer-A modes: ocount / orun
    inner = 1; for (int i = 5; i < argc; i++) { if (!strcmp(argv[i], "xc")) inner = 2; if (!strcmp(argv[i], "ph")) inner = 3; if (!strcmp(argv[i], "ph4")) inner = 4; }
    splitD = -1; gen_outer();
    fprintf(stderr, "outer A skeletons (mod multipliers x group perms): %lld\n", nSL);
    long long from = 0, to = nSL;
    for (int i = 5; i < argc; i++) if (!strncmp(argv[i], "range=", 6)) sscanf(argv[i] + 6, "%lld,%lld", &from, &to);
    if (to > nSL) to = nSL;
    long long nsamp = 0; unsigned long long seed = 1;
    for (int i = 5; i < argc; i++) if (!strncmp(argv[i], "sample=", 7)) sscanf(argv[i] + 7, "%lld,%llu", &nsamp, &seed);
    if (nsamp) { from = 0; to = nsamp; }
    for (int i = 5; i < argc; i++) if (!strncmp(argv[i], "Aspec=", 6)) {   // run only the outer skeleton equivalent to this A
      U m[10] = {0}; const char *p = argv[i] + 6;
      while (*p) { int col = atoi(p); while (*p && *p != ':') p++; p++; U mk = 0;
        while (*p && *p != ';') { mk |= 1u << atoi(p); while (*p && *p != ',' && *p != ';') p++; if (*p == ',') p++; }
        if (*p == ';') p++; for (int q = 0; q < bcN; q++) if (bcCol[q] == col) m[q] = mk; }
      U best[10]; int have = 0;
      for (int u = 1; u < P; u++) { U im[10], s2[10]; for (int q = 0; q < bcN; q++) im[q] = mulmask(m[q], u); sortrep(im, s2);
        int lt = !have; for (int q = 0; q < bcN && have; q++) { if (s2[q] < best[q]) { lt = 1; break; } if (s2[q] > best[q]) break; }
        if (lt) { memcpy(best, s2, sizeof best); have = 1; } }
      long long idx = -1; for (long long t = 0; t < nSL && idx < 0; t++) if (!memcmp(SL[t].m, best, sizeof(U) * bcN)) idx = t;
      fprintf(stderr, "Aspec -> outer index %lld\n", idx); if (idx < 0) return 2; from = idx; to = idx + 1; }
    for (long long s0i = from; s0i < to; s0i++) {
      long long s = s0i;
      if (nsamp) { seed = seed * 6364136223846793005ull + 1442695040888963407ull; s = (long long)((seed >> 33) % (unsigned long long)nSL); }
      else if (s % splitW != splitw) continue;
      if (doneSet && s < doneCap && doneSet[s]) continue;
      setup_outer_ps(&ps, s); long long before = n1leaves, sb = nsurv;
      if (printSpec) { printf("ASPEC %lld ", s); for (int q = 0; q < bcN; q++) { printf("%s%d:", q ? ";" : "", bcCol[q]); int f = 1; for (int x = 1; x < P; x++) if (SL[s].m[q] >> x & 1) { printf(f ? "%d" : ",%d", x); f = 0; } } printf("\n"); }
      clock_t t0 = clock();
      if (inner >= 3) ph1(&ps, 0, 0, 0, 0, 0); else rec1(&ps, 0);
      if (nsamp) fprintf(stderr, "  outer %lld pairs %lld surv %lld sec %.3f\n", s, n1leaves - before, nsurv - sb, (double)(clock() - t0) / CLOCKS_PER_SEC);
      if (doneF) { fprintf(doneF, "%lld %lld %lld\n", s, n1leaves - before, nsurv - sb); fflush(doneF); }
      subid++;
    }
  } else {
  if (!add_xy(&ps, g0, 0, s0 ? 0 : 1, s0 ? 1 : 0, 1)) { fprintf(stderr, "normalisation failed\n"); return 1; }
  rec1(&ps, 0);
  }
  double sec = (double)(clock() - c0) / CLOCKS_PER_SEC;
  printf("ex %lld exists %lld leaf2 %lld snodes-last %lld\n", totEx, totExists, totLeaf2, snodes); printf("oracle %lld fail %lld cores %lld ph1 %lld\n", noracle, noracleFail, ncores, nph1); printf("DONE%s pairs %lld nodes1 %lld survive %lld unknown %lld subtrees %lld sec %.1f kill:", ab1 ? " (ABORTED n1lim)" : "", n1leaves, n1nodes, nsurv, nunk, subid, sec);
  for (int r = 0; r < MM + 2; r++) if (killrow[r]) printf(" r%d=%lld", r, killrow[r]);
  printf("\n");
  return 0;
}
