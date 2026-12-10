// cf.c -- generic column-free "star" filter for the lift of an orbit matrix K (order-19 collineation, n = 18).
// Model (o19fullSAT notation): rows a (point orbits), columns j (line orbits), S_aj subset of Z_p^*, |S_aj| = K_aj.
//   R1: in each row the differences inside the cells partition Z_p^*.
//   R2: for rows a != b and each d != 0, exactly one (x,y) with x in S_aj, y in S_bj (same j), y - x = d.
//   column disjointness: S_aj and S_bj disjoint (a != b).
// Pipeline for two rows A, B (cube = canonical skeleton of A under multipliers x A-B skeleton of B):
//   (1) pairing: exact R2(A,B) with the columns where A and B are both 1 made column-free (SH group: unordered pairs);
//       columns with A=1,B=0 (AF group) and A=0,B=1 (BF group) receive the leftover labels, also column-free.
//   (2) for each third row r: Sigma_r = set of patterns (item at each big group column of r, set of items at the 1-columns
//       of r in each group) for which row r can be completed with R1(r), R2(A,r), R2(B,r) exact and disjointness.
//   (3) join: a bijection sigma (group columns -> items) consistent with one pattern of every row r.
//   A pairing survives iff (3) succeeds.  All conditions are necessary for a lift [proved, NOTES sec 1].
// usage: cf.exe KSTRING A B MODE ...
//   MODE cubes OUT W w [rows=r1,r2,..] [nodelim=N]   : all cubes iA:iB with (iA*nB+iB) % W == w; resumable (OUT appended)
//   MODE one iA iB [rows=..] [dump]                   : one cube, per pairing output
//   MODE spec "A:col:x,x,..;col:..." "B:..." [rows=] [dump] : explicit skeleton masks
//   MODE count                                        : print skeleton counts
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef uint32_t U; typedef uint64_t U64;
#define P 19
#define MM 17
static const U FULL = (1u << P) - 1;
static const U ZS = ((1u << P) - 1) & ~1u;
static int K[MM][MM];
static inline int md(int a) { a %= P; return a < 0 ? a + P : a; }
static inline U bit(int d) { return 1u << md(d); }
static inline int pc(U x) { return __builtin_popcount(x); }
static inline U rot(U m, int a) { a = md(a); if (!a) return m; return ((m << a) | (m >> (P - a))) & FULL; } // m + a
static U shiftset(U m, int a) { return rot(m, a); }
static U negset(U m) { U r = 0; for (int x = 0; x < P; x++) if (m >> x & 1) r |= bit(-x); return r; }

// ---------------- skeletons ----------------
typedef struct { int n; int col[8], k[8]; } RowCells;
static RowCells bigcells(int a) { RowCells r; r.n = 0; for (int j = 0; j < MM; j++) if (K[a][j] >= 2) { r.col[r.n] = j; r.k[r.n] = K[a][j]; r.n++; } return r; }
typedef struct { U m[8]; } Skel;
static Skel *skl; static int nskl, capskl;
static RowCells cur_rc; static U cur_m[8];
static void sk_push(void) { if (nskl == capskl) { capskl = capskl ? 2 * capskl : 1024; skl = realloc(skl, capskl * sizeof(Skel)); } memcpy(skl[nskl].m, cur_m, sizeof cur_m); nskl++; }
static void sk_rec(int ci, int cnt, U cm, int last, U used, U R1) {
  if (ci == cur_rc.n) { if (R1 == ZS) sk_push(); return; }
  if (cnt == cur_rc.k[ci]) { cur_m[ci] = cm; sk_rec(ci + 1, 0, 0, 0, used | cm, R1); return; }
  for (int t = last + 1; t < P; t++) {
    if ((used | cm) >> t & 1) continue;
    U nd = 0; int ok = 1;
    for (int e = 1; e < P && ok; e++) if (cm >> e & 1) { U a = bit(t - e), b = bit(e - t); if ((nd | R1) & (a | b)) ok = 0; nd |= a | b; }
    if (!ok) continue;
    sk_rec(ci, cnt + 1, cm | (1u << t), t, used, R1 | nd);
  }
}
static U mulmask(U m, int u) { U r = 0; for (int x = 1; x < P; x++) if (m >> x & 1) r |= 1u << md(x * u); return r; }
static int sk_cmp(const U *a, const U *b, int n) { for (int i = 0; i < n; i++) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1; return 0; }
// lexicographic by (mask of cell 0, ...); canonical = minimal under all multipliers
static Skel *gen_skel(int a, int canonical, int *cnt) {
  skl = NULL; nskl = capskl = 0; cur_rc = bigcells(a); memset(cur_m, 0, sizeof cur_m);
  sk_rec(0, 0, 0, 0, 0, 0);
  if (canonical) {
    int w = 0;
    for (int s = 0; s < nskl; s++) {
      int keep = 1;
      for (int u = 2; u < P && keep; u++) { U im[8]; for (int i = 0; i < cur_rc.n; i++) im[i] = mulmask(skl[s].m[i], u); if (sk_cmp(im, skl[s].m, cur_rc.n) < 0) keep = 0; }
      if (keep) skl[w++] = skl[s];
    }
    nskl = w;
  }
  *cnt = nskl; return skl;
}

// ---------------- context of a cube / pairing ----------------
static int RA, RB;
static int ctype[MM];          // 0 fixed, 1 group
static int cgrp[MM], cgi[MM];  // group id (0 SH, 1 AF, 2 BF), global group-col index
static int NG;                 // number of group columns
static int gcols[3][MM], ngc[3];
static U SA[MM], SB[MM];       // fixed column contents (per pairing)
static int nItem[3]; static int itA[3][MM], itB[3][MM];   // items (0 = none)

// ---------------- pairing enumeration ----------------
typedef struct { U SA[MM], SB[MM]; int n[3]; int ia[3][MM], ib[3][MM]; } Pairing;
static Pairing *prs; static int npr, cappr;
static int specA[MM], nspecA, specB[MM], nspecB;  // columns with A=1,B big / A big,B=1
static U skA_m[MM], skB_m[MM];                    // big cells of A, B per column (0 if none)
static int curx[MM], cury[MM], curpx[MM], curpy[MM], ncurp;
static void pr_push(U availA, U availB) {
  if (npr == cappr) { cappr = cappr ? 2 * cappr : 256; prs = realloc(prs, cappr * sizeof(Pairing)); }
  Pairing *q = &prs[npr++]; memset(q, 0, sizeof *q);
  for (int j = 0; j < MM; j++) { q->SA[j] = (K[RA][j] >= 2) ? skA_m[j] : 0; q->SB[j] = (K[RB][j] >= 2) ? skB_m[j] : 0; }
  for (int s = 0; s < nspecA; s++) q->SA[specA[s]] = 1u << curx[s];
  for (int s = 0; s < nspecB; s++) q->SB[specB[s]] = 1u << cury[s];
  for (int t = 0; t < ncurp; t++) { q->ia[0][t] = curpx[t]; q->ib[0][t] = curpy[t]; }
  q->n[0] = ncurp;
  int n1 = 0; for (int x = 1; x < P; x++) if (availA >> x & 1) { q->ia[1][n1] = x; q->ib[1][n1] = 0; n1++; } q->n[1] = n1;
  int n2 = 0; for (int y = 1; y < P; y++) if (availB >> y & 1) { q->ia[2][n2] = 0; q->ib[2][n2] = y; n2++; } q->n[2] = n2;
}
static void sh_rec(U need, U availA, U availB) {
  if (!need) { if (ncurp == ngc[0] && pc(availA) == ngc[1] && pc(availB) == ngc[2]) pr_push(availA, availB); return; }
  if (ncurp >= ngc[0]) return;
  int d = __builtin_ctz(need);
  for (int x = 1; x < P; x++) if (availA >> x & 1) { int y = md(x + d); if (y && (availB >> y & 1)) {
      curpx[ncurp] = x; curpy[ncurp] = y; ncurp++;
      sh_rec(need & ~(1u << d), availA & ~(1u << x), availB & ~(1u << y)); ncurp--; } }
}
static void specB_rec(int s, U D, U availA, U availB) {
  if (s == nspecB) { ncurp = 0; sh_rec(ZS & ~D, availA, availB); return; }
  int j = specB[s]; U Am = skA_m[j];
  for (int y = 1; y < P; y++) if ((availB >> y & 1) && !(Am >> y & 1)) {
    U nd = 0; int ok = 1;
    for (int a = 1; a < P; a++) if (Am >> a & 1) { U b = bit(y - a); if ((D | nd) & b) { ok = 0; break; } nd |= b; }
    if (!ok) continue; cury[s] = y; specB_rec(s + 1, D | nd, availA, availB & ~(1u << y));
  }
}
static void specA_rec(int s, U D, U availA, U availB) {
  if (s == nspecA) { specB_rec(0, D, availA, availB); return; }
  int j = specA[s]; U Bm = skB_m[j];
  for (int x = 1; x < P; x++) if ((availA >> x & 1) && !(Bm >> x & 1)) {
    U nd = 0; int ok = 1;
    for (int b = 1; b < P; b++) if (Bm >> b & 1) { U c = bit(b - x); if ((D | nd) & c) { ok = 0; break; } nd |= c; }
    if (!ok) continue; curx[s] = x; specA_rec(s + 1, D | nd, availA & ~(1u << x), availB);
  }
}
static void setup_static(void) {
  NG = 0; ngc[0] = ngc[1] = ngc[2] = 0; nspecA = nspecB = 0;
  for (int j = 0; j < MM; j++) {
    int a = K[RA][j], b = K[RB][j]; ctype[j] = 0; cgrp[j] = -1;
    if (a == 1 && b == 1) cgrp[j] = 0; else if (a == 1 && b == 0) cgrp[j] = 1; else if (a == 0 && b == 1) cgrp[j] = 2;
    if (cgrp[j] >= 0) { ctype[j] = 1; gcols[cgrp[j]][ngc[cgrp[j]]++] = j; }
    if (a == 1 && b >= 2) specA[nspecA++] = j;
    if (a >= 2 && b == 1) specB[nspecB++] = j;
  }
  for (int g = 0; g < 3; g++) for (int t = 0; t < ngc[g]; t++) cgi[gcols[g][t]] = NG++;
}
// returns number of pairings (stored in prs)
static int pairings(const U *mA, const U *mB) {
  npr = 0; RowCells ca = bigcells(RA), cb = bigcells(RB);
  memset(skA_m, 0, sizeof skA_m); memset(skB_m, 0, sizeof skB_m);
  U usedA = 0, usedB = 0;
  for (int i = 0; i < ca.n; i++) { skA_m[ca.col[i]] = mA[i]; usedA |= mA[i]; }
  for (int i = 0; i < cb.n; i++) { skB_m[cb.col[i]] = mB[i]; usedB |= mB[i]; }
  U D = 0;
  for (int j = 0; j < MM; j++) if (K[RA][j] >= 2 && K[RB][j] >= 2) {
    if (skA_m[j] & skB_m[j]) return 0;
    for (int a = 1; a < P; a++) if (skA_m[j] >> a & 1) for (int b = 1; b < P; b++) if (skB_m[j] >> b & 1) { U c = bit(b - a); if (D & c) return 0; D |= c; }
  }
  specA_rec(0, D, ZS & ~usedA, ZS & ~usedB);
  return npr;
}

// ---------------- third rows: existence with exact-cover branching ----------------
// For a third row r and domains dom[gi] (allowed items per group column), decide whether row r can be filled with
// R1(r), R2(A,r), R2(B,r) exact and column disjointness, with every group column c holding an item of dom[c]
// (big cells of r: the item of that column; 1-cells/0-cells of r: matched to items afterwards).
// Branching: the uncovered difference (in R2(A,r) or R2(B,r)) with the fewest placements (exact cover, complete).
typedef struct {
  int r;
  int nfc; int fcol[MM];                 // fixed non-empty columns where row r has a cell
  int ne; int ek[8];                     // big cells of r in empty columns (A = B = 0)
  int nbg; int bgcol[MM];                // big cells of r in group columns
  int n1g[3], n0g[3]; int onecols[3][MM], zerocols[3][MM];
  U64 *hk; unsigned char *hv; int hcap, hcnt;   // phase-4 memo
} Row;
static Row rows[MM]; static int nrows;
static int isEmptyCol(int j) { return K[RA][j] == 0 && K[RB][j] == 0; }
static void setup_row(Row *R, int r) {
  memset(R, 0, sizeof *R); R->r = r;
  for (int j = 0; j < MM; j++) if (K[r][j] >= 1 && ctype[j] == 0 && !isEmptyCol(j)) R->fcol[R->nfc++] = j;
  for (int j = 0; j < MM; j++) if (K[r][j] >= 2 && ctype[j] == 1) R->bgcol[R->nbg++] = j;
  for (int j = 0; j < MM; j++) if (K[r][j] >= 2 && isEmptyCol(j)) R->ek[R->ne++] = K[r][j];
  for (int a = 0; a < R->ne; a++) for (int b = a + 1; b < R->ne; b++) if (R->ek[b] > R->ek[a]) { int t = R->ek[a]; R->ek[a] = R->ek[b]; R->ek[b] = t; }
  for (int j = 0; j < MM; j++) if (ctype[j] == 1) {
    int g = cgrp[j];
    if (K[r][j] == 1) R->onecols[g][R->n1g[g]++] = j; else if (K[r][j] == 0) R->zerocols[g][R->n0g[g]++] = j;
  }
  R->hcap = 1 << 16; R->hk = calloc(R->hcap, sizeof(U64)); R->hv = calloc(R->hcap, 1); R->hcnt = 0;
}
static int ph4_k[8], ph4_n;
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
// ---- search state ----
typedef struct {
  U used, L1, L2, R1;
  U fm[MM]; signed char fcap[MM];        // per fixed column of the row (index into R->fcol)
  U bm[MM]; signed char bcap[MM], bitem[MM];   // per group big column of the row
  U itFree[3], itOne[3];
  signed char n1rem[3];
} St;
static int useGrpEnum; static int pairOnly = -1; static int progressive = 1;
static Row *CR; static const U *CDOM; static U oneMask[3], zeroMask[3];
static long long nodes, nodelim; static int aborted;
static int bad_leaf;
// try to place label t into a cell with content (sa, sb) and current cell mask cm; returns 1 and new diffs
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
static int match_cols(const int *cols, int ncol, U items) { // perfect matching cols <-> items (|items| == ncol) under CDOM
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
static long long nleaf, nleafok, nph4;
static int leaf(const St *s) {
  nleaf++;
  for (int f = 0; f < CR->nfc; f++) if (s->fcap[f]) { bad_leaf++; return 0; }
  for (int b = 0; b < CR->nbg; b++) if (s->bcap[b] || s->bitem[b] < 0) { bad_leaf++; return 0; }
  for (int g = 0; g < 3; g++) {
    if (s->n1rem[g]) { bad_leaf++; return 0; }
    if (!match_cols(CR->onecols[g], CR->n1g[g], s->itOne[g])) return 0;
    if (!match_cols(CR->zerocols[g], CR->n0g[g], s->itFree[g])) return 0;
  }
  nph4++; { int r = ph4(CR, s->used, s->R1); nleafok += r; return r; }
}
// enumerate placements covering difference d in universe u (0: L1 via A-content, 1: L2 via B-content).
// mode 0: count only (stop at lim); mode 1: recurse.  returns count (mode 0) or 1 if a solution was found (mode 1)
static int ex_rec(const St *s);
static int cover(const St *s, int u, int d, int mode, int lim) {
  int cnt = 0; U n1, n2, nr;
  // fixed columns
  for (int f = 0; f < CR->nfc; f++) if (s->fcap[f] > 0) {
    int j = CR->fcol[f]; U X = u ? SB[j] : SA[j];
    for (U m = X; m; m &= m - 1) { int x = __builtin_ctz(m); int t = md(x + d); if (!t) continue;
      if (!place_ok(s, t, SA[j], SB[j], s->fm[f], &n1, &n2, &nr)) continue;
      if (!mode) { if (++cnt >= lim) return cnt; continue; }
      St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.fm[f] |= 1u << t; z.fcap[f]--;
      if (ex_rec(&z)) return 1; }
  }
  // group big columns
  for (int b = 0; b < CR->nbg; b++) if (s->bcap[b] > 0) {
    int j = CR->bgcol[b], g = cgrp[j], gi = cgi[j];
    if (s->bitem[b] >= 0) {
      int i = s->bitem[b]; int x = u ? itB[g][i] : itA[g][i]; if (!x) continue;
      U sa = itA[g][i] ? 1u << itA[g][i] : 0, sb = itB[g][i] ? 1u << itB[g][i] : 0;
      int t = md(x + d); if (!t) continue;
      if (!place_ok(s, t, sa, sb, s->bm[b], &n1, &n2, &nr)) continue;
      if (!mode) { if (++cnt >= lim) return cnt; continue; }
      St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] |= 1u << t; z.bcap[b]--;
      if (ex_rec(&z)) return 1;
    } else {
      for (U m = s->itFree[g] & CDOM[gi]; m; m &= m - 1) { int i = __builtin_ctz(m);
        int x = u ? itB[g][i] : itA[g][i]; if (!x) continue;
        U sa = itA[g][i] ? 1u << itA[g][i] : 0, sb = itB[g][i] ? 1u << itB[g][i] : 0;
        int t = md(x + d); if (!t) continue;
        if (!place_ok(s, t, sa, sb, 0, &n1, &n2, &nr)) continue;
        if (!mode) { if (++cnt >= lim) return cnt; continue; }
        St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] = 1u << t; z.bcap[b]--; z.bitem[b] = (signed char)i; z.itFree[g] &= ~(1u << i);
        if (ex_rec(&z)) return 1; }
    }
  }
  // 1-slots
  for (int g = 0; g < 3; g++) if (s->n1rem[g] > 0) {
    for (U m = s->itFree[g] & oneMask[g]; m; m &= m - 1) { int i = __builtin_ctz(m);
      int x = u ? itB[g][i] : itA[g][i]; if (!x) continue;
      U sa = itA[g][i] ? 1u << itA[g][i] : 0, sb = itB[g][i] ? 1u << itB[g][i] : 0;
      int t = md(x + d); if (!t) continue;
      if (!place_ok(s, t, sa, sb, 0, &n1, &n2, &nr)) continue;
      if (!mode) { if (++cnt >= lim) return cnt; continue; }
      St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.itFree[g] &= ~(1u << i); z.itOne[g] |= 1u << i; z.n1rem[g]--;
      if (ex_rec(&z)) return 1; }
  }
  return mode ? 0 : cnt;
}
static int ex_rec(const St *s) {
  if (aborted) return 1;
  if (++nodes > nodelim) { aborted = 1; return 1; }
  if (s->L1 == ZS && s->L2 == ZS) return leaf(s);
  int bu = -1, bd = -1, best = 1 << 30;
  for (int u = 0; u < 2; u++) { U unc = ZS & ~(u ? s->L2 : s->L1);
    for (U m = unc; m; m &= m - 1) { int d = __builtin_ctz(m); int c = cover(s, u, d, 0, best);
      if (c < best) { best = c; bu = u; bd = d; if (!c) return 0; } } }
  return cover(s, bu, bd, 1, 0);
}
// phase 1b: big cells of r in group columns: item, then elements increasing; then exact cover for the 1-cells
static int grpbig(St *s, int b, int last) {
  if (aborted) return 1;
  if (b == CR->nbg) return ex_rec(s);
  if (++nodes > nodelim) { aborted = 1; return 1; }
  int j = CR->bgcol[b], g = cgrp[j], gi = cgi[j]; U n1, n2, nr;
  if (s->bitem[b] < 0) {
    for (U m = s->itFree[g] & CDOM[gi]; m; m &= m - 1) { int i = __builtin_ctz(m);
      St z = *s; z.bitem[b] = (signed char)i; z.itFree[g] &= ~(1u << i);
      if (grpbig(&z, b, 0)) return 1; }
    return 0;
  }
  int i = s->bitem[b]; U sa = itA[g][i] ? 1u << itA[g][i] : 0, sb = itB[g][i] ? 1u << itB[g][i] : 0;
  for (int t = last + 1; t < P; t++) {
    if (!place_ok(s, t, sa, sb, s->bm[b], &n1, &n2, &nr)) continue;
    St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.bm[b] |= 1u << t; z.bcap[b]--;
    if (z.bcap[b]) { if (grpbig(&z, b, t)) return 1; } else if (grpbig(&z, b + 1, 0)) return 1;
  }
  return 0;
}
// phase 1 (hybrid): big cells of r in fixed non-empty columns by set enumeration (elements increasing), then exact cover
static int fixbig(St *s, int f, int last) {
  if (aborted) return 1;
  while (f < CR->nfc && (K[CR->r][CR->fcol[f]] < 2 || (s->fcap[f] == 0))) { f++; last = 0; }
  if (f == CR->nfc) return useGrpEnum ? grpbig(s, 0, 0) : ex_rec(s);
  if (++nodes > nodelim) { aborted = 1; return 1; }
  int j = CR->fcol[f]; U n1, n2, nr;
  for (int t = last + 1; t < P; t++) {
    if (!place_ok(s, t, SA[j], SB[j], s->fm[f], &n1, &n2, &nr)) continue;
    St z = *s; z.used |= 1u << t; z.L1 |= n1; z.L2 |= n2; z.R1 |= nr; z.fm[f] |= 1u << t; z.fcap[f]--;
    if (fixbig(&z, f, z.fcap[f] ? t : 0)) return 1;
  }
  return 0;
}
static int exists_row(Row *R, const U *dom) {
  CR = R; CDOM = dom;
  for (int g = 0; g < 3; g++) { oneMask[g] = zeroMask[g] = 0;
    for (int t = 0; t < R->n1g[g]; t++) oneMask[g] |= dom[cgi[R->onecols[g][t]]];
    for (int t = 0; t < R->n0g[g]; t++) zeroMask[g] |= dom[cgi[R->zerocols[g][t]]]; }
  St s; memset(&s, 0, sizeof s);
  for (int f = 0; f < R->nfc; f++) s.fcap[f] = (signed char)K[R->r][R->fcol[f]];
  for (int b = 0; b < R->nbg; b++) { s.bcap[b] = (signed char)K[R->r][R->bgcol[b]]; s.bitem[b] = -1; }
  for (int g = 0; g < 3; g++) { s.itFree[g] = (nItem[g] >= 32 ? 0xffffffffu : (1u << nItem[g]) - 1); s.n1rem[g] = (signed char)R->n1g[g]; }
  return fixbig(&s, 0, 0);
}
// ---- sigma search over group columns ----
static long long snodes, sleaves; static int cheapN = 0;
static int dom_ok(const U *dom) {
  for (int i = 0; i < NG; i++) if (!dom[i]) return 0;
  for (int g = 0; g < 3; g++) { U all = (1u << nItem[g]) - 1; if (!ngc[g]) continue;
    const U *save = CDOM; CDOM = dom; int ok = match_cols(gcols[g], ngc[g], all); CDOM = save; if (!ok) return 0; }
  return 1;
}
static int lastDead; static int leafdump; static long long nleafdump, leafcap = 1000000;
static int sigma_rec(U *dom, int depth) {
  if (++snodes > nodelim) { aborted = 1; return 1; }
  int bc = -1, bs = 99;
  for (int i = 0; i < NG; i++) { int c = pc(dom[i]); if (c > 1 && c < bs) { bs = c; bc = i; } }
  int lim = (bc < 0 || cheapN <= 0 || cheapN > nrows) ? nrows : cheapN;   // expensive rows only at full sigma
  if (bc < 0) sleaves++;
  for (int k = 0; k < lim; k++) { long long sv = nodes; nodes = 0; aborted = 0;
    int e = exists_row(&rows[k], dom); nodes = sv;
    if (aborted) return 1;
    if (!e) { if (depth == 0) lastDead = rows[k].r; return 0; }
  }
  if (bc < 0) {
    if (leafdump) {   // o19sub: print every star-consistent full sigma and keep enumerating
      nleafdump++; printf("LEAF");
      for (int gg = 0; gg < 3; gg++) for (int t = 0; t < ngc[gg]; t++) { int j = gcols[gg][t]; int i = __builtin_ctz(dom[cgi[j]]); printf(" %d:%d/%d", j, itA[gg][i], itB[gg][i]); }
      printf("\n"); if (nleafdump > leafcap) { aborted = 1; return 1; } return 0;
    }
    return 1;
  }
  int g = -1; for (int gg = 0; gg < 3; gg++) for (int t = 0; t < ngc[gg]; t++) if (cgi[gcols[gg][t]] == bc) g = gg;
  for (U m = dom[bc]; m; m &= m - 1) { int i = __builtin_ctz(m);
    U nd[MM]; memcpy(nd, dom, sizeof nd); nd[bc] = 1u << i;
    for (int t = 0; t < ngc[g]; t++) { int gi = cgi[gcols[g][t]]; if (gi != bc) nd[gi] &= ~(1u << i); }
    if (leafdump) {   // identical columns (same K over A, B and the listed rows) are interchangeable: items increase with the column index
      int jb = -1; for (int t = 0; t < ngc[g]; t++) if (cgi[gcols[g][t]] == bc) jb = gcols[g][t];
      for (int t = 0; t < ngc[g]; t++) { int j2 = gcols[g][t]; if (j2 == jb) continue; int same = K[RA][j2] == K[RA][jb] && K[RB][j2] == K[RB][jb];
        for (int k = 0; k < nrows && same; k++) if (K[rows[k].r][j2] != K[rows[k].r][jb]) same = 0;
        if (!same) continue;
        if (j2 > jb) nd[cgi[j2]] &= ~((2u << i) - 1); else nd[cgi[j2]] &= (1u << i) - 1; }
    }
    if (!dom_ok(nd)) continue;
    if (sigma_rec(nd, depth + 1)) return 1; }
  if (depth == 0) lastDead = 200;
  return 0;
}
// ---------------- driver ----------------
static int rowlist[MM], nrowlist;
static int dumpflag;
static long long killrow[MM + 2];
static int eval_pairing(Pairing *q, int *unk, int *deadAt) {
  memcpy(SA, q->SA, sizeof SA); memcpy(SB, q->SB, sizeof SB);
  for (int g = 0; g < 3; g++) { nItem[g] = q->n[g]; for (int i = 0; i < q->n[g]; i++) { itA[g][i] = q->ia[g][i]; itB[g][i] = q->ib[g][i]; } }
  U dom[MM]; for (int g = 0; g < 3; g++) for (int t = 0; t < ngc[g]; t++) dom[cgi[gcols[g][t]]] = (1u << nItem[g]) - 1;
  snodes = 0; sleaves = 0; aborted = 0; lastDead = -1; bad_leaf = 0;
  if (dumpflag) { printf("  root:"); for (int k = 0; k < nrows; k++) { nodes = 0; aborted = 0; int e = exists_row(&rows[k], dom); printf(" r%d=%d(n%lld l%lld p%lld ok%lld)", rows[k].r, e, nodes, nleaf, nph4, nleafok); nleaf=nph4=nleafok=0; } printf("\n"); aborted = 0; }
  // progressive: sigma search over the first k rows, k = 1..nrows (cheap rows first); stop at the first failure
  int ok = 1, saven = nrows;
  for (int k = (progressive ? (cheapN > 0 && cheapN < saven ? cheapN : 1) : saven); k <= saven && ok; k++) {
    nrows = k; snodes = 0; aborted = 0;
    ok = sigma_rec(dom, 0);
    if (aborted) break;
  }
  nrows = saven;
  *unk = aborted; *deadAt = ok ? -1 : lastDead;
  if (bad_leaf) fprintf(stderr, "WARNING bad leaf %d\n", bad_leaf);
  return ok && !aborted;
}
static int parse_rows(const char *s) {
  nrowlist = 0; const char *p = s;
  while (*p) { rowlist[nrowlist++] = atoi(p); while (*p && *p != ',') p++; if (*p == ',') p++; }
  return nrowlist;
}
static void setup_rows(void) {
  nrows = 0;
  int list[MM], nl = 0;
  if (nrowlist) { for (int i = 0; i < nrowlist; i++) list[nl++] = rowlist[i]; }
  else for (int r = 0; r < MM; r++) if (r != RA && r != RB) list[nl++] = r;
  for (int i = 0; i < nl; i++) setup_row(&rows[nrows++], list[i]);
}
static void parse_spec(const char *s, int row, U *m) { // "col:x,x;col:x,x"
  RowCells rc = bigcells(row); for (int i = 0; i < rc.n; i++) m[i] = 0;
  const char *p = s;
  while (*p) {
    int col = atoi(p); while (*p && *p != ':') p++; p++;
    U mk = 0; while (*p && *p != ';') { mk |= 1u << atoi(p); while (*p && *p != ',' && *p != ';') p++; if (*p == ',') p++; }
    if (*p == ';') p++;
    for (int i = 0; i < rc.n; i++) if (rc.col[i] == col) m[i] = mk;
  }
}
static void run_cube(const U *mA, const U *mB, int *npairs, int *nsurv, int *nunk, int verbose) {
  int n = pairings(mA, mB); *npairs = n; *nsurv = 0; *nunk = 0;
  for (int t = 0; t < n; t++) {
    if (pairOnly >= 0 && t != pairOnly) continue;
    int unk, deadAt; int s = eval_pairing(&prs[t], &unk, &deadAt);
    if (s || unk) { (*nsurv) += s; (*nunk) += unk; }
    if (deadAt >= 0) killrow[deadAt >= 200 ? MM + 1 : (deadAt >= 100 ? MM : deadAt)]++;
    if (verbose) {
      printf("pairing %d:", t); for (int i = 0; i < prs[t].n[0]; i++) printf(" (%d,%d)", prs[t].ia[0][i], prs[t].ib[0][i]);
      printf(" spec:"); for (int j = 0; j < MM; j++) if (ctype[j] == 0 && ((K[RA][j] == 1 && K[RB][j] >= 2) || (K[RA][j] >= 2 && K[RB][j] == 1))) printf(" c%d=%d/%d", j, K[RA][j] == 1 ? __builtin_ctz(prs[t].SA[j]) : 0, K[RB][j] == 1 ? __builtin_ctz(prs[t].SB[j]) : 0);
      printf(" -> %s%s deadAt %d sleaves %lld snodes %lld\n", s ? "SURVIVE" : "dead", unk ? " (unknown)" : "", deadAt, sleaves, snodes);
    }
  }
}
int main(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "usage\n"); return 1; }
  { const char *s = argv[1]; for (int a = 0; a < MM; a++) { for (int j = 0; j < MM; j++) K[a][j] = s[a * (MM + 1) + j] - '0'; } }
  RA = atoi(argv[2]); RB = atoi(argv[3]); const char *mode = argv[4];
  nodelim = 2000000000LL; nrowlist = 0; dumpflag = 0;
  for (int i = 5; i < argc; i++) { if (!strncmp(argv[i], "rows=", 5)) parse_rows(argv[i] + 5); if (!strncmp(argv[i], "nodelim=", 8)) nodelim = atoll(argv[i] + 8); if (!strcmp(argv[i], "dump")) dumpflag = 1; if (!strcmp(argv[i], "grpenum")) useGrpEnum = 1; if (!strncmp(argv[i], "pair=", 5)) pairOnly = atoi(argv[i] + 5); if (!strncmp(argv[i], "cheap=", 6)) cheapN = atoi(argv[i] + 6); if (!strcmp(argv[i], "leafdump")) { leafdump = 1; progressive = 0; } }
  setup_static(); setup_rows();
  int nA, nB; Skel *LA = gen_skel(RA, 1, &nA); Skel *LB = gen_skel(RB, 0, &nB);
  fprintf(stderr, "rows %d,%d skeletons A(canon) %d B %d; groups SH %d AF %d BF %d; third rows %d\n", RA, RB, nA, nB, ngc[0], ngc[1], ngc[2], nrows);
  if (!strcmp(mode, "count")) { printf("%d %d\n", nA, nB); return 0; }
  if (!strcmp(mode, "one")) {
    int iA = atoi(argv[5]), iB = atoi(argv[6]); int np, ns, nu;
    run_cube(LA[iA].m, LB[iB].m, &np, &ns, &nu, 1); printf("cube %d:%d pairings %d survive %d unknown %d\n", iA, iB, np, ns, nu); return 0;
  }
  if (!strcmp(mode, "spec")) {
    U mA[8], mB[8]; parse_spec(argv[5], RA, mA); parse_spec(argv[6], RB, mB);
    int np, ns, nu; run_cube(mA, mB, &np, &ns, &nu, 1); printf("spec pairings %d survive %d unknown %d\n", np, ns, nu); return 0;
  }
  if (!strcmp(mode, "sample")) {   // sample N SEED: N random cubes in-process; prints totals and seconds
    int N = atoi(argv[5]); unsigned long long st = strtoull(argv[6], 0, 10) * 2862933555777941757ull + 3037000493ull;
    long long tp = 0, ts = 0, tu = 0; clock_t c0 = clock();
    for (int k = 0; k < N; k++) {
      st = st * 6364136223846793005ull + 1442695040888963407ull; int iA = (int)((st >> 33) % nA);
      st = st * 6364136223846793005ull + 1442695040888963407ull; int iB = (int)((st >> 33) % nB);
      int np, ns, nu; run_cube(LA[iA].m, LB[iB].m, &np, &ns, &nu, 0); tp += np; ts += ns; tu += nu;
      if (ns || nu) printf("cube %d:%d pairings %d survive %d unknown %d\n", iA, iB, np, ns, nu);
    }
    printf("sample %d cubes pairings %lld survive %lld unknown %lld sec %.2f nA %d nB %d\n", N, tp, ts, tu, (double)(clock() - c0) / CLOCKS_PER_SEC, nA, nB);
    return 0;
  }
  if (!strcmp(mode, "cubes")) {
    const char *out = argv[5]; int W = atoi(argv[6]), w = atoi(argv[7]);
    // resume: read done cube ids
    long long total = (long long)nA * nB; char *done = calloc(total, 1);
    FILE *f = fopen(out, "r"); char line[512];
    if (f) { while (fgets(line, sizeof line, f)) { int a, b; if (sscanf(line, "%d:%d", &a, &b) == 2) done[(long long)a * nB + b] = 1; } fclose(f); }
    f = fopen(out, "a");
    for (long long id = w; id < total; id += W) {
      if (done[id]) continue;
      int iA = (int)(id / nB), iB = (int)(id % nB); int np, ns, nu;
      memset(killrow, 0, sizeof killrow);
      run_cube(LA[iA].m, LB[iB].m, &np, &ns, &nu, 0);
      fprintf(f, "%d:%d %d %d %d", iA, iB, np, ns, nu);
      for (int r = 0; r < MM + 2; r++) if (killrow[r]) fprintf(f, " k%d=%lld", r, killrow[r]);
      fprintf(f, "\n"); fflush(f);
    }
    fclose(f); return 0;
  }
  return 1;
}
