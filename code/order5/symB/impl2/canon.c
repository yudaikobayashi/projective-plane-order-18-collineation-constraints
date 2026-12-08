/* canonical form of B = (w0,w1,w2) (row-orbit words, 3 blocks of 9) under
   rows (i,g)->(s i, a(g)+d_i), cols (j,h)->(p j, a(h)+c_j), a in Aut(Gamma).
   new block = old block transformed: new[y] = old[ainv[y + t]].
   usage: canon Z9|Z3 in.bin out.bin   (in: M*81 int8, out: M*3 uint64) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int add[9][9], neg[9], na, ainv[64][9];
static u64 P9[9];
static void setup(int z9) {
  int x, y;
  if (z9) { for (x = 0; x < 9; x++) for (y = 0; y < 9; y++) add[x][y] = (x + y) % 9; }
  else { for (x = 0; x < 9; x++) for (y = 0; y < 9; y++) add[x][y] = 3 * ((x / 3 + y / 3) % 3) + (x % 3 + y % 3) % 3; }
  for (x = 0; x < 9; x++) for (y = 0; y < 9; y++) if (add[x][y] == 0) neg[x] = y;
  na = 0;
  if (z9) {
    int us[6] = {1, 2, 4, 5, 7, 8};
    for (int k = 0; k < 6; k++) { int a[9]; for (x = 0; x < 9; x++) a[x] = (us[k] * x) % 9; for (x = 0; x < 9; x++) ainv[na][a[x]] = x; na++; }
  } else {
    for (int m = 0; m < 81; m++) {
      int A = m / 27, B = m / 9 % 3, C = m / 3 % 3, D = m % 3;
      if ((A * D - B * C + 9) % 3 == 0) continue;
      int a[9];
      for (x = 0; x < 9; x++) { int u = x / 3, v = x % 3; a[x] = 3 * ((A * u + B * v) % 3) + (C * u + D * v) % 3; }
      for (x = 0; x < 9; x++) ainv[na][a[x]] = x;
      na++;
    }
  }
  P9[8] = 1; for (x = 7; x >= 0; x--) P9[x] = P9[x + 1] * 3;
}
static u64 bcode(const signed char *v, int ai, int t) {
  u64 c = 0;
  for (int y = 0; y < 9; y++) c += (u64)v[ainv[ai][add[y][t]]] * P9[y];
  return c;
}
/* word = 27 entries, block j at 9j */
static u64 wcanon(const signed char *w) {
  u64 best = ~0ULL;
  for (int ai = 0; ai < na; ai++) {
    u64 bc[3];
    for (int j = 0; j < 3; j++) { u64 m = ~0ULL; for (int t = 0; t < 9; t++) { u64 c = bcode(w + 9 * j, ai, t); if (c < m) m = c; } bc[j] = m; }
    static const int P[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (int p = 0; p < 6; p++) { u64 v = (bc[P[p][0]] * 19683ULL + bc[P[p][1]]) * 19683ULL + bc[P[p][2]]; if (v < best) best = v; }
  }
  return best;
}
static u64 wcode_shift(const signed char *w, int ai, const int *perm, const int *t, int d) {
  u64 v = 0;
  for (int k = 0; k < 3; k++) v = v * 19683ULL + bcode(w + 9 * perm[k], ai, add[t[k]][neg[d]]);
  return v;
}
int main(int argc, char **argv) {
  setup(strcmp(argv[1], "Z9") == 0);
  FILE *f = fopen(argv[2], "rb"); fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
  long M = sz / 81; signed char *in = malloc(sz); fread(in, 1, sz, f); fclose(f);
  u64 *out = malloc(M * 3 * sizeof(u64));
  static const int P[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  for (long q = 0; q < M; q++) {
    const signed char *w[3] = {in + 81 * q, in + 81 * q + 27, in + 81 * q + 54};
    u64 R[3], m; for (int i = 0; i < 3; i++) R[i] = wcanon(w[i]);
    m = R[0]; if (R[1] < m) m = R[1]; if (R[2] < m) m = R[2];
    u64 b1 = ~0ULL, b2 = ~0ULL;
    for (int i0 = 0; i0 < 3; i0++) {
      if (R[i0] != m) continue;
      const signed char *o1 = w[(i0 + 1) % 3], *o2 = w[(i0 + 2) % 3];
      for (int ai = 0; ai < na; ai++) {
        u64 bc[3]; int tie[3][9], nt[3];
        for (int j = 0; j < 3; j++) {
          u64 mm = ~0ULL; nt[j] = 0;
          for (int t = 0; t < 9; t++) { u64 c = bcode(w[i0] + 9 * j, ai, t); if (c < mm) { mm = c; nt[j] = 0; } if (c == mm) tie[j][nt[j]++] = t; }
          bc[j] = mm;
        }
        for (int p = 0; p < 6; p++) {
          const int *pp = P[p];
          u64 v = (bc[pp[0]] * 19683ULL + bc[pp[1]]) * 19683ULL + bc[pp[2]];
          if (v != m) continue;
          for (int x0 = 0; x0 < nt[pp[0]]; x0++) for (int x1 = 0; x1 < nt[pp[1]]; x1++) for (int x2 = 0; x2 < nt[pp[2]]; x2++) {
            int t[3] = {tie[pp[0]][x0], tie[pp[1]][x1], tie[pp[2]][x2]};
            u64 c1 = ~0ULL, c2 = ~0ULL;
            for (int d = 0; d < 9; d++) {
              u64 a = wcode_shift(o1, ai, pp, t, d); if (a < c1) c1 = a;
              u64 b = wcode_shift(o2, ai, pp, t, d); if (b < c2) c2 = b;
            }
            u64 lo = c1 < c2 ? c1 : c2, hi = c1 < c2 ? c2 : c1;
            if (lo < b1 || (lo == b1 && hi < b2)) { b1 = lo; b2 = hi; }
          }
        }
      }
    }
    out[3 * q] = m; out[3 * q + 1] = b1; out[3 * q + 2] = b2;
  }
  f = fopen(argv[3], "wb"); fwrite(out, sizeof(u64), 3 * M, f); fclose(f);
  return 0;
}
