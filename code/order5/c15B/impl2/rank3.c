/* impl2: F3 rank of B^T B and B B^T restricted to 1-perp (basis e_k - e_26), batch from binary int8 file */
#include <stdio.h>
#include <stdlib.h>
static int rank_perp(int G[27][27]) {
  int M[26][26];
  for (int i = 0; i < 26; i++) for (int j = 0; j < 26; j++) {
    int v = G[i][j] - G[i][26] - G[26][j] + G[26][26];
    v %= 3; if (v < 0) v += 3; M[i][j] = v;
  }
  int rk = 0;
  for (int c = 0; c < 26 && rk < 26; c++) {
    int p = -1;
    for (int r = rk; r < 26; r++) if (M[r][c]) { p = r; break; }
    if (p < 0) continue;
    if (p != rk) for (int j = 0; j < 26; j++) { int t = M[p][j]; M[p][j] = M[rk][j]; M[rk][j] = t; }
    int inv = M[rk][c] == 1 ? 1 : 2;
    for (int j = 0; j < 26; j++) M[rk][j] = (M[rk][j] * inv) % 3;
    for (int r = 0; r < 26; r++) if (r != rk && M[r][c]) {
      int f = M[r][c];
      for (int j = 0; j < 26; j++) { int v = (M[r][j] - f * M[rk][j]) % 3; if (v < 0) v += 3; M[r][j] = v; }
    }
    rk++;
  }
  return rk;
}
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "rb"), *o = fopen(argv[2], "wb");
  signed char b[729]; int B[27][27], G[27][27], H[27][27];
  while (fread(b, 1, 729, f) == 729) {
    for (int i = 0; i < 27; i++) for (int j = 0; j < 27; j++) B[i][j] = b[27 * i + j];
    for (int i = 0; i < 27; i++) for (int j = 0; j < 27; j++) {
      int g = 0, h = 0;
      for (int k = 0; k < 27; k++) { g += B[k][i] * B[k][j]; h += B[i][k] * B[j][k]; }
      G[i][j] = g; H[i][j] = h;
    }
    unsigned char out[2] = { (unsigned char)rank_perp(G), (unsigned char)rank_perp(H) };
    fwrite(out, 1, 2, o);
  }
  fclose(f); fclose(o); return 0;
}
