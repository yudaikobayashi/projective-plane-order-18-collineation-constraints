// arc19r: reduced search for a sigma-invariant maximal 3-arc A = {P} u O_i u O_j (case a = 1)
// in a projective plane of order 18 with a collineation sigma of order 19 (theory/arc19r/NOTES.md).
//
// Object: base class = the 12 secants through x_0 other than m_0 (o19arc), i.e. an exact cover of
// Z19^* x {i,j} by triples with the pure/mixed difference conditions (Z19 2-rotational KTS(39)).
// a = 1: exactly one pure-i triple T.  Symmetry: multipliers Z19^* (the full normalizer; see NOTES §1):
// T runs over orbit representatives, and for |Stab(T)| = 3 a leaf is kept only if lex-min under Stab(T).
//
// Check (all conditions necessary, NOTES §2): for the outside point Q on m_0 the parallel class C_Q through b0
//   (T) 13 blocks with distinct translates                                      [o19arc (a)]
//   (S) exact self-correlation: within-orbit ordered translate differences of the secant blocks are
//       distinct (Lemma S), and
//   (X) the p-13 = 6 unused non-zero translates split into <= 5 groups (exterior line orbits) of size <= 4
//       whose ordered within-group differences are exactly the differences missing in (S)   (Lemma X);
//       for n = 18 the row 2^9 0^8 is excluded (Prop. nohyp19)                       (Lemma R is implied)
// Stage 1: every block disjoint from b0 with translate != 0 lies in a valid class through b0
//          (pair test, random order, early exit; a found class covers its other blocks too).
// Stage 2: the valid classes through b0 contain a partition of those blocks into p-4 classes that pairwise
//          share only b0 and satisfy |C cap (C'+t)| <= 1 (t != 0).  Survivors -> s2f (complete plane test).
//
// usage:
//   arc19r check p D file [surv]       check base classes from a file (D = block size; generic, for controls)
//   arc19r enum p t0 t1 [surv]         a=1 search, tasks t0..t1-1 (task = T representative index), D = 3
//   arc19r est p nsamples [seed]       Knuth estimate of the enumeration tree (nodes, leaves) per T rep
//   arc19r list p                      list T representatives and stabilizer sizes
// env: NOCHECK=1 (enumerate only), TLIM=sec (stop each task after sec seconds; timing only), DUMP=file
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;

// ------------------------------------------------------------------ checker (generic D)
static int p, D, RR, V, NT, NB, NEXT, NX, KMAX, NQ, NN; static bool NOHYP;
static u64 FULLP;
static u64 bm[1024]; static int tr_[1024], orb_[1024];
static int thrN[64], thrL[64][64];
static unsigned Tor[64], dmask, PMASK; static int mult[64], secPairs;
static long long cnodes;
static int cur[64], ncur;
static bool findAll; static vector<vector<int>> found; static int lastC[64], nlastC;

static bool extRec(const int *X, int nx, int *g, int i, int ng, int *gs, unsigned have, unsigned need) {
    if (i == nx) {
        if (have != need) return false;
        if (NOHYP) {   // row 2^9 0^8: secant part 2^6 and exterior groups 2,2,2
            bool sec2 = true; int c2 = 0;
            for (int o = 1; o <= NT; o++) { if (mult[o] == 2) c2++; else if (mult[o] != 0) sec2 = false; }
            if (sec2 && c2 == 6) { int c = 0; bool all2 = true; for (int k = 0; k < ng; k++) { if (gs[k] == 2) c++; else all2 = false; } if (all2 && c == 3) return false; }
        }
        return true;
    }
    int x = X[i];
    for (int k = 0; k <= ng && k < NEXT; k++) {
        if (gs[k] >= KMAX) continue;
        unsigned add = 0; bool ok = true;
        for (int j = 0; j < i; j++) if (g[j] == k) {
            int d1 = x - X[j]; if (d1 < 0) d1 += p; int d2 = p - d1;
            unsigned m = (1u << d1) | (1u << d2);
            if (((have | add) & m) || (m & ~need)) { ok = false; break; }
            add |= m;
        }
        if (!ok) continue;
        g[i] = k; gs[k]++;
        bool r = extRec(X, nx, g, i + 1, max(ng, k + 1), gs, have | add, need);
        gs[k]--;
        if (r) return true;
    }
    return false;
}
static bool leafOK(unsigned tm) {
    int X[32], nx = 0;
    for (int t = 1; t < p; t++) if (!(tm >> t & 1)) X[nx++] = t;
    if (nx != NX) return false;
    unsigned need = (PMASK & ~1u) & ~dmask;
    int g[32], gs[32] = {0};
    return extRec(X, nx, g, 0, 0, gs, 0, need);
}
static inline bool diffOK(int b, unsigned &add) {
    int o = orb_[b], tau = tr_[b]; add = 0;
    if (mult[o] >= KMAX) return false;
    unsigned T = Tor[o];
    while (T) {
        int t2 = __builtin_ctz(T); T &= T - 1;
        int d1 = tau - t2; if (d1 < 0) d1 += p; int d2 = p - d1;
        unsigned m = (1u << d1) | (1u << d2);
        if ((dmask | add) & m) return false;
        add |= m;
    }
    // secant pair count stays <= n - 2 (the exterior part needs at least 2 ordered pairs)
    if (secPairs + __builtin_popcount(add) > NN - 2) return false;
    return true;
}
static bool dfsC(u64 cov, unsigned tm) {
    cnodes++;
    if (cov == FULLP) {
        if (!leafOK(tm)) return false;
        if (findAll) { found.push_back(vector<int>(cur, cur + ncur)); return false; }
        memcpy(lastC, cur, sizeof(int) * ncur); nlastC = ncur;
        return true;
    }
    int bp = -1, bc = 1000; unsigned add;
    u64 un = FULLP & ~cov;
    while (un) {
        int q = __builtin_ctzll(un); un &= un - 1;
        int cnt = 0;
        for (int k = 0; k < thrN[q]; k++) { int b = thrL[q][k]; if (!(bm[b] & cov) && !((tm >> tr_[b]) & 1) && diffOK(b, add)) cnt++; }
        if (cnt < bc) { bc = cnt; bp = q; if (cnt <= 1) break; }
    }
    if (bc == 0) return false;
    for (int k = 0; k < thrN[bp]; k++) {
        int b = thrL[bp][k];
        if ((bm[b] & cov) || ((tm >> tr_[b]) & 1)) continue;
        if (!diffOK(b, add)) continue;
        int o = orb_[b];
        dmask |= add; secPairs += __builtin_popcount(add); Tor[o] |= 1u << tr_[b]; mult[o]++; cur[ncur++] = b;
        bool r = dfsC(cov | bm[b], tm | (1u << tr_[b]));
        ncur--; mult[o]--; Tor[o] &= ~(1u << tr_[b]); secPairs -= __builtin_popcount(add); dmask &= ~add;
        if (r) return true;
    }
    return false;
}
static u64 thrB[64][4], confB[1024][4], allB[4];
static bool XP = getenv("XP") != nullptr; /* lookahead X', off by default: no effect measured */ static int XPDEPTH = getenv("XPDEPTH") ? atoi(getenv("XPDEPTH")) : 4;
static long long xpCuts = 0;
static inline unsigned rotm(unsigned m, int t) { t %= p; if (t < 0) t += p; return ((m << t) | (m >> (p - t))) & PMASK; }
static inline unsigned negm(unsigned m) { unsigned r = 0; while (m) { int x = __builtin_ctz(m); m &= m - 1; r |= 1u << ((p - x) % p); } return r; }
static bool xpOK(unsigned tm, const u64 *av) {
    unsigned M = (PMASK & ~1u) & ~dmask;
    unsigned F = (PMASK & ~1u) & ~tm;
    unsigned FF = 0;
    for (unsigned m = F; m; m &= m - 1) { int f = __builtin_ctz(m); FF |= rotm(F & ~(1u << f), p - f); }
    unsigned rest = M & ~FF;
    if (!rest) return true;
    unsigned S = 0;
    for (int o = 1; o <= NT; o++) if (Tor[o]) {
        unsigned at = 0;   // available translates of orbit o
        for (int t = 0; t < p; t++) { int b = o * p + t; if (av[b >> 6] >> (b & 63) & 1) at |= 1u << t; }
        if (!at) continue;
        for (unsigned m = Tor[o]; m; m &= m - 1) { int t = __builtin_ctz(m); unsigned d = rotm(at, p - t); S |= d | negm(d); }
        if (!(rest & ~S)) return true;
    }
    return !(rest & ~S);
}
static bool dfsB(u64 cov, unsigned tm, const u64 *av) {
    cnodes++;
    if (XP && ncur >= XPDEPTH && cov != FULLP && !xpOK(tm, av)) { xpCuts++; return false; }
    if (cov == FULLP) {
        if (!leafOK(tm)) return false;
        if (findAll) { found.push_back(vector<int>(cur, cur + ncur)); return false; }
        memcpy(lastC, cur, sizeof(int) * ncur); nlastC = ncur;
        return true;
    }
    int bp = -1, bc = 1000;
    u64 un = FULLP & ~cov;
    while (un) {
        int q = __builtin_ctzll(un); un &= un - 1;
        int cnt = __builtin_popcountll(av[0] & thrB[q][0]) + __builtin_popcountll(av[1] & thrB[q][1])
                + __builtin_popcountll(av[2] & thrB[q][2]) + __builtin_popcountll(av[3] & thrB[q][3]);
        if (cnt < bc) { bc = cnt; bp = q; if (cnt <= 1) break; }
    }
    if (bc == 0) return false;
    u64 na[4]; unsigned add;
    for (int w = 0; w < 4; w++) {
        u64 m = av[w] & thrB[bp][w];
        while (m) {
            int b = w * 64 + __builtin_ctzll(m); m &= m - 1;
            if (!diffOK(b, add)) continue;
            for (int z = 0; z < 4; z++) na[z] = av[z] & ~confB[b][z];
            int o = orb_[b];
            dmask |= add; secPairs += __builtin_popcount(add); Tor[o] |= 1u << tr_[b]; mult[o]++; cur[ncur++] = b;
            bool r = dfsB(cov | bm[b], tm | (1u << tr_[b]), na);
            ncur--; mult[o]--; Tor[o] &= ~(1u << tr_[b]); secPairs -= __builtin_popcount(add); dmask &= ~add;
            if (r) return true;
        }
    }
    return false;
}
static bool OLDDFS = getenv("OLDDFS") != nullptr;
// run the class search from the current start state (b0 and optionally B placed)
static bool runClass(int B) {
    u64 cov = bm[0] | (B >= 0 ? bm[B] : 0); unsigned tm = 1u | (B >= 0 ? 1u << tr_[B] : 0);
    if (OLDDFS) return dfsC(cov, tm);
    u64 av[4];
    for (int z = 0; z < 4; z++) { av[z] = allB[z] & ~confB[0][z]; if (B >= 0) av[z] &= ~confB[B][z]; }
    return dfsB(cov, tm, av);
}
static void startClass(int B) {   // state: b0 (and B if B >= 0) placed
    memset(Tor, 0, sizeof Tor); memset(mult, 0, sizeof mult); dmask = 0; secPairs = 0; ncur = 0;
    Tor[0] = 1; mult[0] = 1; cur[ncur++] = 0;
    if (B >= 0) { Tor[orb_[B]] |= 1u << tr_[B]; mult[orb_[B]] = 1; cur[ncur++] = B; }
}
static void setParams(int p_, int D_) {
    p = p_; D = D_; RR = D - 1; V = RR * p + 1; NT = RR * (p - 1) / D; NB = (NT + 1) * p;
    NN = p - 1;                       // order n
    NEXT = (NN - 1) - NT;             // exterior line orbits
    NX = p - V / D;                   // exterior lines through an outside point not on l
    KMAX = 1; while ((KMAX + 1) * KMAX <= NN) KMAX++;   // K(K-1) <= n
    NQ = p - 2 - RR;                  // outside points on m_0 other than x_0
    NOHYP = (NN == 18);
    FULLP = (V == 64) ? ~0ULL : ((1ULL << V) - 1); PMASK = (1u << p) - 1;
}
// base: NT blocks of D points, point index c*p + x (c < RR), P = RR*p
static void buildBlocks(const vector<vector<int>> &base) {
    for (int t = 0; t < p; t++) { u64 m = 1ULL << (RR * p); for (int c = 0; c < RR; c++) m |= 1ULL << (c * p + t); bm[t] = m; tr_[t] = t; orb_[t] = 0; }
    for (int k = 0; k < NT; k++) for (int t = 0; t < p; t++) {
        int id = (k + 1) * p + t; u64 m = 0;
        for (int x : base[k]) { int c = x / p, y = x % p; m |= 1ULL << (c * p + (y + t) % p); }
        bm[id] = m; tr_[id] = t; orb_[id] = k + 1;
    }
    memset(thrN, 0, sizeof thrN);
    for (int id = 0; id < NB; id++) for (int q = 0; q < V; q++) if (bm[id] >> q & 1) thrL[q][thrN[q]++] = id;
    memset(thrB, 0, sizeof thrB); memset(allB, 0, sizeof allB);
    for (int id = 0; id < NB; id++) { allB[id >> 6] |= 1ULL << (id & 63); for (int q = 0; q < V; q++) if (bm[id] >> q & 1) thrB[q][id >> 6] |= 1ULL << (id & 63); }
    for (int a = 0; a < NB; a++) { memset(confB[a], 0, sizeof confB[a]);
        for (int b = 0; b < NB; b++) if ((bm[a] & bm[b]) || tr_[a] == tr_[b]) confB[a][b >> 6] |= 1ULL << (b & 63); }
}
static mt19937 crng(12345);
static long long st1pass = 0, st2pass = 0, nchecked = 0, totTests = 0;
static int interC(const vector<int> &a, const vector<int> &b, int t) {   // |a cap (b + t)|
    int s = 0;
    for (int x : a) for (int y : b) { int yo = y / p, yt = (y % p + t) % p; if (x == yo * p + yt) s++; }
    return s;
}
static vector<vector<int>> vcls; static vector<vector<char>> comp; static vector<vector<int>> clsOf; static vector<char> bcov; static vector<int> chosen;
static bool partDfs() {
    int best = -1, bc = INT_MAX;
    for (int b = 0; b < NB; b++) if (!bcov[b]) {
        int cnt = 0;
        for (int ci : clsOf[b]) {
            bool ok = true;
            for (int x : vcls[ci]) if (x != 0 && bcov[x]) { ok = false; break; }
            if (ok) for (int c2 : chosen) if (!comp[ci][c2]) { ok = false; break; }
            if (ok) cnt++;
        }
        if (cnt < bc) { bc = cnt; best = b; if (!cnt) return false; }
    }
    if (best < 0) return true;
    for (int ci : clsOf[best]) {
        bool ok = true;
        for (int x : vcls[ci]) if (x != 0 && bcov[x]) { ok = false; break; }
        if (ok) for (int c2 : chosen) if (!comp[ci][c2]) { ok = false; break; }
        if (!ok) continue;
        for (int x : vcls[ci]) if (x != 0) bcov[x] = 1;
        chosen.push_back(ci);
        if (partDfs()) return true;
        chosen.pop_back();
        for (int x : vcls[ci]) if (x != 0) bcov[x] = 0;
    }
    return false;
}
// returns true if the base class survives stages 1 and 2
static bool checkBase(const vector<vector<int>> &base) {
    nchecked++;
    buildBlocks(base);
    static int todo[1024]; int nt = 0;
    for (int id = 0; id < NB; id++) if (!(bm[id] & bm[0]) && tr_[id] != 0) todo[nt++] = id;
    shuffle(todo, todo + nt, crng);
    static char covered[1024]; memset(covered, 0, NB);
    findAll = false;
    for (int i = 0; i < nt; i++) {
        int B = todo[i]; if (covered[B]) continue;
        totTests++;
        startClass(B);
        if (!runClass(B)) return false;
        for (int k = 0; k < nlastC; k++) covered[lastC[k]] = 1;
    }
    st1pass++;
    // stage 2
    findAll = true; found.clear(); startClass(-1);
    runClass(-1);
    findAll = false;
    if ((int)found.size() < NQ) return false;
    vcls = found; int C = vcls.size();
    comp.assign(C, vector<char>(C, 1));
    for (int a = 0; a < C; a++) for (int b = a + 1; b < C; b++) {
        bool ok = interC(vcls[a], vcls[b], 0) == 1;
        for (int t = 1; t < p && ok; t++) if (interC(vcls[a], vcls[b], t) > 1) ok = false;
        comp[a][b] = comp[b][a] = ok;
    }
    clsOf.assign(NB, {});
    for (int i = 0; i < C; i++) for (int b : vcls[i]) if (b) clsOf[b].push_back(i);
    bcov.assign(NB, 1);
    for (int b = 0; b < NB; b++) if (!(bm[b] & bm[0]) && tr_[b] != 0) bcov[b] = 0;
    chosen.clear();
    if (!partDfs()) return false;
    st2pass++;
    return true;
}

// ------------------------------------------------------------------ enumerator (D = 3, a = 1)
struct DLX {
    vector<int> L, R, U, Dn, C, S, rowOf; int ncols;
    void init(int nc) { ncols = nc; int n = nc + 1; L.resize(n); R.resize(n); U.resize(n); Dn.resize(n); C.resize(n); S.assign(n, 0); rowOf.assign(n, -1);
        for (int i = 0; i <= nc; i++) { L[i] = (i + nc) % (nc + 1); R[i] = (i + 1) % (nc + 1); U[i] = Dn[i] = i; C[i] = i; } }
    void addRow(int r, const vector<int> &cols) { int first = -1;
        for (int c : cols) { int x = L.size(); L.push_back(x); R.push_back(x); U.push_back(U[c + 1]); Dn.push_back(c + 1); C.push_back(c + 1); rowOf.push_back(r);
            Dn[U[c + 1]] = x; U[c + 1] = x; S[c + 1]++;
            if (first < 0) first = x; else { L[x] = L[first]; R[x] = first; R[L[first]] = x; L[first] = x; } } }
    void cover(int c) { L[R[c]] = L[c]; R[L[c]] = R[c];
        for (int i = Dn[c]; i != c; i = Dn[i]) for (int j = R[i]; j != i; j = R[j]) { U[Dn[j]] = U[j]; Dn[U[j]] = Dn[j]; S[C[j]]--; } }
    void uncover(int c) { for (int i = U[c]; i != c; i = U[i]) for (int j = L[i]; j != i; j = L[j]) { S[C[j]]++; U[Dn[j]] = j; Dn[U[j]] = j; }
        L[R[c]] = c; R[L[c]] = c; }
    void removeRow(int x) { for (int j = x;;) { U[Dn[j]] = U[j]; Dn[U[j]] = Dn[j]; S[C[j]]--; j = R[j]; if (j == x) break; } }
    void restoreRow(int x) { for (int j = L[x];; j = L[j]) { S[C[j]]++; U[Dn[j]] = j; Dn[U[j]] = j; if (j == x) break; } }
};
static DLX X; static vector<array<int,3>> rows; static vector<int> rowNode; static vector<int> sol;
static vector<int> stab;   // multipliers fixing the current T (besides 1)
static long long leaves = 0, canonLeaves = 0; static FILE *fsurv = nullptr, *fdump = nullptr;
static bool noCheck = false; static double tlim = 0; static chrono::steady_clock::time_point tStart; static bool timeUp = false;
static bool estMode = false; static double W = 1, estNodes = 0, estLeaves = 0; static mt19937_64 rng(777);
static array<int,3> mulT(array<int,3> t, int u) { for (auto &q : t) { int c = q / p, x = q % p; q = c * p + (x * u) % p; } sort(t.begin(), t.end()); return t; }
static void leaf() {
    leaves++;
    vector<array<int,3>> c; for (int r : sol) c.push_back(rows[r]);
    for (auto &t : c) sort(t.begin(), t.end());
    sort(c.begin(), c.end());
    for (int u : stab) { vector<array<int,3>> d; for (auto &t : c) d.push_back(mulT(t, u)); sort(d.begin(), d.end()); if (d < c) return; }
    canonLeaves++;
    if (estMode) { estLeaves += W; return; }
    if (fdump) { for (auto &t : c) fprintf(fdump, "%d,%d,%d ", t[0], t[1], t[2]); fputc(10, fdump); }
    if (noCheck) return;
    vector<vector<int>> base; for (auto &t : c) base.push_back({t[0], t[1], t[2]});
    if (checkBase(base) && fsurv) { for (auto &t : c) fprintf(fsurv, "%d,%d,%d ", t[0], t[1], t[2]); fputc(10, fsurv); fflush(fsurv); }
}
static long long nodeCount = 0;
static void search() {
    nodeCount++;
    if (estMode) estNodes += W;
    if (tlim > 0 && (nodeCount & 1023) == 0 && chrono::duration<double>(chrono::steady_clock::now() - tStart).count() > tlim) timeUp = true;
    if (timeUp) return;
    if (X.R[0] == 0) { leaf(); return; }
    int best = X.R[0];
    for (int j = X.R[0]; j != 0; j = X.R[j]) if (X.S[j] < X.S[best]) best = j;
    if (X.S[best] == 0) return;
    int c = best; X.cover(c);
    int pick = -1; if (estMode) { W *= X.S[c]; pick = rng() % X.S[c]; }
    int idx = -1;
    for (int r = X.Dn[c]; r != c; r = X.Dn[r]) {
        idx++; if (estMode && idx != pick) continue;
        sol.push_back(X.rowOf[r]);
        for (int j = X.R[r]; j != r; j = X.R[j]) X.cover(X.C[j]);
        search();
        for (int j = X.L[r]; j != r; j = X.L[j]) X.uncover(X.C[j]);
        sol.pop_back();
    }
    X.uncover(c);
}
static vector<array<int,3>> Treps; static vector<int> TrepRow;
static void buildDLX() {
    int N = p - 1;
    auto ptcol = [&](int c, int x) { return c * N + (x - 1); };
    auto pucol = [&](int c, int d) { return 2 * N + c * N + (d - 1); };
    auto mxcol = [&](int d) { return 4 * N + (d - 1); };
    X.init(5 * N);
    vector<int> pts; for (int c = 0; c < 2; c++) for (int x = 1; x < p; x++) pts.push_back(c * p + x);
    for (size_t a = 0; a < pts.size(); a++) for (size_t b = a + 1; b < pts.size(); b++) for (size_t e = b + 1; e < pts.size(); e++) {
        int t[3] = {pts[a], pts[b], pts[e]}; vector<int> cols; bool ok = true;
        for (int i = 0; i < 3; i++) cols.push_back(ptcol(t[i] / p, t[i] % p));
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { if (i == j) continue;
            int ci = t[i] / p, xi = t[i] % p, cj = t[j] / p, xj = t[j] % p; int d = ((xj - xi) % p + p) % p;
            if (ci == cj) cols.push_back(pucol(ci, d)); else if (ci == 0) { if (d == 0) ok = false; else cols.push_back(mxcol(d)); } }
        vector<int> s = cols; sort(s.begin(), s.end()); if (adjacent_find(s.begin(), s.end()) != s.end()) ok = false;
        if (!ok) continue;
        rows.push_back({t[0], t[1], t[2]}); int first = X.L.size(); X.addRow(rows.size() - 1, s); rowNode.push_back(first);
    }
    // T representatives: pure cycle-0 rows, lex-min in their multiplier orbit
    map<array<int,3>,int> id; for (int i = 0; i < (int)rows.size(); i++) id[rows[i]] = i;
    for (int i = 0; i < (int)rows.size(); i++) {
        if (rows[i][2] >= p) continue;   // not pure cycle 0
        bool rep = true; for (int u = 2; u < p; u++) if (mulT(rows[i], u) < rows[i]) rep = false;
        if (rep) { Treps.push_back(rows[i]); TrepRow.push_back(i); }
    }
}
static void runTask(int ti) {
    int r0 = TrepRow[ti]; array<int,3> T = rows[r0];
    stab.clear(); for (int u = 2; u < p; u++) if (mulT(T, u) == T) stab.push_back(u);
    // remove all other pure cycle-0 rows (a = 1), then select T
    vector<int> removed;
    for (int i = 0; i < (int)rows.size(); i++) if (rows[i][2] < p && i != r0) {
        removed.push_back(i);
    }
    // removing must avoid rows already detached by cover; do removal before covering T
    for (int i : removed) X.removeRow(rowNode[i]);
    int x = rowNode[r0];
    sol.push_back(r0);
    // cover all columns of T's row
    for (int j = x;;) { X.cover(X.C[j]); j = X.R[j]; if (j == x) break; }
    search();
    for (int j = X.L[x];; j = X.L[j]) { X.uncover(X.C[j]); if (j == x) break; }
    sol.pop_back();
    for (int k = (int)removed.size() - 1; k >= 0; k--) X.restoreRow(rowNode[removed[k]]);
}

// ------------------------------------------------------------------ structured enumerator (enum2), D = 3, a = 1
// base class = T (pure i) + b blocks {i-pair, j-single} + 3 blocks {i-single, j-pair} + d pure-j triples,
// b = (p-1)/2 - 3, d = (p-7-b)/3... (p = 19: b = 6, d = 2; p = 13: b = 3, d = 1).
// i-side: pairs with pure-i difference classes = all classes not in T (each pair {a, a+dd} generated once);
// j-side: attach a j-single to each i-pair and a j-pair to each i-single with all mixed differences distinct
// and non-zero, pure-j classes of the j-pairs distinct; the remaining 3d j-points split into d triples
// covering the remaining pure-j classes.  Every a = 1 base class with this T arises exactly once.
static int E_T[3], E_ip[16][2], E_nip, E_is[3], E_js[16], E_jp[3][2], E_tr[8][3], E_ntr;
static long long e2nodes = 0; static int E_sub = -1, E_nsub = 0; static bool E_countOnly = false;
static unsigned E_needI;
static void e2leaf() {
    vector<array<int,3>> c;
    c.push_back({E_T[0], E_T[1], E_T[2]});
    for (int r = 0; r < E_nip; r++) c.push_back({E_ip[r][0], E_ip[r][1], p + E_js[r]});
    for (int s2 = 0; s2 < 3; s2++) c.push_back({E_is[s2], p + E_jp[s2][0], p + E_jp[s2][1]});
    for (int k = 0; k < E_ntr; k++) c.push_back({p + E_tr[k][0], p + E_tr[k][1], p + E_tr[k][2]});
    for (auto &t : c) sort(t.begin(), t.end());
    sort(c.begin(), c.end());
    leaves++;
    for (int u : stab) { vector<array<int,3>> d; for (auto &t : c) d.push_back(mulT(t, u)); sort(d.begin(), d.end()); if (d < c) return; }
    canonLeaves++;
    if (fdump) { for (auto &t : c) fprintf(fdump, "%d,%d,%d ", t[0], t[1], t[2]); fputc(10, fdump); }
    if (noCheck) return;
    vector<vector<int>> base; for (auto &t : c) base.push_back({t[0], t[1], t[2]});
    if (checkBase(base) && fsurv) { for (auto &t : c) fprintf(fsurv, "%d,%d,%d ", t[0], t[1], t[2]); fputc(10, fsurv); fflush(fsurv); }
}
static inline unsigned clsBit(int d) { d %= p; if (d < 0) d += p; return (1u << d) | (1u << (p - d)); }
// pure-j triples from the remaining points 'pts' with remaining classes 'needJ'
static void e2triples(unsigned pts, unsigned needJ) {
    e2nodes++;
    if (!pts) { if (!needJ) e2leaf(); return; }
    int x = __builtin_ctz(pts); unsigned rest = pts & ~(1u << x);
    for (unsigned m1 = rest; m1; m1 &= m1 - 1) {
        int y = __builtin_ctz(m1);
        unsigned c1 = clsBit(y - x); if ((c1 & needJ) != c1) continue;
        for (unsigned m2 = m1 & (m1 - 1); m2; m2 &= m2 - 1) {
            int z = __builtin_ctz(m2);
            unsigned c2 = clsBit(z - x), c3 = clsBit(z - y);
            if ((c2 & needJ) != c2 || (c3 & needJ) != c3 || (c1 & c2) || (c1 & c3) || (c2 & c3)) continue;
            E_tr[E_ntr][0] = x; E_tr[E_ntr][1] = y; E_tr[E_ntr][2] = z; E_ntr++;
            e2triples(rest & ~(1u << y) & ~(1u << z), needJ & ~(c1 | c2 | c3));
            E_ntr--;
            if (timeUp) return;
        }
    }
}
// step k < E_nip: j-single for i-pair k; k >= E_nip: j-pair for i-single k - E_nip
static void e2attach(int k, unsigned freeJ, unsigned usedMix, unsigned needJ) {
    e2nodes++;
    if (tlim > 0 && (e2nodes & 4095) == 0 && chrono::duration<double>(chrono::steady_clock::now() - tStart).count() > tlim) timeUp = true;
    if (timeUp) return;
    if (k < E_nip) {
        int a = E_ip[k][0], b = E_ip[k][1];
        for (unsigned m = freeJ; m; m &= m - 1) {
            int c = __builtin_ctz(m);
            int d1 = (c - a + p) % p, d2 = (c - b + p) % p;
            if (!d1 || !d2) continue;
            unsigned mm = (1u << d1) | (1u << d2);
            if (mm & usedMix) continue;
            E_js[k] = c;
            e2attach(k + 1, freeJ & ~(1u << c), usedMix | mm, needJ);
        }
        return;
    }
    int s2 = k - E_nip;
    if (s2 == 3) { e2triples(freeJ, needJ); return; }
    int a = E_is[s2];
    for (unsigned m = freeJ; m; m &= m - 1) {
        int c = __builtin_ctz(m);
        int d1 = (c - a + p) % p; if (!d1 || (usedMix >> d1 & 1)) continue;
        for (unsigned m2 = m & (m - 1); m2; m2 &= m2 - 1) {
            int dd = __builtin_ctz(m2);
            int d2 = (dd - a + p) % p; if (!d2 || (usedMix >> d2 & 1)) continue;
            unsigned cj = clsBit(dd - c); if ((cj & needJ) != cj) continue;
            E_jp[s2][0] = c; E_jp[s2][1] = dd;
            e2attach(k + 1, freeJ & ~(1u << c) & ~(1u << dd), usedMix | (1u << d1) | (1u << d2), needJ & ~cj);
        }
    }
}
static void e2pairs(unsigned freeI, unsigned needI) {
    e2nodes++;
    if (!needI) {
        int ns = 0; for (unsigned m = freeI; m; m &= m - 1) E_is[ns++] = __builtin_ctz(m);
        if (ns != 3) return;
        unsigned allJ = ((1u << p) - 1) & ~1u;
        e2attach(0, allJ, 0, allJ);
        return;
    }
    int dd = __builtin_ctz(needI);   // smallest needed class representative
    int br = -1;
    for (unsigned m = freeI; m; m &= m - 1) {
        int a = __builtin_ctz(m), b = (a + dd) % p;
        if (!(freeI >> b & 1) || b == 0) continue;
        br++;
        if (E_nip == 0) { E_nsub = br + 1; if (E_sub >= 0 && br != E_sub) continue; if (E_countOnly) continue; }
        E_ip[E_nip][0] = min(a, b); E_ip[E_nip][1] = max(a, b); E_nip++;
        e2pairs(freeI & ~(1u << a) & ~(1u << b), needI & ~clsBit(dd));
        E_nip--;
        if (timeUp) return;
    }
}
static void runTask2(int ti) {
    array<int,3> T = Treps[ti];
    stab.clear(); for (int u = 2; u < p; u++) if (mulT(T, u) == T) stab.push_back(u);
    for (int k = 0; k < 3; k++) E_T[k] = T[k];
    unsigned allI = ((1u << p) - 1) & ~1u, needI = allI;
    for (int x = 0; x < 3; x++) for (int y = x + 1; y < 3; y++) needI &= ~clsBit(T[y] - T[x]);
    E_nip = 0; E_ntr = 0;
    e2pairs(allI & ~(1u << T[0]) & ~(1u << T[1]) & ~(1u << T[2]), needI);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "see header\n"); return 1; }
    string mode = argv[1];
    if (mode == "check") {
        setParams(atoi(argv[2]), atoi(argv[3]));
        FILE *f = fopen(argv[4], "r"); FILE *fo = argc > 5 ? fopen(argv[5], "a") : nullptr;
        char buf[16384]; long long cnt = 0;
        auto T0 = chrono::steady_clock::now();
        while (fgets(buf, sizeof buf, f)) {
            vector<vector<int>> base; char *s = strtok(buf, " \t\r\n");
            while (s) { vector<int> t; char *q = s; while (*q) { t.push_back(strtol(q, &q, 10)); if (*q == ',') q++; else break; } if ((int)t.size() == D) base.push_back(t); s = strtok(nullptr, " \t\r\n"); }
            if ((int)base.size() != NT) continue;
            cnt++;
            long long n0 = cnodes;
            bool ok = checkBase(base);
            if (getenv("VERBOSE")) printf("base %lld: %s nodes %lld validB0 %zu\n", cnt, ok ? "SURVIVES" : "rejected", cnodes - n0, ok ? vcls.size() : (size_t)0);
            if (ok && fo) { for (auto &t : base) { for (size_t k = 0; k < t.size(); k++) fprintf(fo, k ? ",%d" : "%d", t[k]); fputc(' ', fo); } fputc(10, fo); }
        }
        double sec = chrono::duration<double>(chrono::steady_clock::now() - T0).count();
        printf("check p=%d D=%d: bases %lld stage1pass %lld stage2pass %lld tests %lld (%.2f/base) nodes %lld (%.0f/base) sec %.3f us/base %.1f\n",
               p, D, cnt, st1pass, st2pass, totTests, (double)totTests / max(1LL, cnt), cnodes, (double)cnodes / max(1LL, cnt), sec, 1e6 * sec / max(1LL, cnt));
        return 0;
    }
    setParams(atoi(argv[2]), 3);
    buildDLX();
    if (mode == "list") {
        for (size_t i = 0; i < Treps.size(); i++) { int s = 1; for (int u = 2; u < p; u++) if (mulT(Treps[i], u) == Treps[i]) s++; printf("%zu: %d,%d,%d stab %d\n", i, Treps[i][0], Treps[i][1], Treps[i][2], s); }
        printf("rows %zu Treps %zu\n", rows.size(), Treps.size());
        return 0;
    }
    if (mode == "est") {
        long long ns = atoll(argv[3]); if (argc > 4) rng.seed(atoll(argv[4]));
        estMode = true; double totN = 0, totL = 0;
        for (size_t ti = 0; ti < Treps.size(); ti++) {
            estNodes = estLeaves = 0;
            for (long long s = 0; s < ns; s++) { W = 1; runTask(ti); }
            printf("T %zu (%d,%d,%d): nodes %.3e canonical leaves %.3e\n", ti, Treps[ti][0], Treps[ti][1], Treps[ti][2], estNodes / ns, estLeaves / ns);
            totN += estNodes / ns; totL += estLeaves / ns; fflush(stdout);
        }
        printf("EST total nodes %.3e canonical leaves %.3e\n", totN, totL);
        return 0;
    }
    if (mode == "subs") {   // number of subtasks per T representative
        E_countOnly = true; int tot = 0;
        for (size_t ti = 0; ti < Treps.size(); ti++) { E_nsub = 0; runTask2(ti); printf("T %zu subs %d\n", ti, E_nsub); tot += E_nsub; }
        printf("total subtasks %d\n", tot); return 0;
    }
    if (mode == "enum2") {
        if (getenv("SUB")) E_sub = atoi(getenv("SUB"));
        int t0 = atoi(argv[3]), t1 = min((int)Treps.size(), atoi(argv[4]));
        if (argc > 5) fsurv = fopen(argv[5], "a");
        noCheck = getenv("NOCHECK") != nullptr; if (getenv("TLIM")) tlim = atof(getenv("TLIM"));
        if (getenv("DUMP")) fdump = fopen(getenv("DUMP"), "a");
        for (int ti = t0; ti < t1; ti++) {
            long long l0 = leaves, c0 = canonLeaves, k0 = nchecked, s1 = st1pass, s2 = st2pass, n0 = e2nodes, cn0 = cnodes;
            tStart = chrono::steady_clock::now(); timeUp = false;
            runTask2(ti);
            double sec = chrono::duration<double>(chrono::steady_clock::now() - tStart).count();
            printf("task %d sub %d T %d,%d,%d enodes %lld leaves %lld canon %lld checked %lld stage1 %lld stage2 %lld cnodes %lld sec %.2f%s\n", ti, E_sub, Treps[ti][0], Treps[ti][1], Treps[ti][2],
                   e2nodes - n0, leaves - l0, canonLeaves - c0, nchecked - k0, st1pass - s1, st2pass - s2, cnodes - cn0, sec, timeUp ? " INCOMPLETE(TLIM)" : "");
            fflush(stdout);
        }
        return 0;
    }
    if (mode == "enum") {
        int t0 = atoi(argv[3]), t1 = min((int)Treps.size(), atoi(argv[4]));
        if (argc > 5) fsurv = fopen(argv[5], "a");
        noCheck = getenv("NOCHECK") != nullptr; if (getenv("TLIM")) tlim = atof(getenv("TLIM"));
        if (getenv("DUMP")) fdump = fopen(getenv("DUMP"), "a");
        for (int ti = t0; ti < t1; ti++) {
            long long l0 = leaves, c0 = canonLeaves, k0 = nchecked, s1 = st1pass, s2 = st2pass, n0 = nodeCount;
            tStart = chrono::steady_clock::now(); timeUp = false;
            runTask(ti);
            double sec = chrono::duration<double>(chrono::steady_clock::now() - tStart).count();
            printf("task %d T %d,%d,%d nodes %lld leaves %lld canon %lld checked %lld stage1 %lld stage2 %lld sec %.2f%s\n", ti, Treps[ti][0], Treps[ti][1], Treps[ti][2],
                   nodeCount - n0, leaves - l0, canonLeaves - c0, nchecked - k0, st1pass - s1, st2pass - s2, sec, timeUp ? " INCOMPLETE(TLIM)" : "");
            fflush(stdout);
        }
        return 0;
    }
    return 1;
}
