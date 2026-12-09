// arc19verify/av.cpp -- independent second implementation (written from scratch, no arc19r code).
// Setting: plane of order n = p-1, sigma of order p fixing P and a line l (antiflag), arc A = {P} u O_1 u ... u O_{D-1}
// of degree D. Points (a,u): orbit a, u in Z_p; (a,u) on m_u (line through P).  Base class = blocks of A on lines through
// x_0 other than m_0, i.e. B_k = union_a (a, S_ka), u != 0.  (D = 3, p = 19 is the target.)
//
// Enumerator: point-by-point exact cover (smallest uncovered point), difference items as bit masks, canonical
//   form = lexicographically least "sorted partner list" over all multipliers mu in Z_p^*, checked at the leaf.
// Checker: enumerates ALL valid columns c (= external points Q=(c,0) on m_0) by an MRV exact cover over the points of
//   A minus b0 with forward checking, then the external-translate completion, then the 180-block exact cover by
//   NOTH pairwise compatible columns.  Conditions used (all from the plane axioms, derived in NOTES.md):
//   (alpha) column partition, (beta) (a,c) differences = A\b0 covered once, (delta) (c,c) differences exactly once
//   (secant part + external groups, at most NEXT groups), (eps) row partition of secant rows, (zeta) (c,c') at most once.
//
// usage:
//   av subs p D L [ALLA]                -> number of subtasks (prefixes of depth L)
//   av enum p D L s0 s1 MODE [survfile]  MODE = count | check ; runs subtasks s0..s1-1 ; ALLA env -> no a=1 restriction
//   av checkfile file                    -> check a base class file (p D header, one block per line "a,u a,u ...")
//   av where file L                      -> canonical form of a base class and the subtask containing it
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128; typedef unsigned int u32;
static int p, D, NA, NP, NSEC, NEXT, NOTH; static bool ALLA = false; static bool SLOWCK = getenv("SLOWCK") != nullptr;
static inline int md(int x) { x %= p; if (x < 0) x += p; return x; }
static inline int PT(int a, int u) { return a * (p - 1) + u - 1; }
static inline int PA(int i) { return i / (p - 1); }
static inline int PU(int i) { return i % (p - 1) + 1; }
static void setp(int pp, int DD) {
    p = pp; D = DD; NA = D - 1; NP = NA * (p - 1);
    if (NP % D) { fprintf(stderr, "bad p,D\n"); exit(1); }
    NSEC = NP / D; NEXT = (p - 2) - NSEC; NOTH = (p - 2) - NA;
}
struct B3 { u64 w[3] = {0, 0, 0};
    void set(int i) { w[i >> 6] |= 1ULL << (i & 63); }
    bool get(int i) const { return w[i >> 6] >> (i & 63) & 1; }
    bool any() const { return w[0] | w[1] | w[2]; }
};
static inline B3 AND(const B3& a, const B3& b) { B3 r; for (int i = 0; i < 3; i++) r.w[i] = a.w[i] & b.w[i]; return r; }
static inline int POP(const B3& a) { return __builtin_popcountll(a.w[0]) + __builtin_popcountll(a.w[1]) + __builtin_popcountll(a.w[2]); }

// ======================= checker =======================
struct Checker {
    vector<vector<int>> blk;          // blocks as point indices
    vector<vector<vector<int>>> S;    // S[k][a] = list of u
    int NO; vector<int> ok, os; vector<u64> opm; vector<B3> ptOpts; u64 full;
    vector<B3> cols; vector<vector<vector<int>>> colT; // valid columns: option set, translates per row
    long long nodes = 0;
    int T[64][32]; int Tn[64]; int idx[64][32]; vector<B3> kill;
    void init(const vector<vector<int>>& b) {
        blk = b; int nb = b.size(); if (nb != NSEC) { fprintf(stderr, "nb %d != NSEC %d\n", nb, NSEC); exit(1); }
        S.assign(nb, vector<vector<int>>(NA));
        for (int k = 0; k < nb; k++) for (int x : b[k]) S[k][PA(x)].push_back(PU(x));
        ok.clear(); os.clear(); opm.clear();
        for (int k = 0; k < nb; k++) for (int s = 1; s < p; s++) {
            bool bad = false; for (int x : b[k]) if (PU(x) == s) bad = true;
            if (bad) continue;
            u64 m = 0; for (int x : b[k]) { int a = PA(x), u = PU(x); m |= 1ULL << PT(a, md(u - s)); }
            ok.push_back(k); os.push_back(s); opm.push_back(m);
        }
        NO = ok.size(); if (NO > 192) { fprintf(stderr, "NO too big\n"); exit(1); }
        ptOpts.assign(NP, B3());
        for (int o = 0; o < NO; o++) for (int i = 0; i < NP; i++) if (opm[o] >> i & 1) ptOpts[i].set(o);
        full = (NP == 64) ? ~0ULL : ((1ULL << NP) - 1);
        for (int k = 0; k < 64; k++) for (int t = 0; t < 32; t++) idx[k][t] = -1;
        for (int o = 0; o < NO; o++) idx[ok[o]][os[o]] = o;
        kill.assign(NO, B3());
        for (int o = 0; o < NO; o++) for (int o2 = 0; o2 < NO; o2++) if ((opm[o] & opm[o2]) || os[o] == os[o2]) kill[o].set(o2);
        cols.clear(); colT.clear(); nodes = 0;
    }
    // can option o be added given usedD and current translates of its row?
    bool diffOK(int o, u32 usedD) const {
        int k = ok[o], s = os[o]; u32 d0 = usedD;
        for (int i = 0; i < Tn[k]; i++) { int d = md(s - T[k][i]), e = p - d;
            if (d0 >> d & 1) return false; d0 |= 1u << d; if (d0 >> e & 1) return false; d0 |= 1u << e; }
        return true;
    }
    bool part(u32 R, u32 M, int g) {  // split R into <= g groups whose ordered inner differences are exactly M
        if (!R) return M == 0; if (!g) return false;
        int r = __builtin_ctz(R); u32 rest = R & ~(1u << r);
        for (u32 sub = rest;; sub = (sub - 1) & rest) {
            u32 G = sub | (1u << r); u32 dm = 0; bool okk = true;
            for (int x = 1; x < p && okk; x++) if (G >> x & 1) for (int y = 1; y < p; y++) if (y != x && (G >> y & 1)) {
                int d = md(x - y); if (!(M >> d & 1) || (dm >> d & 1)) { okk = false; break; } dm |= 1u << d; }
            if (okk && part(R & ~G, M & ~dm, g - 1)) return true;
            if (!sub) break;
        }
        return false;
    }
    void dfs(u64 cov, u32 usedT, u32 usedD, B3 alive, B3 chosen) {
        nodes++;
        if (cov == full) {
            u32 allT = ((1u << p) - 2); u32 R = allT & ~usedT, M = allT & ~usedD;
            if (part(R, M, NEXT)) {
                cols.push_back(chosen);
                vector<vector<int>> tt(NSEC); for (int k = 0; k < NSEC; k++) tt[k].assign(T[k], T[k] + Tn[k]);
                colT.push_back(tt);
            }
            return;
        }
        int best = -1, bc = 1 << 30;
        for (int i = 0; i < NP; i++) if (!(cov >> i & 1)) { int c = POP(AND(alive, ptOpts[i])); if (c < bc) { bc = c; best = i; if (!c) return; } }
        B3 cand = AND(alive, ptOpts[best]);
        for (int w = 0; w < 3; w++) for (u64 x = cand.w[w]; x; x &= x - 1) {
            int o = w * 64 + __builtin_ctzll(x);
            if (!diffOK(o, usedD)) continue;
            int k = ok[o], s = os[o]; u32 nD = usedD;
            for (int i = 0; i < Tn[k]; i++) { int d = md(s - T[k][i]); nD |= 1u << d; nD |= 1u << (p - d); }
            T[k][Tn[k]++] = s;
            u64 ncov = cov | opm[o]; u32 nT = usedT | (1u << s);
            B3 na;
            if (SLOWCK) {
                for (int w2 = 0; w2 < 3; w2++) for (u64 y = alive.w[w2]; y; y &= y - 1) {
                    int o2 = w2 * 64 + __builtin_ctzll(y);
                    if (opm[o2] & ncov) continue; if (nT >> os[o2] & 1) continue; if (!diffOK(o2, nD)) continue;
                    na.set(o2);
                }
            } else {
                // incremental: drop options meeting the new block or using s; then options hit by the new differences
                for (int w2 = 0; w2 < 3; w2++) na.w[w2] = alive.w[w2] & ~kill[o].w[w2];
                u32 newD = nD & ~usedD;
                for (int k2 = 0; k2 < NSEC; k2++) for (int i = 0; i < Tn[k2]; i++) { int t = T[k2][i];
                    for (u32 z = newD; z; z &= z - 1) { int d = __builtin_ctz(z); int o2 = idx[k2][md(t + d)]; if (o2 >= 0) na.w[o2 >> 6] &= ~(1ULL << (o2 & 63)); } }
                for (int s2 = 1; s2 < p; s2++) { int o2 = idx[k][s2]; if (o2 >= 0 && na.get(o2) && !diffOK(o2, nD)) na.w[o2 >> 6] &= ~(1ULL << (o2 & 63)); }
            }
            B3 nc = chosen; nc.set(o);
            dfs(ncov, nT, nD, na, nc);
            Tn[k]--;
        }
    }
    // stage 2: exact cover of all NO options by NOTH pairwise compatible columns
    vector<vector<char>> compat; vector<int> pick; long long s2nodes = 0; vector<vector<int>> covers;
    bool cover(B3 covd, int n) {
        s2nodes++;
        if (n == NOTH) { for (int o = 0; o < NO; o++) if (!covd.get(o)) return false; return true; }
        int best = -1, bc = 1 << 30;
        for (int o = 0; o < NO; o++) if (!covd.get(o)) {
            int c = 0; for (int ci : covers[o]) { bool g = !(AND(cols[ci], covd).any()); for (int q : pick) if (!compat[q][ci]) g = false; if (g) c++; }
            if (c < bc) { bc = c; best = o; }
        }
        if (best < 0 || bc == 0) return false;
        for (int ci : covers[best]) {
            if (AND(cols[ci], covd).any()) continue; bool g = true; for (int q : pick) if (!compat[q][ci]) g = false; if (!g) continue;
            B3 nc = covd; for (int w = 0; w < 3; w++) nc.w[w] |= cols[ci].w[w];
            pick.push_back(ci); if (cover(nc, n + 1)) return true; pick.pop_back();
        }
        return false;
    }
    // returns: number of valid columns; *pass2 = 1 if stage 2 (exact cover) succeeded, *covall = every option in some column
    int run(int* covall, int* pass2) {
        memset(Tn, 0, sizeof Tn);
        B3 alive; for (int o = 0; o < NO; o++) alive.set(o);
        dfs(0, 0, 0, alive, B3());
        int nc = cols.size(); *covall = 0; *pass2 = 0;
        if (nc < NOTH) return nc;
        covers.assign(NO, {}); for (int ci = 0; ci < nc; ci++) for (int o = 0; o < NO; o++) if (cols[ci].get(o)) covers[o].push_back(ci);
        for (int o = 0; o < NO; o++) if (covers[o].empty()) return nc;
        *covall = 1;
        compat.assign(nc, vector<char>(nc, 1));
        for (int a = 0; a < nc; a++) for (int b = 0; b < nc; b++) if (a != b) {
            u32 seen = 0; bool g = true;
            for (int k = 0; k < NSEC && g; k++) for (int s : colT[a][k]) for (int t : colT[b][k]) { int d = md(t - s); if (!d || (seen >> d & 1)) g = false; seen |= 1u << d; }
            compat[a][b] = g;
        }
        pick.clear(); *pass2 = cover(B3(), 0);
        return nc;
    }
};

// ======================= enumerator =======================
static vector<u64> bpm; static vector<u128> bdm; static vector<int> btyp; static vector<vector<int>> bpts; static vector<vector<int>> byMin;
static int NDC; // diff classes
static int dcls(int a, int b) { if (a > b) swap(a, b); int c = 0; for (int x = 0; x < a; x++) c += NA - x; return c + (b - a); }
static void genBlocks() {
    bpm.clear(); bdm.clear(); btyp.clear(); bpts.clear(); byMin.assign(NP, {});
    vector<int> cur;
    function<void(int)> rec = [&](int st) {
        if ((int)cur.size() == D) {
            u128 dm = 0; bool good = true;
            for (int i = 0; i < D && good; i++) for (int j = 0; j < D && good; j++) if (i != j) {
                int a = PA(cur[i]), b = PA(cur[j]); int d = md(PU(cur[j]) - PU(cur[i]));
                if (a > b) continue;                      // (a,a): both orders; (a<b): one order
                if (d == 0) { good = false; break; }
                int bit = dcls(a, b) * (p - 1) + d - 1; if (dm >> bit & 1) { good = false; break; } dm |= (u128)1 << bit;
            }
            if (!good) return;
            u64 m = 0; for (int x : cur) m |= 1ULL << x;
            int ty = 0; bool all0 = true, all1 = true; for (int x : cur) { if (PA(x) != 0) all0 = false; if (PA(x) != 1) all1 = false; }
            ty = all0 ? 1 : (all1 ? 2 : 0);
            byMin[cur[0]].push_back(bpm.size()); bpm.push_back(m); bdm.push_back(dm); btyp.push_back(ty); bpts.push_back(cur);
            return;
        }
        for (int x = st; x < NP; x++) { cur.push_back(x); rec(x + 1); cur.pop_back(); }
    };
    rec(0);
    NDC = NA * (NA + 1) / 2;
}
static u64 FULLP;
struct EnumState { u64 cov; u128 dm; int n1, n2; vector<int> ch; };
static vector<EnumState> prefixes;
static bool admissible(int b, const EnumState& st) {
    if (bpm[b] & st.cov) return false; if (bdm[b] & st.dm) return false;
    if (!ALLA && D == 3) { if (btyp[b] == 1 && st.n1 >= 1) return false; if (btyp[b] == 2 && st.n2 >= (p - 1) / 6 - 1) return false; }
    return true;
}
static void apply(int b, EnumState& st) { st.cov |= bpm[b]; st.dm |= bdm[b]; if (btyp[b] == 1) st.n1++; if (btyp[b] == 2) st.n2++; st.ch.push_back(b); }
static void genPrefixes(EnumState st, int L) {
    if ((int)st.ch.size() == L || st.cov == FULLP) { prefixes.push_back(st); return; }
    int p0 = __builtin_ctzll(~st.cov);
    for (int b : byMin[p0]) if (admissible(b, st)) { EnumState s2 = st; apply(b, s2); genPrefixes(s2, L); }
}
// canonical check: returns stabilizer size if canonical, 0 otherwise
static int inv_[64];
static int canonStab(const vector<int>& ch, vector<array<int, 3>>& part) {
    // part[x] = sorted partners of x (D-1 <= 3)
    for (int b : ch) for (int x : bpts[b]) { int c = 0; for (int y : bpts[b]) if (y != x) part[x][c++] = y; sort(part[x].begin(), part[x].begin() + c); }
    int stab = 1;
    for (int mu = 2; mu < p; mu++) {
        int iv = inv_[mu]; int cmp = 0;
        for (int x = 0; x < NP && !cmp; x++) {
            int q = PT(PA(x), md(PU(x) * iv)); array<int, 3> im;
            for (int c = 0; c < D - 1; c++) { int y = part[q][c]; im[c] = PT(PA(y), md(PU(y) * mu)); }
            sort(im.begin(), im.begin() + (D - 1));
            for (int c = 0; c < D - 1; c++) { if (im[c] < part[x][c]) { cmp = -1; break; } if (im[c] > part[x][c]) { cmp = 1; break; } }
        }
        if (cmp < 0) return 0; if (cmp == 0) stab++;
    }
    return stab;
}
struct Stats { long long leaves = 0, canon = 0, orbsum = 0, checked = 0, covall = 0, pass2 = 0, cnodes = 0; long long hist[64] = {0}; };
static Stats ST; static bool DOCHECK = false; static FILE* SURV = nullptr; static FILE* DUMPF = nullptr; static Checker CK;
static vector<array<int, 3>> PART;
static void leaf(const vector<int>& ch) {
    ST.leaves++;
    int st = canonStab(ch, PART); if (!st) return;
    ST.canon++; ST.orbsum += (p - 1) / st;
    if (DUMPF) { for (int x : ch) { for (int q : bpts[x]) fprintf(DUMPF, "%d,%d ", PA(q), PU(q)); fprintf(DUMPF, "| "); } fprintf(DUMPF, "\n"); }
    if (!DOCHECK) return;
    vector<vector<int>> b; for (int x : ch) b.push_back(bpts[x]);
    CK.init(b); int ca, p2; int nc = CK.run(&ca, &p2);
    ST.checked++; ST.hist[min(nc, 63)]++; ST.covall += ca; ST.pass2 += p2; ST.cnodes += CK.nodes;
    if (p2 && SURV) { for (auto& bb : b) { for (int x : bb) fprintf(SURV, "%d,%d ", PA(x), PU(x)); fprintf(SURV, "| "); } fprintf(SURV, "\n"); fflush(SURV); }
}
static long long ENODES = 0;
static void edfs(EnumState& st) {
    ENODES++;
    if (st.cov == FULLP) { leaf(st.ch); return; }
    int p0 = __builtin_ctzll(~st.cov);
    for (int b : byMin[p0]) if (admissible(b, st)) {
        u64 c0 = st.cov; u128 d0 = st.dm; int a1 = st.n1, a2 = st.n2;
        apply(b, st); edfs(st);
        st.cov = c0; st.dm = d0; st.n1 = a1; st.n2 = a2; st.ch.pop_back();
    }
}
static void initAll(int pp, int DD) {
    setp(pp, DD); genBlocks(); FULLP = (NP == 64) ? ~0ULL : ((1ULL << NP) - 1);
    for (int x = 1; x < p; x++) for (int y = 1; y < p; y++) if (x * y % p == 1) inv_[x] = y;
    PART.assign(NP, {0, 0, 0});
}
static vector<vector<int>> readBase(const char* fn) {
    FILE* f = fopen(fn, "r"); if (!f) { perror(fn); exit(1); }
    int pp, DD; if (fscanf(f, "%d %d", &pp, &DD) != 2) exit(1); initAll(pp, DD);
    vector<vector<int>> b; char line[4096];
    fgets(line, sizeof line, f);
    while (fgets(line, sizeof line, f)) {
        vector<int> cur; char* q = line; int a, u, n;
        while (sscanf(q, " %d,%d%n", &a, &u, &n) == 2) { cur.push_back(PT(a, u)); q += n; }
        if (!cur.empty()) { sort(cur.begin(), cur.end()); b.push_back(cur); }
    }
    return b;
}
// ======================= j-first enumerator (D = 3, fixed a) =======================
// Order: (1) orbit-2 ("j") structure = a partition of Z_p^* into nTj triples, nPj pairs, singles with all pure-2 ordered
// differences distinct; keep it only if it is least among its multiplier images (key = partner list per point),
// record its stabilizer. (2) attach orbit-1 ("i") values: each j-pair gets one i-value, each j-single an i-pair, MRV
// order; the 3a leftover i-values must form a triple(s) with the leftover pure-1 differences. (3) at the leaf, the full
// class must be least under the stabilizer of its j-structure.
static int AJ = 1, nTj, nPj, nSj; static bool OLDATT = getenv("OLDATT") != nullptr;
struct JS { vector<array<int, 3>> tr; vector<array<int, 2>> pr; vector<int> sg; vector<int> stab; };
static vector<JS> JL; static long long JLAB = 0;
static void jkey(const int part[][2], int mu, int out[][2]) {  // image key of j-structure under mu
    for (int y = 1; y < p; y++) { int q = md(y * mu); int a = part[y][0] ? md(part[y][0] * mu) : 0, b = part[y][1] ? md(part[y][1] * mu) : 0;
        if (a > b) swap(a, b); out[q][0] = a; out[q][1] = b; }
}
static void genJ() {
    int part[32][2]; int asg[32]; memset(asg, 0, sizeof asg);
    vector<array<int, 3>> tr; vector<array<int, 2>> pr; vector<int> sg;
    function<void(u32, int, int, int)> rec = [&](u32 used, int nt, int np, int ns) {
        int y = 1; while (y < p && asg[y]) y++;
        if (y == p) {
            if (nt != nTj || np != nPj || ns != nSj) return;
            JLAB++;
            for (int x = 1; x < p; x++) part[x][0] = part[x][1] = 0;
            for (auto& t : tr) for (int i = 0; i < 3; i++) { int c = 0; for (int j = 0; j < 3; j++) if (j != i) part[t[i]][c++] = t[j]; if (part[t[i]][0] > part[t[i]][1]) swap(part[t[i]][0], part[t[i]][1]); }
            for (auto& q : pr) { part[q[0]][1] = q[1]; part[q[1]][1] = q[0]; }
            vector<int> stab{1}; int img[32][2];
            for (int mu = 2; mu < p; mu++) {
                jkey(part, mu, img); int cmp = 0;
                for (int x = 1; x < p && !cmp; x++) for (int c = 0; c < 2 && !cmp; c++) { if (img[x][c] < part[x][c]) cmp = -1; else if (img[x][c] > part[x][c]) cmp = 1; }
                if (cmp < 0) return; if (cmp == 0) stab.push_back(mu);
            }
            JL.push_back(JS{tr, pr, sg, stab}); return;
        }
        asg[y] = 1;
        if (ns < nSj) { sg.push_back(y); rec(used, nt, np, ns + 1); sg.pop_back(); }
        for (int z = y + 1; z < p; z++) if (!asg[z]) {
            int d = md(z - y), e = p - d;
            if ((used >> d & 1) || (used >> e & 1)) continue;
            u32 u2 = used | (1u << d) | (1u << e);
            asg[z] = 1;
            if (np < nPj) { pr.push_back({y, z}); rec(u2, nt, np + 1, ns); pr.pop_back(); }
            if (nt < nTj) for (int w = z + 1; w < p; w++) if (!asg[w]) {
                int d1 = md(w - y), e1 = p - d1, d2 = md(w - z), e2 = p - d2; u32 u3 = u2; bool ok = true;
                for (int dd : {d1, e1, d2, e2}) { if (u3 >> dd & 1) { ok = false; break; } u3 |= 1u << dd; }
                if (!ok) continue;
                asg[w] = 1; tr.push_back({y, z, w}); rec(u3, nt + 1, np, ns); tr.pop_back(); asg[w] = 0;
            }
            asg[z] = 0;
        }
        asg[y] = 0;
    };
    rec(0, 0, 0, 0);
}
static long long INODES = 0;
static void leafJ(const JS& js, const int* pairI /*per j-single: two i values*/, const int* singI /*per j-pair*/, const int* triI) {
    vector<vector<int>> b;
    for (auto& t : js.tr) b.push_back({PT(1, t[0]), PT(1, t[1]), PT(1, t[2])});
    for (size_t k = 0; k < js.pr.size(); k++) b.push_back({PT(0, singI[k]), PT(1, js.pr[k][0]), PT(1, js.pr[k][1])});
    for (size_t k = 0; k < js.sg.size(); k++) b.push_back({PT(0, pairI[2 * k]), PT(0, pairI[2 * k + 1]), PT(1, js.sg[k])});
    for (int t = 0; t < AJ; t++) b.push_back({PT(0, triI[3 * t]), PT(0, triI[3 * t + 1]), PT(0, triI[3 * t + 2])});
    for (auto& x : b) sort(x.begin(), x.end());
    ST.leaves++;
    // canonical among the stabilizer of the j-structure
    for (auto& x : b) for (int q : x) { int c = 0; for (int y : x) if (y != q) PART[q][c++] = y; sort(PART[q].begin(), PART[q].begin() + 2); }
    int stab = 1;
    for (size_t m = 1; m < js.stab.size(); m++) {
        int mu = js.stab[m], iv = inv_[mu]; int cmp = 0;
        for (int x = 0; x < NP && !cmp; x++) {
            int q = PT(PA(x), md(PU(x) * iv)); int im[2];
            for (int c = 0; c < 2; c++) { int y = PART[q][c]; im[c] = PT(PA(y), md(PU(y) * mu)); }
            if (im[0] > im[1]) swap(im[0], im[1]);
            for (int c = 0; c < 2; c++) { if (im[c] < PART[x][c]) { cmp = -1; break; } if (im[c] > PART[x][c]) { cmp = 1; break; } }
        }
        if (cmp < 0) return; if (cmp == 0) stab++;
    }
    ST.canon++; ST.orbsum += (p - 1) / stab;
    if (DUMPF) { for (auto& x : b) { for (int q : x) fprintf(DUMPF, "%d,%d ", PA(q), PU(q)); fprintf(DUMPF, "| "); } fprintf(DUMPF, "\n"); }
    if (!DOCHECK) return;
    CK.init(b); int ca, p2; int nc = CK.run(&ca, &p2);
    ST.checked++; ST.hist[min(nc, 63)]++; ST.covall += ca; ST.pass2 += p2; ST.cnodes += CK.nodes;
    if (p2 && SURV) { for (auto& bb : b) { for (int x : bb) fprintf(SURV, "%d,%d ", PA(x), PU(x)); fprintf(SURV, "| "); } fprintf(SURV, "\n"); fflush(SURV); }
}
static void attachI(const JS& js) {
    int nPr = js.pr.size(), nSg = js.sg.size();
    int singI[32], pairI[64], triI[16]; char done[64]; memset(done, 0, sizeof done);
    function<void(u32, u32, u32, int)> rec = [&](u32 freeI, u32 mixU, u32 p1U, int left) {
        INODES++;
        if (!left) {
            // leftover i-values form AJ triples (AJ = 1 here; general AJ via small search)
            vector<int> R; for (int u = 1; u < p; u++) if (freeI >> u & 1) R.push_back(u);
            if ((int)R.size() != 3 * AJ) return;
            function<void(u32, int)> trip = [&](u32 used, int t) {
                if (t == AJ) { leafJ(js, pairI, singI, triI); return; }
                int idx[3]; int cnt = 0; // pick the smallest unused as first
                vector<int> rem; for (int k = 0; k < (int)R.size(); k++) { bool in = false; for (int s = 0; s < 3 * t; s++) if (triI[s] == R[k]) in = true; if (!in) rem.push_back(R[k]); }
                (void)idx; (void)cnt;
                for (size_t a = 1; a < rem.size(); a++) for (size_t c = a + 1; c < rem.size(); c++) {
                    int x = rem[0], y = rem[a], z = rem[c]; u32 u = used; bool ok = true;
                    for (int dd : {md(x - y), md(y - x), md(x - z), md(z - x), md(y - z), md(z - y)}) { if (u >> dd & 1) { ok = false; break; } u |= 1u << dd; }
                    if (!ok) continue;
                    triI[3 * t] = x; triI[3 * t + 1] = y; triI[3 * t + 2] = z; trip(u, t + 1);
                }
            };
            trip(p1U, 0);
            return;
        }
        // MRV over unassigned items: items 0..nPr-1 = j-pairs (need one i), nPr.. = j-singles (need i-pair)
        int best = -1, bc = 1 << 30;
        for (int it = 0; it < nPr + nSg && bc > 0; it++) if (!done[it]) {
            int c = 0;
            if (it < nPr) { int y1 = js.pr[it][0], y2 = js.pr[it][1];
                for (int u = 1; u < p; u++) if (freeI >> u & 1) { int d1 = md(y1 - u), d2 = md(y2 - u); if (d1 && d2 && !(mixU >> d1 & 1) && !(mixU >> d2 & 1)) c++; } }
            else { int y = js.sg[it - nPr];
                for (int u = 1; u < p; u++) if (freeI >> u & 1) { int d1 = md(y - u); if (!d1 || (mixU >> d1 & 1)) continue;
                    for (int v = u + 1; v < p; v++) if (freeI >> v & 1) { int d2 = md(y - v); if (!d2 || (mixU >> d2 & 1)) continue; int e = md(u - v); if ((p1U >> e & 1) || (p1U >> (p - e) & 1)) continue; c++; } } }
            if (c < bc) { bc = c; best = it; }
        }
        if (bc == 0) return;
        done[best] = 1;
        if (best < nPr) { int y1 = js.pr[best][0], y2 = js.pr[best][1];
            for (int u = 1; u < p; u++) if (freeI >> u & 1) { int d1 = md(y1 - u), d2 = md(y2 - u); if (d1 && d2 && !(mixU >> d1 & 1) && !(mixU >> d2 & 1)) {
                singI[best] = u; rec(freeI & ~(1u << u), mixU | (1u << d1) | (1u << d2), p1U, left - 1); } } }
        else { int k = best - nPr, y = js.sg[k];
            for (int u = 1; u < p; u++) if (freeI >> u & 1) { int d1 = md(y - u); if (!d1 || (mixU >> d1 & 1)) continue;
                for (int v = u + 1; v < p; v++) if (freeI >> v & 1) { int d2 = md(y - v); if (!d2 || (mixU >> d2 & 1)) continue; int e = md(u - v); if ((p1U >> e & 1) || (p1U >> (p - e) & 1)) continue;
                    pairI[2 * k] = u; pairI[2 * k + 1] = v;
                    rec(freeI & ~(1u << u) & ~(1u << v), mixU | (1u << d1) | (1u << d2), p1U | (1u << e) | (1u << (p - e)), left - 1); } } }
        done[best] = 0;
    };
    rec(((1u << p) - 2), 0, 0, nPr + nSg);
}
// Same attachment as one exact cover with bitsets (MRV): items = j-singles, j-pairs, i-values, mixed differences,
// pure-1 classes {d,-d}; options = (j-single, i-pair), (j-pair, i-value), i-triple (AJ of them, implied by counts).
static void attachX(const JS& js) {
    int nPr = js.pr.size(), nSg = js.sg.size(); int H = (p - 1) / 2;
    int I_S = 0, I_P = nSg, I_I = nSg + nPr, I_M = I_I + (p - 1), I_C = I_M + (p - 1), NI = I_C + H;
    if (NI > 64) { fprintf(stderr, "NI\n"); exit(1); }
    auto cls = [&](int d) { d = md(d); return min(d, p - d) - 1; };
    vector<u64> om; vector<array<int, 4>> od; // kind, a, b, c
    for (int k = 0; k < nSg; k++) { int y = js.sg[k];
        for (int u = 1; u < p; u++) for (int v = u + 1; v < p; v++) { int d1 = md(y - u), d2 = md(y - v); if (!d1 || !d2) continue;
            om.push_back((1ULL << (I_S + k)) | (1ULL << (I_I + u - 1)) | (1ULL << (I_I + v - 1)) | (1ULL << (I_M + d1 - 1)) | (1ULL << (I_M + d2 - 1)) | (1ULL << (I_C + cls(u - v))));
            od.push_back({0, k, u, v}); } }
    for (int k = 0; k < nPr; k++) { int y1 = js.pr[k][0], y2 = js.pr[k][1];
        for (int u = 1; u < p; u++) { int d1 = md(y1 - u), d2 = md(y2 - u); if (!d1 || !d2) continue;
            om.push_back((1ULL << (I_P + k)) | (1ULL << (I_I + u - 1)) | (1ULL << (I_M + d1 - 1)) | (1ULL << (I_M + d2 - 1))); od.push_back({1, k, u, 0}); } }
    for (int x = 1; x < p; x++) for (int y = x + 1; y < p; y++) for (int z = y + 1; z < p; z++) {
        int c1 = cls(y - x), c2 = cls(z - x), c3 = cls(z - y); if (c1 == c2 || c1 == c3 || c2 == c3) continue;
        om.push_back((1ULL << (I_I + x - 1)) | (1ULL << (I_I + y - 1)) | (1ULL << (I_I + z - 1)) | (1ULL << (I_C + c1)) | (1ULL << (I_C + c2)) | (1ULL << (I_C + c3)));
        od.push_back({2, x, y, z}); }
    int NO = om.size(), W = (NO + 63) / 64;
    vector<u64> itemOpts((size_t)NI * W, 0), conf((size_t)NO * W, 0);
    for (int o = 0; o < NO; o++) for (int i = 0; i < NI; i++) if (om[o] >> i & 1) itemOpts[(size_t)i * W + o / 64] |= 1ULL << (o % 64);
    for (int o = 0; o < NO; o++) for (int i = 0; i < NI; i++) if (om[o] >> i & 1) for (int w = 0; w < W; w++) conf[(size_t)o * W + w] |= itemOpts[(size_t)i * W + w];
    u64 FULLI = (NI == 64) ? ~0ULL : ((1ULL << NI) - 1);
    vector<u64> stack((size_t)(NI + 2) * W); vector<int> chosen;
    for (int w = 0; w < W; w++) stack[w] = ~0ULL; if (NO % 64) stack[W - 1] = (1ULL << (NO % 64)) - 1;
    int singI[32], pairI[64], triI[16];
    function<void(u64, int)> rec = [&](u64 cov, int lev) {
        INODES++;
        u64* al = &stack[(size_t)lev * W];
        if (cov == FULLI) {
            int nt = 0;
            for (int o : chosen) { auto& d = od[o]; if (d[0] == 0) { pairI[2 * d[1]] = d[2]; pairI[2 * d[1] + 1] = d[3]; } else if (d[0] == 1) singI[d[1]] = d[2]; else { triI[3 * nt] = d[1]; triI[3 * nt + 1] = d[2]; triI[3 * nt + 2] = d[3]; nt++; } }
            leafJ(js, pairI, singI, triI); return;
        }
        int best = -1, bc = 1 << 30;
        for (u64 un = FULLI & ~cov; un; un &= un - 1) { int i = __builtin_ctzll(un); int c = 0; const u64* io = &itemOpts[(size_t)i * W];
            for (int w = 0; w < W; w++) c += __builtin_popcountll(al[w] & io[w]); if (c < bc) { bc = c; best = i; if (!c) return; } }
        const u64* io = &itemOpts[(size_t)best * W]; u64* nx = &stack[(size_t)(lev + 1) * W];
        for (int w = 0; w < W; w++) for (u64 x = al[w] & io[w]; x; x &= x - 1) { int o = w * 64 + __builtin_ctzll(x);
            const u64* cf = &conf[(size_t)o * W]; for (int w2 = 0; w2 < W; w2++) nx[w2] = al[w2] & ~cf[w2];
            chosen.push_back(o); rec(cov | om[o], lev + 1); chosen.pop_back(); }
    };
    rec(0, 0);
}
static void initJ(int pp) {
    initAll(pp, 3); nTj = (p - 1) / 6 - AJ; nPj = 3 * AJ; nSj = (p - 1) - 3 * nTj - 2 * nPj; genJ();
}
int main(int argc, char** argv) {
    if (getenv("ALLA")) ALLA = true;
    if (getenv("DUMP")) DUMPF = fopen(getenv("DUMP"), "w");
    string mode = argc > 1 ? argv[1] : "";
    if (mode == "jsubs") {  // jsubs p chunk
        initJ(atoi(argv[2])); int ch = atoi(argv[3]);
        printf("jlabeled %lld jcanon %zu chunk %d subs %zu\n", JLAB, JL.size(), ch, (JL.size() + ch - 1) / ch); return 0;
    }
    if (mode == "jenum") {  // jenum p chunk s0 s1 count|check [survfile]
        initJ(atoi(argv[2])); int ch = atoi(argv[3]); int s0 = atoi(argv[4]), s1 = atoi(argv[5]);
        DOCHECK = string(argv[6]) == "check"; if (argc > 7) SURV = fopen(argv[7], "a");
        int ns = (JL.size() + ch - 1) / ch; s1 = min(s1, ns);
        for (int s = s0; s < s1; s++) {
            ST = Stats(); INODES = 0; auto t0 = chrono::steady_clock::now();
            for (size_t j = (size_t)s * ch; j < min(JL.size(), (size_t)(s + 1) * ch); j++) { if (OLDATT) attachI(JL[j]); else attachX(JL[j]); }
            double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("sub %d enodes %lld leaves %lld canon %lld orbsum %lld checked %lld covall %lld pass2 %lld cnodes %lld sec %.1f hist",
                   s, INODES, ST.leaves, ST.canon, ST.orbsum, ST.checked, ST.covall, ST.pass2, ST.cnodes, sec);
            for (int i = 0; i < 64; i++) if (ST.hist[i]) printf(" %d:%lld", i, ST.hist[i]);
            printf("\n"); fflush(stdout);
        }
        return 0;
    }
    if (mode == "subs") {
        initAll(atoi(argv[2]), atoi(argv[3])); int L = atoi(argv[4]);
        genPrefixes(EnumState{0, 0, 0, 0, {}}, L); printf("subs %zu blocks %zu\n", prefixes.size(), bpm.size()); return 0;
    }
    if (mode == "enum") {
        initAll(atoi(argv[2]), atoi(argv[3])); int L = atoi(argv[4]); int s0 = atoi(argv[5]), s1 = atoi(argv[6]);
        DOCHECK = string(argv[7]) == "check"; if (argc > 8) SURV = fopen(argv[8], "a");
        genPrefixes(EnumState{0, 0, 0, 0, {}}, L); s1 = min<int>(s1, prefixes.size());
        for (int s = s0; s < s1; s++) {
            ST = Stats(); auto t0 = chrono::steady_clock::now();
            EnumState st = prefixes[s]; ENODES = 0; edfs(st);
            double sec = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            printf("sub %d enodes %lld leaves %lld canon %lld orbsum %lld checked %lld covall %lld pass2 %lld cnodes %lld sec %.1f hist",
                   s, ENODES, ST.leaves, ST.canon, ST.orbsum, ST.checked, ST.covall, ST.pass2, ST.cnodes, sec);
            for (int i = 0; i < 64; i++) if (ST.hist[i]) printf(" %d:%lld", i, ST.hist[i]);
            printf("\n"); fflush(stdout);
        }
        return 0;
    }
    if (mode == "checkfile") {
        auto b = readBase(argv[2]); CK.init(b); int ca, p2; int nc = CK.run(&ca, &p2);
        printf("p %d D %d NSEC %d NEXT %d NOTH %d options %d\nvalid_columns %d covall %d pass2 %d nodes %lld\n", p, D, NSEC, NEXT, NOTH, CK.NO, nc, ca, p2, CK.nodes);
        for (int ci = 0; ci < nc; ci++) { printf("col %d:", ci); for (int k = 0; k < NSEC; k++) { printf(" ["); for (int s : CK.colT[ci][k]) printf("%d ", s); printf("]"); } printf("\n"); }
        if (p2) { printf("cover:"); for (int q : CK.pick) printf(" %d", q); printf("\n"); }
        return 0;
    }
    if (mode == "where") {
        auto b = readBase(argv[2]); int L = atoi(argv[3]);
        // best image over multipliers, compared via partner key
        vector<vector<int>> best; vector<int> bestKey;
        for (int mu = 1; mu < p; mu++) {
            vector<vector<int>> im; for (auto& bb : b) { vector<int> c; for (int x : bb) c.push_back(PT(PA(x), md(PU(x) * mu))); sort(c.begin(), c.end()); im.push_back(c); }
            vector<int> key(NP * (D - 1));
            for (auto& c : im) for (int x : c) { int k = 0; for (int y : c) if (y != x) key[x * (D - 1) + k++] = y; }
            if (best.empty() || key < bestKey) { best = im; bestKey = key; }
        }
        sort(best.begin(), best.end());
        genPrefixes(EnumState{0, 0, 0, 0, {}}, L);
        for (size_t s = 0; s < prefixes.size(); s++) {
            bool m = true; for (int bi : prefixes[s].ch) if (find(best.begin(), best.end(), bpts[bi]) == best.end()) m = false;
            if (m) printf("canonical image lies in subtask %zu (of %zu)\n", s, prefixes.size());
        }
        for (auto& c : best) { for (int x : c) printf("%d,%d ", PA(x), PU(x)); printf("| "); } printf("\n");
        return 0;
    }
    fprintf(stderr, "see header\n"); return 1;
}
