"""Orbit-matrix (tactical decomposition) feasibility for a collineation group P
fixing a flag (Q,l) of a projective plane of order n.

Abstract input (all derived from the configuration, no plane needed):
  group: multiplication table T (T[i][j] = i*j), identity e, inverse inv
  Aorb:  list of subgroups HA_i (stabilizer of a representative a_i of the i-th P-orbit on A = l - Q)
  Borb:  list of subgroups HB_i (stabilizer of a representative m_i of the i-th P-orbit on B = lines on Q, != l)
  fixX(i, g):    number of points of m_i - Q fixed by g in HB_i
  fixS(i, g):    number of lines != l through a_i fixed by g in HA_i
Point orbits on X (points off l) <-> HB_i-orbits on m_i - Q; line orbits on X* <-> HA_i-orbits on star(a_i)-l.
Variables:
  y[O][a][L] = [the line x_O a lies in L]     (x_O representative of O, a in A, L over the block of a)
  z[L][m][O] = [the point lambda_L cap m lies in O]
Constraints:
  exactly one; invariance under P_x (resp. P_lambda); stabilizer compatibility
  P_x cap P_a = P_x cap P_lambda for some lambda in L through a (dually);
  |O| d(O,L) = |L| e(L,O);
  eq:star: sum_L d(O1,L) e(L,O2) = |O2| - |O2 cap x1Q| + n [O1=O2]  and the dual.
"""
import itertools, sys
from ortools.sat.python import cp_model


class Grp:
    def __init__(self, T, e, inv):
        self.T, self.e, self.inv, self.n = T, e, inv, len(T)

    def mul(self, a, b):
        return self.T[a][b]

    def conjS(self, g, H):  # g H g^-1
        T, inv = self.T, self.inv
        return frozenset(T[T[g][h]][inv[g]] for h in H)

    def cosets(self, H):
        seen, res = set(), []
        for g in range(self.n):
            if g in seen:
                continue
            c = frozenset(self.T[g][h] for h in H)
            seen |= c
            res.append((g, c))
        return res  # list of (representative, coset)

    def subgroups_of(self, H):
        H = sorted(H)
        subs = set()

        def clo(gs):
            S = {self.e} | set(gs)
            ch = True
            while ch:
                ch = False
                for a in list(S):
                    for b in list(S):
                        c = self.T[a][b]
                        if c not in S:
                            S.add(c)
                            ch = True
            return frozenset(S)
        for a in H:
            for b in H:
                subs.add(clo([a, b]))
        return sorted(subs, key=lambda s: (len(s), sorted(s)))


def decompose(G, H, fix, size):
    """All decompositions of an H-set of given size into transitive H-sets H/J
    (J up to H-conjugacy) with fixed point numbers fix[g] (g in H).
    Returns list of lists of subgroups J."""
    subs = G.subgroups_of(H)
    # H-conjugacy classes
    classes, seen = [], set()
    for J in subs:
        if J in seen:
            continue
        cl = {G.conjS(h, J) for h in H}
        seen |= cl
        classes.append(J)
    Hl = sorted(H)
    def fixvec(J):
        # fixed points of g on H/J: #{cosets hJ : g h J = h J} = #{h in H : h^-1 g h in J}/|J|
        v = {}
        for g in Hl:
            c = sum(1 for h in Hl if G.T[G.T[G.inv[h]][g]][h] in J)
            v[g] = c // len(J)
        return v
    types = [(J, len(H) // len(J), fixvec(J)) for J in classes]
    res = []
    def rec(i, rem, cur, chosen):
        if rem == 0:
            if all(cur[g] == fix[g] for g in Hl):
                res.append(list(chosen))
            return
        if i == len(types):
            return
        J, ind, fv = types[i]
        c = 0
        while c * ind <= rem:
            nf = {g: cur[g] + c * fv[g] for g in Hl}
            if all(nf[g] <= fix[g] for g in Hl):
                rec(i + 1, rem - c * ind, nf, chosen + [J] * c)
            else:
                break
            c += 1
    rec(0, size, {g: 0 for g in Hl}, [])
    return res


def build_orbits(G, Orb, fixf, n):
    """For each orbit i (stabilizer H_i) decompose the n other objects at the representative.
    Returns list of choices; each choice = list of (i, J)."""
    per = []
    for i, H in enumerate(Orb):
        fix = {g: fixf(i, g) for g in H}
        dec = decompose(G, H, fix, n)
        if not dec:
            return []
        per.append([[(i, J) for J in d] for d in dec])
    return [sum(c, []) for c in itertools.product(*per)]


def model(G, Aorb, Borb, porbs, lorbs, n, tl=600, workers=1, verbose=False, extra=None):
    """porbs: list of (B-orbit index, J); lorbs: list of (A-orbit index, J)."""
    T, inv = G.T, G.inv
    N = G.n
    m = cp_model.CpModel()
    Acos = [G.cosets(H) for H in Aorb]  # A points: (i, (g, coset))
    Bcos = [G.cosets(H) for H in Borb]
    Apts = [(i, g, c) for i in range(len(Aorb)) for (g, c) in Acos[i]]
    Bln = [(i, g, c) for i in range(len(Borb)) for (g, c) in Bcos[i]]
    assert len(Apts) == n and len(Bln) == n
    def act_coset(h, c):
        return frozenset(T[h][x] for x in c)
    Aidx = {(i, c): k for k, (i, g, c) in enumerate(Apts)}
    Bidx = {(i, c): k for k, (i, g, c) in enumerate(Bln)}
    sizeO = [N // len(J) for (i, J) in porbs]
    sizeL = [N // len(J) for (i, J) in lorbs]
    LofA = {i: [k for k, (j, J) in enumerate(lorbs) if j == i] for i in range(len(Aorb))}
    OofB = {i: [k for k, (j, J) in enumerate(porbs) if j == i] for i in range(len(Borb))}
    y = {}
    for o, (bi, JO) in enumerate(porbs):
        for ka, (ai, g, c) in enumerate(Apts):
            Pa = G.conjS(g, Aorb[ai])
            target = JO & Pa
            allowed = []
            for L in LofA[ai]:
                JL = lorbs[L][1]
                ok = any(JO & G.conjS(T[g][k], JL) == target for k in Aorb[ai])
                v = m.NewBoolVar(f'y{o}_{ka}_{L}')
                y[o, ka, L] = v
                if not ok:
                    m.Add(v == 0)
            m.AddExactlyOne(y[o, ka, L] for L in LofA[ai])
    for o, (bi, JO) in enumerate(porbs):
        for ka, (ai, g, c) in enumerate(Apts):
            for h in JO:
                kb = Aidx[(ai, act_coset(h, c))]
                if kb > ka:
                    for L in LofA[ai]:
                        m.Add(y[o, ka, L] == y[o, kb, L])
    z = {}
    for L, (ai, JL) in enumerate(lorbs):
        for km, (bi, g, c) in enumerate(Bln):
            Pm = G.conjS(g, Borb[bi])
            target = JL & Pm
            for o in OofB[bi]:
                JO = porbs[o][1]
                ok = any(JL & G.conjS(T[g][k], JO) == target for k in Borb[bi])
                v = m.NewBoolVar(f'z{L}_{km}_{o}')
                z[L, km, o] = v
                if not ok:
                    m.Add(v == 0)
            m.AddExactlyOne(z[L, km, o] for o in OofB[bi])
    for L, (ai, JL) in enumerate(lorbs):
        for km, (bi, g, c) in enumerate(Bln):
            for h in JL:
                kb = Bidx[(bi, act_coset(h, c))]
                if kb > km:
                    for o in OofB[bi]:
                        m.Add(z[L, km, o] == z[L, kb, o])
    d, e = {}, {}
    for o, (bi, JO) in enumerate(porbs):
        for L, (ai, JL) in enumerate(lorbs):
            d[o, L] = m.NewIntVar(0, n, f'd{o}_{L}')
            m.Add(d[o, L] == sum(y[o, ka, L] for ka, (aj, g, c) in enumerate(Apts) if aj == ai))
            e[L, o] = m.NewIntVar(0, n, f'e{L}_{o}')
            m.Add(e[L, o] == sum(z[L, km, o] for km, (bj, g, c) in enumerate(Bln) if bj == bi))
            m.Add(sizeO[o] * d[o, L] == sizeL[L] * e[L, o])
    prod = {}
    def P(a, b):
        if (a, b) not in prod:
            v = m.NewIntVar(0, n * n, f'p{len(prod)}')
            m.AddMultiplicationEquality(v, [d[a], e[b]])
            prod[a, b] = v
        return prod[a, b]
    for o1, (b1, J1) in enumerate(porbs):
        for o2, (b2, J2) in enumerate(porbs):
            onm = len(Borb[b1]) // len(J2) if b1 == b2 else 0
            rhs = sizeO[o2] - onm + n * (o1 == o2)
            m.Add(sum(P((o1, L), (L, o2)) for L in range(len(lorbs))) == rhs)
    prod2 = {}
    def P2(a, b):
        if (a, b) not in prod2:
            v = m.NewIntVar(0, n * n, f'q{len(prod2)}')
            m.AddMultiplicationEquality(v, [e[a], d[b]])
            prod2[a, b] = v
        return prod2[a, b]
    for L1, (a1, J1) in enumerate(lorbs):
        for L2, (a2, J2) in enumerate(lorbs):
            onm = len(Aorb[a1]) // len(J2) if a1 == a2 else 0
            rhs = sizeL[L2] - onm + n * (L1 == L2)
            m.Add(sum(P2((L1, o), (o, L2)) for o in range(len(porbs))) == rhs)
    if extra:
        extra(m, y, z, d, e)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = tl
    s.parameters.num_workers = workers
    st = s.Solve(m)
    res = s.StatusName(st)
    sol = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol = ({k: s.Value(v) for k, v in d.items()}, {k: s.Value(v) for k, v in e.items()})
    return res, sol, s.WallTime()
