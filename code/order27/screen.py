"""Screen configurations for a collineation group P of order 27 (plane of order 18).

Unified enumeration over the abstract group P (C27 included for information),
the case of the central element z (1: elation, 2: flag type, non-elation, no
central elation), and the P-sets A (18 points of l minus Q) and B (18 lines
through Q minus l).  Conditions used (all from the paper, Lemmas types,
typesdual, flagtab, n3bform Steps 1-3, noF2 (a)-(c)):
  * case 1: kernel on A and on B is K=<z>; type rules of Lemma typesdual;
    no (12,0),(0,12) (n3bform Step 1); order-9 lifts with f=13 excluded
    (ord9f13); Burnside on X; local count (eq:local) and its dual, with
    centre assignment of (6,0) elements (n3bform Step 2).
  * case 2: faithful on A and B; types of Lemma flagtab (no elations);
    order 9: all zero; Burnside on X and X*; local counts at a in A and m in
    B, with centre/axis assignments of types (c)/(d).
Output: surviving configurations, grouped.
"""
import itertools, sys
from collections import Counter, defaultdict

# ---------------- groups ----------------
def make_group(name):
    if name == 'C27':
        els = [(a,) for a in range(27)]
        mul = lambda x, y: ((x[0] + y[0]) % 27,)
    elif name == 'C9xC3':
        els = [(a, b) for a in range(9) for b in range(3)]
        mul = lambda x, y: ((x[0] + y[0]) % 9, (x[1] + y[1]) % 3)
    elif name == 'C3^3':
        els = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
        mul = lambda x, y: tuple((x[i] + y[i]) % 3 for i in range(3))
    elif name == 'Heis+':
        els = [(a, b, c) for a in range(3) for b in range(3) for c in range(3)]
        mul = lambda x, y: ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3, (x[2] + y[2] + x[0] * y[1]) % 3)
    elif name == 'M27':  # 3^{1+2}_-: Z9 x| Z3, b acts by a -> 4a
        els = [(a, b) for a in range(9) for b in range(3)]
        mul = lambda x, y: ((x[0] + pow(4, x[1], 9) * y[0]) % 9, (x[1] + y[1]) % 3)
    idx = {e: i for i, e in enumerate(els)}
    n = len(els)
    T = [[idx[mul(els[i], els[j])] for j in range(n)] for i in range(n)]
    e = [i for i in range(n) if all(T[i][j] == j for j in range(n))][0]
    inv = [[j for j in range(n) if T[i][j] == e][0] for i in range(n)]
    return n, T, e, inv

class G:
    def __init__(self, name):
        self.name = name
        self.n, self.T, self.e, self.inv = make_group(name)
        n, T = self.n, self.T
        self.order = []
        for g in range(n):
            k, x = 1, g
            while x != self.e:
                x = T[x][g]; k += 1
            self.order.append(k)
        self.center = [g for g in range(n) if all(T[g][h] == T[h][g] for h in range(n))]
        self.conj = lambda x, g: T[T[x][g]][self.inv[x]]  # x g x^-1
        # subgroups
        subs = set()
        def closure(gens):
            S = {self.e}
            frontier = list(gens)
            S |= set(gens)
            changed = True
            while changed:
                changed = False
                for a in list(S):
                    for b in list(S):
                        c = T[a][b]
                        if c not in S:
                            S.add(c); changed = True
            return frozenset(S)
        for a in range(n):
            for b in range(a, n):
                subs.add(closure([a, b]))
        subs2 = set(subs)
        for S in subs:
            for c in range(n):
                subs2.add(closure(list(S) + [c]))
        self.subs = sorted(subs2, key=lambda s: (len(s), sorted(s)))
        # conjugacy classes of subgroups
        self.sclass = []
        seen = set()
        for S in self.subs:
            if S in seen: continue
            cl = set()
            for x in range(n):
                cl.add(frozenset(self.conj(x, s) for s in S))
            seen |= cl
            self.sclass.append(sorted(cl, key=sorted))

    def fix_on_coset_space(self, H):
        """vector: number of fixed points of each g on G/H"""
        n = self.n
        v = [0] * n
        for g in range(n):
            c = 0
            for x in range(n):
                if self.conj(self.inv[x], g) in H:
                    c += 1
            v[g] = c // len(H)
        return v

# ---------------- P-set enumeration ----------------
def psets(Gr, K, allowed, size=18):
    """Enumerate multisets of transitive P-sets G/H (|G:H| in 1,3,9) of total
    size 18, with K <= every H (K=None: no condition), kernel exactly K
    (or trivial), and fixed point numbers in allowed[g] (set) for each g."""
    n = Gr.n
    types = []
    for cl in Gr.sclass:
        H = cl[0]
        ind = n // len(H)
        if ind not in (1, 3, 9):
            continue
        if K is not None and not K <= H:
            continue
        types.append((cl, ind, Gr.fix_on_coset_space(H)))
    res = []
    maxf = [max(allowed[g]) for g in range(n)]
    def rec(i, rem, fv, chosen):
        if rem == 0:
            if all(fv[g] in allowed[g] for g in range(n)):
                # kernel check
                ker = [g for g in range(n) if fv[g] == size]
                if K is None:
                    if len(ker) != 1: return
                else:
                    if set(ker) != set(K): return
                res.append((tuple(chosen), tuple(fv)))
            return
        if i == len(types):
            return
        cl, ind, f = types[i]
        # choose count c of this type
        c = 0
        while c * ind <= rem:
            nf = [fv[g] + c * f[g] for g in range(n)]
            if all(nf[g] <= maxf[g] for g in range(n)):
                rec(i + 1, rem - c * ind, nf, chosen + [i] * c)
            else:
                break
            c += 1
    rec(0, size, [0] * n, [])
    return types, res

def points_of(Gr, types, chosen):
    """list of points (orbit index, coset rep) with stabilizers"""
    pts = []
    for oi, t in enumerate(chosen):
        cl, ind, f = types[t]
        H = cl[0]
        reps = []
        covered = set()
        for x in range(Gr.n):
            if x in covered: continue
            coset = frozenset(Gr.T[x][h] for h in H)
            covered |= coset
            stab = frozenset(Gr.conj(x, h) for h in H)
            reps.append((x, stab))
        for x, stab in reps:
            pts.append((oi, x, stab))
    return pts

def act(Gr, types, chosen, pts):
    """permutation action of each g on point indices"""
    n = Gr.n
    key = {}
    for i, (oi, x, stab) in enumerate(pts):
        H = types[chosen[oi]][0][0]
        coset = frozenset(Gr.T[x][h] for h in H)
        key[(oi, coset)] = i
    perm = []
    for g in range(n):
        p = []
        for (oi, x, stab) in pts:
            H = types[chosen[oi]][0][0]
            y = Gr.T[g][x]
            p.append(key[(oi, frozenset(Gr.T[y][h] for h in H))])
        perm.append(p)
    return perm

# ---------------- case logic ----------------
def gen_cyclic(Gr, g):
    S = [Gr.e]; x = g
    while x != Gr.e:
        S.append(x); x = Gr.T[x][g]
    return frozenset(S)

def bar_order(Gr, g, K):
    k, x = 1, g
    while x not in K:
        x = Gr.T[x][g]; k += 1
    return k

def assignments(Gr, units, pts, perm, fixvec_el):
    """units: list of subgroups U (each with element list els(U)); need a point
    c in pts fixed by all of N_P(U) and by the elements; equivariant.
    Returns list of dicts unit->point index."""
    if not units:
        return [dict()]
    n = Gr.n
    # classes of units under conjugation
    remaining = list(units)
    classes = []
    while remaining:
        U = remaining[0]
        orb = {}
        for x in range(n):
            V = frozenset(Gr.conj(x, u) for u in U)
            orb.setdefault(V, x)
        classes.append((U, orb))
        remaining = [V for V in remaining if V not in orb]
    choices = []
    for U, orb in classes:
        N = [x for x in range(n) if frozenset(Gr.conj(x, u) for u in U) == U]
        cand = [i for i in range(len(pts)) if all(perm[x][i] == i for x in N) and all(perm[u][i] == i for u in U)]
        opts = []
        for c in cand:
            d = {}
            for V, x in orb.items():
                d[V] = perm[x][c]
            opts.append(d)
        choices.append(opts)
    out = []
    for combo in itertools.product(*choices):
        d = {}
        for part in combo: d.update(part)
        out.append(d)
    return out

def local_ok(Gr, pts, perm, base_fl, special_units, special_val, assign):
    """for every point i: sum_{g in P_i} fl(g,i) divisible by |P_i|.
    base_fl[g]: lines through i fixed by g independent of centre (for g fixing i);
    special: elements of units fixing lines only if centre==i (value special_val[g])."""
    elt_unit = {}
    for U in special_units:
        for g in U:
            if special_val.get(g, 0):
                elt_unit[g] = U
    for i in range(len(pts)):
        stab = [g for g in range(Gr.n) if perm[g][i] == i]
        s = 0
        for g in stab:
            s += base_fl[g]
            if g in elt_unit and assign[elt_unit[g]] == i:
                s += special_val[g]
        if s % len(stab):
            return False
    return True

def run(name):
    Gr = G(name)
    n = Gr.n
    out = []
    centrals = [z for z in Gr.center if Gr.order[z] == 3]
    seenK = set()
    for z in centrals:
        K = gen_cyclic(Gr, z)
        # ---------- case 1 ----------
        if K not in seenK:
            seenK.add(K)
            allowed = []
            bo = [bar_order(Gr, g, K) for g in range(n)]
            for g in range(n):
                if g in K: allowed.append({18})
                elif bo[g] == 9: allowed.append({0})
                elif Gr.order[g] == 9: allowed.append({0, 6})
                else: allowed.append({0, 3, 6, 12})
            types, sets = psets(Gr, K, allowed)
            byfv = defaultdict(list)
            for ch, fv in sets: byfv[fv].append(ch)
            fvs = list(byfv)
            for fa in fvs:
                for fb in fvs:
                    ok = True; phi = 0; phis = 0
                    for g in range(n):
                        if g in K or bo[g] == 9: continue
                        a, b = fa[g], fb[g]
                        if (a == 3) != (b == 3): ok = False; break
                        if a != b:
                            if not (min(a, b) == 0 and max(a, b) == 6 and Gr.order[g] == 3): ok = False; break
                        if a == 3: phi += 9; phis += 9
                        if a == 0 and b == 6: phi += 6
                        if a == 6 and b == 0: phis += 6
                    if not ok: continue
                    if (324 + phi) % 27 or (324 + phis) % 27: continue
                    # local counts
                    for cha in byfv[fa]:
                        ptsA = points_of(Gr, types, cha); permA = act(Gr, types, cha, ptsA)
                        for chb in byfv[fb]:
                            ptsB = points_of(Gr, types, chb); permB = act(Gr, types, chb, ptsB)
                            # A side: base 3 for (3,3) elements; special (6,0) with centre
                            baseA = [18 if g == Gr.e else (3 if (g not in K and bo[g] == 3 and fa[g] == 3) else 0) for g in range(n)]
                            unitsA = set(); spA = {}
                            for g in range(n):
                                if g not in K and bo[g] == 3 and fa[g] == 6 and fb[g] == 0:
                                    unitsA.add(frozenset(gen_cyclic(Gr, g) | {Gr.T[k][x] for k in K for x in gen_cyclic(Gr, g)}))
                                    spA[g] = 6
                            unitsA = list(unitsA)
                            okA = any(local_ok(Gr, ptsA, permA, baseA, unitsA, spA, asg)
                                      for asg in assignments(Gr, unitsA, ptsA, permA, None))
                            if not okA: continue
                            unitsB = set(); spB = {}
                            for g in range(n):
                                if g not in K and bo[g] == 3 and fb[g] == 6 and fa[g] == 0:
                                    unitsB.add(frozenset(gen_cyclic(Gr, g) | {Gr.T[k][x] for k in K for x in gen_cyclic(Gr, g)}))
                                    spB[g] = 6
                            unitsB = list(unitsB)
                            okB = any(local_ok(Gr, ptsB, permB, baseA, unitsB, spB, asg)
                                      for asg in assignments(Gr, unitsB, ptsB, permB, None))
                            if not okB: continue
                            tc = Counter()
                            for g in range(n):
                                if g in K: continue
                                tc[(fa[g], fb[g], Gr.order[g], bo[g])] += 1
                            out.append(dict(case=1, group=name, z=z, A=cha, B=chb, types=tc,
                                            Xorb=(324 + phi) // 27, Xsorb=(324 + phis) // 27,
                                            tA=types))
        # ---------- case 2 ----------
        allowed = []
        for g in range(n):
            if g == Gr.e: allowed.append({18})
            elif Gr.order[g] == 9: allowed.append({0})
            elif g in K: allowed.append({0, 6, 12})
            else: allowed.append({0, 3, 6, 12})
        types, sets = psets(Gr, None, allowed)
        byfv = defaultdict(list)
        for ch, fv in sets: byfv[fv].append(ch)
        fvs = list(byfv)
        for fa in fvs:
            for fb in fvs:
                if fa[z] != fb[z]: continue
                ok = True; phi = 0; phis = 0
                for g in range(n):
                    if g == Gr.e or Gr.order[g] == 9: continue
                    a, b = fa[g], fb[g]
                    if (a == 3) != (b == 3): ok = False; break
                    if a and b and a != b: ok = False; break
                    if a == 3: phi += 9; phis += 9
                    elif a == 0 and b: phi += b
                    elif b == 0 and a: phis += a
                if not ok: continue
                if phi % 27 or phis % 27: continue
                for cha in byfv[fa]:
                    ptsA = points_of(Gr, types, cha); permA = act(Gr, types, cha, ptsA)
                    for chb in byfv[fb]:
                        ptsB = points_of(Gr, types, chb); permB = act(Gr, types, chb, ptsB)
                        base = [18 if g == Gr.e else (3 if fa[g] == 3 else 0) for g in range(n)]
                        unitsA = list({gen_cyclic(Gr, g) for g in range(n) if g != Gr.e and Gr.order[g] == 3 and fa[g] and not fb[g]})
                        spA = {g: fa[g] for g in range(n) if g != Gr.e and Gr.order[g] == 3 and fa[g] and not fb[g]}
                        if not any(local_ok(Gr, ptsA, permA, base, unitsA, spA, asg)
                                   for asg in assignments(Gr, unitsA, ptsA, permA, None)):
                            continue
                        unitsB = list({gen_cyclic(Gr, g) for g in range(n) if g != Gr.e and Gr.order[g] == 3 and fb[g] and not fa[g]})
                        spB = {g: fb[g] for g in range(n) if g != Gr.e and Gr.order[g] == 3 and fb[g] and not fa[g]}
                        if not any(local_ok(Gr, ptsB, permB, base, unitsB, spB, asg)
                                   for asg in assignments(Gr, unitsB, ptsB, permB, None)):
                            continue
                        tc = Counter()
                        for g in range(n):
                            if g == Gr.e: continue
                            tc[(fa[g], fb[g], Gr.order[g])] += 1
                        out.append(dict(case=2, group=name, z=z, A=cha, B=chb, types=tc,
                                        Xorb=(324 + phi) // 27, Xsorb=(324 + phis) // 27, tA=types))
    return Gr, out

def describe(Gr, types, ch):
    c = Counter(ch)
    parts = []
    for t, m in sorted(c.items()):
        cl, ind, f = types[t]
        H = cl[0]
        parts.append(f"{m}x[len{ind},|H|={len(H)},ncl={len(cl)},H={sorted(H)}]")
    return ' + '.join(parts)

if __name__ == '__main__':
    names = sys.argv[1:] or ['C3^3', 'C9xC3', 'Heis+', 'M27', 'C27']
    for name in names:
        Gr, out = run(name)
        print(f"== {name}: {len(out)} surviving (z,A,B) configurations")
        summ = Counter()
        for o in out:
            key = (o['case'], o['z'], tuple(sorted(o['types'].items())), o['Xorb'], o['Xsorb'])
            summ[key] += 1
        for key, m in sorted(summ.items()):
            print('  case', key[0], 'z', key[1], 'Xorb', key[3], key[4], 'count', m)
            print('     types (fA,fB,ord[,barord]):count', key[2])
        sys.stdout.flush()
