"""Structural (column-free) enumerator for Q on one survivor: r1 = (U3 c1, U3p c2, P pairs D, UE), r2 = (V3 c3, V3p c4, Q pairs D, VE).
E-part: 6 tuples (a,b,u,v), (a,b) from the pairing. Reports where each survivor dies."""
import json, itertools, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import _prio; _prio.below_normal()
p = 19; Zs = frozenset(range(1, p))
D = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'surv42.json')))
def dif(S): return [(a - b) % p for a in S for b in S if a != b]
def cross(X, Y): return [(y - x) % p for x in X for y in Y]   # y - x, x in first row, y in second
def rows_for(big_fixed, other3_rule):
    pass
def r_cands(T_fix4, T_fix3, single_fix, Tc3_other, mode):
    """generic: not used"""
def enum_row(Xcol, Ycol, extra_ok):
    pass
def pairs3(labels, classes):
    """partitions of a 6-subset? -> all ways to pick 3 disjoint pairs from labels with differences covering the 3 +- classes exactly"""
    out = []
    cl = sorted(classes)
    def rec(i, used, acc):
        if i == 3: out.append(tuple(acc)); return
        c = cl[i]
        for x in labels:
            for y in ((x + c) % p,):
                if y in labels and x not in used and y not in used:
                    rec(i + 1, used | {x, y}, acc + [frozenset((x, y))])
    rec(0, frozenset(), [])
    return out
def pm(d): d %= p; return min(d, p - d)
def analyse(u, verbose=False):
    A4 = frozenset(u['A']['14']); A3 = frozenset(u['A']['12']); B4 = frozenset(u['B']['15']); B3 = frozenset(u['B']['13'])
    a2 = [a for j, a, b in u['spec'] if j == 15][0]; b3 = [b for j, a, b in u['spec'] if j == 14][0]
    PAIRS = [tuple(x) for x in u['pairs']]
    allc = set(range(1, 10))
    def classes(S): return set(pm(d) for d in dif(S))
    # r1 candidates
    R1 = []
    for t in range(p):
        for s in (1, -1):
            U3p = frozenset((s * x + t) % p for x in B3)
            if 0 in U3p or U3p & (B4 | {a2}): continue
            for U3 in itertools.combinations(sorted(Zs - A3 - U3p), 3):
                U3 = frozenset(U3)
                d1 = dif(U3) + dif(U3p)
                if len(set(d1)) < 12: continue
                xa = cross(A3, U3) + cross([a2], U3p)
                if len(set(xa)) < 12 or 0 in xa: continue
                xb = cross(B4, U3p)
                if len(set(xb)) < 12 or 0 in xb: continue
                rest = Zs - U3 - U3p
                miss = allc - set(pm(d) for d in d1)
                for P in pairs3(rest, miss):
                    UE = rest - P[0] - P[1] - P[2]
                    R1.append((U3, U3p, P, UE, frozenset(Zs - set(xa)), frozenset(Zs - set(xb))))
    R2 = []
    for t in range(p):
        for s in (1, -1):
            V3 = frozenset((s * x + t) % p for x in A3)
            if 0 in V3 or V3 & (A4 | {b3}): continue
            for V3p in itertools.combinations(sorted(Zs - B3 - V3), 3):
                V3p = frozenset(V3p)
                d1 = dif(V3) + dif(V3p)
                if len(set(d1)) < 12: continue
                xb = cross(B3, V3p) + cross([b3], V3)
                if len(set(xb)) < 12 or 0 in xb: continue
                xa = cross(A4, V3)
                if len(set(xa)) < 12 or 0 in xa: continue
                rest = Zs - V3 - V3p
                miss = allc - set(pm(d) for d in d1)
                for Q in pairs3(rest, miss):
                    VE = rest - Q[0] - Q[1] - Q[2]
                    R2.append((V3, V3p, Q, VE, frozenset(Zs - set(xa)), frozenset(Zs - set(xb))))
    return A4, A3, B4, B3, a2, b3, PAIRS, R1, R2
def Emat(PAIRS, UE, VE, MA1, MB1, MA2, MB2, M12):
    """exists 6 distinct pairs (a,b) from PAIRS, bijections u in UE, v in VE: u-a in MA1, u-b in MB1, v-a in MA2, v-b in MB2, v-u in M12, each set exactly once"""
    UE = sorted(UE); found = []
    def rec(i, usedP, usedV, m1, m2, m3, m4, m5):
        if i == 6: return True
        uu = UE[i]
        for k, (a, b) in enumerate(PAIRS):
            if usedP >> k & 1: continue
            x1 = (uu - a) % p; x2 = (uu - b) % p
            if x1 not in MA1 or x1 in m1 or x2 not in MB1 or x2 in m2: continue
            for v in VE:
                if v in usedV: continue
                y1 = (v - a) % p; y2 = (v - b) % p; y3 = (v - uu) % p
                if y1 in MA2 and y1 not in m3 and y2 in MB2 and y2 not in m4 and y3 in M12 and y3 not in m5:
                    if rec(i + 1, usedP | 1 << k, usedV | {v}, m1 | {x1}, m2 | {x2}, m3 | {y1}, m4 | {y2}, m5 | {y3}): return True
        return False
    return rec(0, 0, frozenset(), frozenset(), frozenset(), frozenset(), frozenset(), frozenset())
def Eone(PAIRS, UE, MA, MB):
    """star-like single-row E check: 6 distinct pairs, bijection UE: u-a in MA, u-b in MB exactly"""
    UE = sorted(UE)
    def rec(i, usedP, m1, m2):
        if i == 6: return True
        for k, (a, b) in enumerate(PAIRS):
            if usedP >> k & 1: continue
            x1 = (UE[i] - a) % p; x2 = (UE[i] - b) % p
            if x1 in MA and x1 not in m1 and x2 in MB and x2 not in m2:
                if rec(i + 1, usedP | 1 << k, m1 | {x1}, m2 | {x2}): return True
        return False
    return rec(0, 0, frozenset(), frozenset())
if __name__ == '__main__':
    idx = [int(x) for x in sys.argv[1].split(',')] if len(sys.argv) > 1 else range(len(D['units']))
    out = []
    for i in idx:
        u = D['units'][i]
        A4, A3, B4, B3, a2, b3, PAIRS, R1, R2 = analyse(u)
        R1s = [r for r in R1 if Eone(PAIRS, r[3], r[4], r[5])]
        R2s = [r for r in R2 if Eone([(a, b) for a, b in PAIRS], r[3], r[4], r[5])]
        nD = nE = nDisj = 0; sols = []
        for r1 in R1s:
            for r2 in R2s:
                # D columns: match P_j with Q_k
                ok_any = False
                for perm in itertools.permutations(range(3)):
                    dd = []; bad = False
                    for j in range(3):
                        P, Q = r1[2][j], r2[2][perm[j]]
                        if P & Q: bad = True; break
                        dd += cross(P, Q)
                    if bad or len(set(dd)) < 12: continue
                    nD += 1
                    M12 = Zs - set(dd)
                    if Emat(PAIRS, r1[3], r2[3], r1[4], r1[5], r2[4], r2[5], M12):
                        sols.append((r1, r2, perm))
                    else: nE += 1
        rec = dict(i=i, R1=len(R1), R1s=len(R1s), R2=len(R2), R2s=len(R2s), Dok=nD, Efail=nE, sol=len(sols))
        print(json.dumps(rec), flush=True); out.append(rec)
