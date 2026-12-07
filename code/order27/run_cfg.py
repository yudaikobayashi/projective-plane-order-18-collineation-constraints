"""Build the configurations (iv), (viii'), H2 for |P|=27 and test orbit-matrix feasibility.
Usage: run_cfg.py <cfg> [timelimit]   cfg in iv, viii, H2
"""
import sys, itertools
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from screen import G as SG
from orbmat import Grp, build_orbits, model

N_ORD = 18


def grp(name):
    g = SG(name)
    return g, Grp(g.T, g.e, g.inv)


def fixA(G, Orb, g):
    # number of fixed points of g on union of P/H
    tot = 0
    for H in Orb:
        for (r, c) in G.cosets(H):
            if frozenset(G.T[g][x] for x in c) == c:
                tot += 1
    return tot


def run(name, Aorb, Borb, SP, tl, tag):
    sg, G = grp(name)
    e = G.e
    def fx(i, g):
        if g == e:
            return N_ORD
        return 3 if g in SP else 0
    pch = build_orbits(G, Borb, fx, N_ORD)
    lch = build_orbits(G, Aorb, fx, N_ORD)
    out = []
    for porbs in pch:
        for lorbs in lch:
            res, sol, t = model(G, Aorb, Borb, porbs, lorbs, N_ORD, tl=tl)
            print(tag, name, 'porbs', [(i, len(J)) for i, J in porbs], 'lorbs', [(i, len(J)) for i, J in lorbs],
                  res, round(t, 1), flush=True)
            out.append(res)
    return out


def subs9K(sg, K):
    return [S for S in sg.subs if len(S) == 9 and K <= S]


def cfg_iv(tl):
    for name in ['C3^3', 'C9xC3', 'Heis+', 'M27']:
        sg, G = grp(name)
        seenK = set()
        for zc in sg.center:
            if sg.order[zc] != 3:
                continue
            K = frozenset([sg.e, zc, sg.T[zc][zc]])
            if K in seenK or (name == 'C3^3' and seenK):
                continue
            seenK.add(K)
            # P/K elementary abelian: every g^3 in K and P/K abelian
            if any(sg.T[sg.T[g][g]][g] not in K for g in range(sg.n)):
                continue
            nines = subs9K(sg, K)
            if len(nines) != 4:
                continue
            done_E1 = False
            for E1 in nines:
                if any(sg.order[g] != 3 for g in E1 if g not in K and g != sg.e):
                    continue
                if done_E1 and name in ('C3^3', 'Heis+'):
                    continue  # Aut(P) is transitive on the choices (C3^3: all; Heis+: GL(2,3))
                done_E1 = True
                for F in nines:
                    if F == E1:
                        continue
                    if name in ('C3^3', 'Heis+') and F != [x for x in nines if x != E1][0]:
                        continue  # stabilizer of E1 in GL(2,3) is transitive on the other 3
                    Aorb = [E1, F, F, K]
                    SP = [g for g in E1 if g not in K]
                    # sanity: types
                    for g in range(sg.n):
                        if g == sg.e or g in K:
                            continue
                        fa = fixA(G, Aorb, g)
                        assert fa in (0, 3, 6), fa
                        assert (fa == 3) == (g in SP)
                    run(name, Aorb, Aorb, set(SP), tl, f'iv K={sorted(K)} E1={sorted(E1)} F={sorted(F)}')


if __name__ == '__main__':
    cfg = sys.argv[1]
    tl = float(sys.argv[2]) if len(sys.argv) > 2 else 300
    if cfg == "iv": cfg_iv(tl)


def cfg_viii(tl):
    name = 'Heis+'
    sg, G = grp(name)
    K = frozenset(sg.center)
    P = frozenset(range(sg.n))
    nines = subs9K(sg, K)
    E1, E2, E3, E4 = nines  # GL(2,3) is 2-transitive on the 4 maximal subgroups
    SP = set(g for E in (E1, E2) for g in E if g not in K)
    A3 = [P, P, P, E3, E4, K]
    A0 = [E1, E2, E3, E3, E4, E4]
    for g in range(sg.n):
        if g == sg.e or g in K:
            continue
        for Orb in (A3, A0):
            fa = fixA(G, Orb, g)
            assert (fa == 3) == (g in SP) and fa in (0, 3, 6), (g, fa)
    run(name, A3, A0, SP, tl, 'viii A=alpha3 B=alpha0')
    run(name, A3, A3, SP, tl, 'viii A=alpha3 B=alpha3')


def cfg_H2(tl):
    name = 'Heis+'
    sg, G = grp(name)
    Z = frozenset(sg.center)
    threes = [S for S in sg.subs if len(S) == 3 and S != Z]
    T1 = threes[0]
    cl1 = {G.conjS(x, T1) for x in range(sg.n)}
    T2 = [S for S in threes if S not in cl1][0]
    cl2 = {G.conjS(x, T2) for x in range(sg.n)}
    SP = set(g for S in cl1 | cl2 for g in S if g != sg.e)
    A = [T1, T2]
    for g in range(sg.n):
        if g == sg.e:
            continue
        fa = fixA(G, A, g)
        assert (fa == 3) == (g in SP) and fa in (0, 3), (g, fa)
    for S1 in cl1:
        for S2 in cl2:
            run(name, A, [S1, S2], SP, tl, f'H2 S1={sorted(S1)} S2={sorted(S2)}')
            break
        break


if __name__ == '__main__' and sys.argv[1] in ('viii', 'H2'):
    {'viii': cfg_viii, 'H2': cfg_H2}[sys.argv[1]](float(sys.argv[2]) if len(sys.argv) > 2 else 300)
