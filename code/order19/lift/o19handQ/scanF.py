"""How often the forcing lemma applies: a [4,3] row A and another row with a 3 (resp. 2) in A's 4-column; and chi-constraint graph contradictions."""
import sys, os, itertools, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from scanX import load, typ, FILES
for tag, f in FILES.items():
    Ks = load(f); c3 = c2 = 0
    for K in Ks:
        h3 = h2 = False
        for M in (K, [list(x) for x in zip(*K)]):
            for A in range(17):
                if typ(M[A]) != (4, 3): continue
                j = M[A].index(4)
                if any(M[r][j] == 3 for r in range(17) if r != A): h3 = True
                if any(M[r][j] == 2 for r in range(17) if r != A): h2 = True
        c3 += h3; c2 += h2
    print(tag, len(Ks), 'with 3 in a 4-column', c3, 'with 2 in a 4-column', c2)
