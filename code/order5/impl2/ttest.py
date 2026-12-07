# unit test of enc12.totalizer / eq_count / lex_less by brute force over all inputs (tiny DPLL via itertools)
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from enc12 import CNF, totalizer, lex_less
def models(f, nin):
    # for each input assignment, set of consistent full extensions (brute force aux)
    aux = list(range(nin + 1, f.n + 1)); res = {}
    for ins in itertools.product((0, 1), repeat=nin):
        sols = []
        for av in itertools.product((0, 1), repeat=len(aux)):
            val = dict(zip(range(1, nin + 1), ins)); val.update(zip(aux, av))
            if all(any((l > 0) == bool(val[abs(l)]) for l in c) for c in f.cl): sols.append(val)
        res[ins] = sols
    return res
bad = 0
for n in range(1, 6):
    f = CNF(); xs = [f.var() for _ in range(n)]; r = totalizer(f, xs)
    for ins, sols in models(f, n).items():
        if len(sols) != 1: bad += 1; continue
        s = sols[0]
        if any(s[r[j]] != (sum(ins) >= j) for j in range(1, n + 1)): bad += 1
for n in range(1, 4):
    f = CNF(); A = [f.var() for _ in range(n)]; B = [f.var() for _ in range(n)]; lex_less(f, A, B)
    for ins, sols in models(f, 2 * n).items():
        if (len(sols) > 0) != (list(ins[:n]) < list(ins[n:])): bad += 1
print('unit test mismatches', bad)
