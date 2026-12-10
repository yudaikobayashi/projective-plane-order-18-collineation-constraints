"""positive control for the column-pure clauses: PG(2,16)/C17 true lift must satisfy them (direct + CNF with plant)."""
import sys, os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
for d in ('../o19fullSAT', '../o19Ksat', '..'):
    sys.path.insert(0, os.path.join(HERE, d))
sys.path.insert(0, HERE); import run
from gen2 import read_Ks, build
from cube import CAD
R = os.path.join(HERE, '..', '..')
K = read_Ks(os.path.join(R, 'agents/o19lift/pgK_16.txt'))[0]
S = json.load(open(os.path.join(R, 'agents/o19lift/pgS_16.txt')))
p = 17; m = 15
ok = all(sum(len(set(S[a][j]) & {(x + d) % p for x in S[a][j]}) for a in range(m)) == 1 for j in range(m) for d in range(1, p))
print('direct column-pure on true lift:', ok)
run.p = 17
for nfix in (16, 8):
    F, P, info = build(K, p, False, 0, plant=S, nfix=nfix)
    run.add_cpure(F, P, K)
    F.write('ctrl.cnf')
    r = subprocess.run([CAD, '-q', 'ctrl.cnf'], capture_output=True, text=True)
    print('plant x<=', nfix, 'cadical exit', r.returncode)
os.remove('ctrl.cnf')
