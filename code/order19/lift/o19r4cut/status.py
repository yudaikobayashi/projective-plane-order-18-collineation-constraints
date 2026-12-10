"""status of the runs: Python 3-row filter (tri_done_w*.txt, 2nd implementation) and C runs (ctri_* kept, call_* all)."""
import glob
py = [l.split() for f in glob.glob('tri_done_w*.txt') for l in open(f)]
print('python tri_run: cubes done', len(py), '/ 20127, pairings with >=3 feasible 4-col pairs:', sum(int(x[2]) for x in py))
c = [l.split() for f in glob.glob('ctri_*.txt') for l in open(f)]
print('C kept cubes:', len(c), '/ 28728, R2-dead', sum(1 for x in c if x[1] == '0'), 'survivors', sum(int(x[2]) for x in c))
a = [l.split() for f in glob.glob('call_*.txt') for l in open(f)]
rows = [x for x in a if x[0] != 'POS']; pos = [x for x in a if x[0] == 'POS']
from collections import Counter
print('C all cubes:', len(rows), '/ 56448, R2-dead', sum(1 for x in rows if x[1] == '0'), 'survivors', sum(int(x[2]) for x in rows),
      'pairings', sum(int(x[1]) for x in rows), 'feasible-u histogram', dict(Counter(int(x[3]) for x in pos)))
