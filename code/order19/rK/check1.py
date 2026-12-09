"""Stage-1 validation: for every cls_R{R}_N{N}.txt compare exact orbit sum sum |PGL(R,3)|/|Stab| with the
independent character-sum count S_R(N) (fcount.py).  usage: python check1.py [files...]"""
import sys, glob, re
from fcount import S, pgl
files = sys.argv[1:] or sorted(glob.glob('cls_R*_N*.txt'))
bad = 0
for fn in files:
    R, N = map(int, re.findall(r'R(\d+)_N(\d+)', fn)[0])
    tot = 0; n = 0
    for l in open(fn):
        if l.startswith('#') or not l.strip(): continue
        st = int(l.split()[1]); assert pgl(R) % st == 0; tot += pgl(R) // st; n += 1
    ok = tot == S(R, N); bad += not ok
    print(fn, 'classes', n, 'orbitsum', tot, 'S', S(R, N), 'OK' if ok else 'MISMATCH')
print('ALL OK' if not bad else f'{bad} MISMATCH')
