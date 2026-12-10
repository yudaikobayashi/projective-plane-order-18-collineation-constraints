"""Stage 1 (cf.exe star filter) on the X' configuration of r6 class 13649. BelowNormal, 4 workers."""
import sys, os, subprocess
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import _prio; _prio.below_normal()
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o19sub')); import mkK
key = '3104|3020|2110|2110|2100|1431|1301|1101|1101|1031|1021|0111|0111|0111|0111|0101|0023'
Kstr = mkK.fakeK(mkK.rows_of(key)); print(Kstr)
cf = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'o19r4cut2', 'cf.exe')
W = 4
ps = [subprocess.Popen([cf, Kstr, '3', '1', 'cubes', f'runs/xp_w{w}.txt', str(W), str(w), 'rows=0,2']) for w in range(W)]
for p in ps: p.wait()
print('done')
