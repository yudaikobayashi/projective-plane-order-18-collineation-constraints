import sys
sys.path.insert(0, '../o19fullSAT'); sys.path.insert(0, '../o19Ksat'); sys.path.insert(0, '../gap')
from gen2 import read_Ks
from cubesb import stab_AB
K = read_Ks('../o19rK/K_r4_all.txt')[0]
H = stab_AB(K, 12, 13)  # non-identity elements fixing rows 12,13 and big cols
print(len(H)+1)
rest = set(tuple(g[2][c] for c in range(4)) for g in H) | {(0,1,2,3)}
print('restrictions to cols 0..3:', len(rest), 'all in {0..3}:', all(set(r)=={0,1,2,3} for r in rest))
print('row 12 ones:', [j for j in range(17) if K[12][j]==1], 'row 13 ones:', [j for j in range(17) if K[13][j]==1])
for g in H[:3]: print(g)
