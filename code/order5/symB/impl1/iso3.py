# dedupe inside invariant groups by explicit structured isomorphisms:
# rows (i,g)->(pi i, a(g)+d_i), cols (j,h)->(rho j, a(h)+c_j), a in Aut(Gamma). Unmatched members become new reps (conservative).
import sys,json,time,itertools; import numpy as np; from lib import group; from filt import build
nm=sys.argv[1]; t0=time.time()
ADD,AUT,GEN,chi=group(nm); W=np.load(f'W_{nm}.npy'); GR=json.load(open(f'G_{nm}.json'))
def blocks(trip): return [[tuple(int(x) for x in W[a][j*9:(j+1)*9]) for j in range(3)] for a in trip]
def img(v,a,s):  # T(v)[a(x)+s] = v[x]
    out=[0]*9
    for x in range(9): out[ADD[a[x]][s]]=v[x]
    return tuple(out)
cache={}
def shifts(v,a_i,target):
    k=(v,a_i,target)
    if k not in cache: cache[k]=frozenset(s for s in range(9) if img(v,AUT[a_i],s)==target)
    return cache[k]
NEG=[list(ADD[x]).index(0) for x in range(9)]
def sub(x,y): return ADD[x][NEG[y]]
def is_iso(M,R):
    for ai in range(len(AUT)):
        for pi in itertools.permutations(range(3)):
            for rho in itertools.permutations(range(3)):
                S=[[shifts(M[i][j],ai,R[pi[i]][rho[j]]) for j in range(3)] for i in range(3)]
                if any(not S[i][j] for i in range(3) for j in range(3)): continue
                # d_0 = 0 wlog (global translation), c_j in S[0][j]; d_i = c_j - s_ij must be common
                for c in itertools.product(*[sorted(S[0][j]) for j in range(3)]):
                    ok=True
                    for i in (1,2):
                        D=None
                        for j in range(3):
                            dset={sub(c[j],s) for s in S[i][j]}
                            D=dset if D is None else D&dset
                            if not D: ok=False;break
                        if not ok: break
                    if ok: return True
    return False
classes=[]
for grp in GR:
    reps=[]
    for o in grp:
        M=blocks(o['trip'])
        if not any(is_iso(M,R) for R,_ in reps):
            reps.append((M,o)); o['B']=build(W,ADD,o['trip']).tolist()
    classes+=[o for _,o in reps]
    print('group',(grp[0]['rt'],grp[0]['rd']),len(grp),'->',len(reps),round(time.time()-t0,1),flush=True)
json.dump(classes,open(f'C_{nm}.json','w')); print('classes',len(classes))
