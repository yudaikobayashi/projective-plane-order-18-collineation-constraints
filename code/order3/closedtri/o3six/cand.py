import sys, itertools, pickle
sys.path.insert(0, r"C:/Users/yudai/Documents/plane11-work/code18/theory"); import _prio; _prio.below_normal()
L = pickle.load(open("reps.pkl", "rb"))[0]; g = 6
T, P3, covers = pickle.load(open("plex.pkl", "rb"))
# autoparatopisms of L: (conj, rowperm, colperm, symperm) mapping L to L
trip = {(i, j, L[i][j]) for i in range(g) for j in range(g)}
auts = []
for perm in itertools.permutations(range(3)):
    for rp in itertools.permutations(range(g)):
        for cp in itertools.permutations(range(g)):
            # symbol map forced by row 0... compute: need f with (rp[a],cp[b],f[c]) in trip after conj
            f = {}; ok = True
            for (i, j, s) in trip:
                t = (i, j, s); t = (t[perm[0]], t[perm[1]], t[perm[2]])
                a, b, c = rp[t[0]], cp[t[1]], t[2]
                tgt = L[a][b]
                if f.setdefault(c, tgt) != tgt: ok = False; break
            if ok and len(set(f.values())) == g: auts.append((perm, rp, cp, f))
print("autoparatopisms", len(auts))
def act_cell(a, i, j):
    perm, rp, cp, f = a
    t = (i, j, L[i][j]); t = (t[perm[0]], t[perm[1]], t[perm[2]])
    return rp[t[0]], cp[t[1]]
cellT = [frozenset((i, p[i]) for i in range(g)) for p in T]
idxT = {c: k for k, c in enumerate(cellT)}
def act_cover(a, cv):
    new = [0]*len(T)
    for k, mlt in enumerate(cv):
        if mlt: new[idxT[frozenset(act_cell(a, i, j) for (i, j) in cellT[k])]] += mlt
    return tuple(new)
orbs = []; seen = set()
for cv in covers:
    if cv in seen: continue
    orb = {act_cover(a, cv) for a in auts}
    seen |= orb; orbs.append(cv)
print("covers up to autoparatopy:", len(orbs), [sum(1 for x in c if x == 2) for c in orbs])
pickle.dump((auts, orbs), open("covorbs.pkl", "wb"))
