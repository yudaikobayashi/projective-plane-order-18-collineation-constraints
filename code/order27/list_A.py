exec(open('case2_c33.py').read().split("kills = Counter()")[0])
c = Counter()
for a in good:
    fa = fvec(a)
    c[(tuple(sorted(otypes[i][1] for i in a)), tuple(sorted(Counter(fa).items())))] += 1
for k, v in sorted(c.items()): print(v, k)
