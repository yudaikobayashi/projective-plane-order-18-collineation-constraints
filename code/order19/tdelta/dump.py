exec(open('pgl16.py').read().split("def search")[0])
PGLs=set(PGL)
els=[g for g in GAM if ider(g)]
invs={g:tuple(sorted(range(17),key=lambda u:g[u])) for g in GAM}
seen=set();reps=[]
for d in els:
    if d in seen: continue
    reps.append(els.index(d))
    for h in GAM: seen.add(compose(compose(h,d),invs[h]))
with open('der.txt','w') as f:
    f.write(f"{len(els)} {len(reps)}\n"+" ".join(map(str,reps))+"\n")
    for g in els: f.write(" ".join(map(str,g))+" "+str(int(g in PGLs))+"\n")
print(len(els),reps,[int(els[r] in PGLs) for r in reps])
