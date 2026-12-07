exec(open('pgl16.py').read().split("def search")[0])
invs={g:tuple(sorted(range(17),key=lambda u:g[u])) for g in PGL}
seen=set();reps=[]
for d in PGL:
    if d in seen: continue
    reps.append(PGL.index(d))
    for h in PGL: seen.add(compose(compose(h,d),invs[h]))
with open('pgl.txt','w') as f:
    f.write(f"{len(PGL)} {len(reps)}\n"+" ".join(map(str,reps))+"\n")
    for g in PGL: f.write(" ".join(map(str,g))+"\n")
print(len(reps))
