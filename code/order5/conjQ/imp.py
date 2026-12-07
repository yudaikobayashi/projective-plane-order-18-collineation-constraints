# Independent check that (F3) implies the Q conditions c4<=2, c5>=14.
# Distribute the 12 contributions (triples (4,2,2),(4,2,2),(2,2,1),(2,2,1); members of a triple go to distinct partners)
# into partner-bins with sum <= 5; record (c0..c5) where c_k = #partners with a = 5 - delta = k.
trip = [(4,2,2),(4,2,2),(2,2,1),(2,2,1)]
items = [(v,t) for t,tr in enumerate(trip) for v in tr]
T = set()
def rec(i, bins):  # bins: list of (sum, set of triples)
    if i == len(items):
        c = [0]*6
        for s,_ in bins: c[5-s] += 1
        c[5] = 26 - len(bins); T.add(tuple(c)); return
    v,t = items[i]
    seen = set()
    for b,(s,ts) in enumerate(bins):
        if s+v <= 5 and t not in ts and (s,frozenset(ts)) not in seen:
            seen.add((s,frozenset(ts)))
            bins[b] = (s+v, ts|{t}); rec(i+1, bins); bins[b] = (s,ts)
    bins.append((v,{t})); rec(i+1, bins); bins.pop()
rec(0, [])
print(len(T), 'exact types; max c4 =', max(t[4] for t in T), ' min c5 =', min(t[5] for t in T))
print('sum delta', {sum((5-k)*t[k] for k in range(6)) for t in T})
