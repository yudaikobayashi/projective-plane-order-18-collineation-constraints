"""Independent enumeration of the per-word agreement profiles (o5rcheck).
For a word E: the 4 free orbits X on a line of E have B_XE = 2,2,1,1 and each row of B is {2,2,1,1}.
Contribution of X to delta(E,E') = B_XE * B_XE'.  X with B_XE=2 contributes {4,2,2}, X with B_XE=1 contributes {2,2,1}
to three DISTINCT partners E'.  delta(E,E') = sum of contributions landing at E' and must be <= 5 (a = 5 - delta >= 0).
strict: contributions of the same X go to distinct partners (true structure); relaxed: any grouping (o5r merges()).
Profile = tuple c[k] = #{E' != E : a(E,E') = k}, k = 0..5, for NP partners."""
import itertools

ITEMS = [('X1', 4), ('X1', 2), ('X1', 2), ('X2', 4), ('X2', 2), ('X2', 2),
         ('X3', 2), ('X3', 2), ('X3', 1), ('X4', 2), ('X4', 2), ('X4', 1)]


def groupings(strict):
    """set of sorted tuples of group sums over all set partitions of ITEMS with sums <= 5 (and strict condition)."""
    res = set()
    groups = []  # list of (sum, set of X labels)

    def rec(i):
        if i == len(ITEMS):
            res.add(tuple(sorted(s for s, _ in groups)))
            return
        lab, v = ITEMS[i]
        for g in range(len(groups)):
            s, labs = groups[g]
            if s + v <= 5 and (not strict or lab not in labs):
                groups[g] = (s + v, labs | {lab})
                rec(i + 1)
                groups[g] = (s, labs)
        groups.append((v, frozenset([lab])))
        rec(i + 1)
        groups.pop()
    rec(0)
    return res


def profiles(npart, strict):
    out = set()
    for g in groupings(strict):
        if len(g) > npart:
            continue
        c = [0] * 6
        for d in g:
            c[5 - d] += 1
        c[5] += npart - len(g)
        out.add(tuple(c))
    return out


if __name__ == '__main__':
    for strict in (False, True):
        g = groupings(strict)
        print('strict' if strict else 'relaxed', 'groupings', len(g))
        for np_ in (15, 26):
            print('  partners', np_, 'profiles', len(profiles(np_, strict)))
    rel = groupings(False); st = groupings(True)
    print('relaxed-only groupings:', sorted(rel - st))
    for g in sorted(rel):
        print(g, 'sum', sum(g))
