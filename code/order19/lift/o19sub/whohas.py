import json, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import classify
P = json.load(open(os.path.join(HERE, '..', 'o19r4cut2', 'r5', 'plan.json')))
o = json.load(open(os.path.join(HERE, 'sub4.json')))
def key_of(i, rows):
    K = [list(map(int, r)) for r in P[i]['K'].split(',')]
    return classify.key(classify.canon([K[r] for r in rows]))
if __name__ == '__main__':
    for spec in sys.argv[1:]:
        i, rows = spec.split(':'); rows = [int(x) for x in rows.split(',')]
        k = key_of(int(i), rows); print(spec, o.get(k), k)
