"""progress of all o19r4cut2 runs: python -I status.py"""
import os, json, glob
H = os.path.dirname(os.path.abspath(__file__))
def first(pat):
    n = p = s = u = 0
    for f in glob.glob(os.path.join(H, pat)):
        for l in open(f):
            w = l.split(); n += 1; p += int(w[1]); s += int(w[2]); u += int(w[3])
    return n, p, s, u
def p2(f):
    if not os.path.exists(f): return None
    L = []
    for l in open(f):
        try: L.append(json.loads(l))
        except ValueError: pass   # line being written
    return len(L), sum(1 for d in L if d['dead'])
print('r4#2 first pass (cubes, pairings, survive, unknown):', first('runs/r42_w*.txt'), ' pass2 C (done, dead):', p2(os.path.join(H, 'pass2_r42.jsonl')), ' SAT:', p2(os.path.join(H, 'survsat_r42.jsonl')))
print('r4#3 first pass:', first('runs/r43_w*.txt'), ' pass2 C:', p2(os.path.join(H, 'pass2_r43.jsonl')), ' SAT:', p2(os.path.join(H, 'survsat_r43.jsonl')))
P = json.load(open(os.path.join(H, 'r5', 'plan.json')))
qd = [l.split()[0] for l in open(os.path.join(H, 'r5', 'queue_done.txt'))] if os.path.exists(os.path.join(H, 'r5', 'queue_done.txt')) else []
for i in sorted(set(int(os.path.basename(f)[1:].split('_')[0]) for f in glob.glob(os.path.join(H, 'r5', 'runs', 'c*_w*.txt')))):
    print(f'r5 class {i} (A={P[i]["A"]} B={P[i]["B"]} side={P[i]["side"]}): first pass', first(f'r5/runs/c{i}_w*.txt'), '/', P[i]['cubes'], 'complete' if str(i) in qd or i == 13 else '', ' pass2 C:', p2(os.path.join(H, 'r5', f'pass2_c{i}.jsonl')), ' SAT:', p2(os.path.join(H, 'r5', f'survsat_c{i}.jsonl')))
