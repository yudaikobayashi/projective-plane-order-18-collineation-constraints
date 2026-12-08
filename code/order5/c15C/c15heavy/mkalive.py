# alive_<k>.json from s4_<k>.jsonl: B passes stage-4 screen on both sides (det != 0, H4, 9|i, c2 <= 195, Delta3 norm ok).
# singular A (det = 0) are listed separately in sing_<k>.json (need the o5det0 signed-clique test).
import sys, json
for k in map(int,sys.argv[1:]):
    R=[json.loads(l) for l in open(f's4_{k}.jsonl')]
    ok=lambda s: s['det']!=0 and s['H4'] and s['i9'] and s['c2']<=195 and s['D3norm_fail']==[]
    al=[r['i'] for r in R if ok(r['t']) and ok(r['d'])]
    sg=[r['i'] for r in R if r['t']['det']==0 or r['d']['det']==0]
    json.dump(al,open(f'alive_{k}.json','w')); json.dump(sg,open(f'sing_{k}.json','w'))
    print(k,'n',len(R),'alive',len(al),'singular',len(sg))
