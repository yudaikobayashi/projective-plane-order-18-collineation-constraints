# collect the C DFS leaves (cq/run/leaves_*.txt), test OQ complete on both sides (Python oq.py = independent of the C solver),
# m3 <= 4 both sides, e condition, (Q1); dedup surviving classes with the exact 9x9 canonical form (c15K/canon9.py).
import sys, glob, pickle, numpy as np
sys.path.insert(0,'../c15K')
from oq import solve
from q1lib import q1
from l2lin import side_data
from lib import form_rank_disc, U9
from canon9 import canon9
from collections import Counter
TYc=[]; BBc=[]
lines=open('cq/tables.txt').read().split('\n'); n=int(lines[0])
for i in range(n):
    v=list(map(int,lines[1+i].split())); T=np.array(v[0:9]); O=np.array(v[9:18]); TYc.append(v[27:36]); BBc.append(2*T+O)
TYc=np.array(TYc); BBc=np.array(BBc)
done=sorted(glob.glob('cq/run/done_*.txt')); print('chunks done',len(done))
leaves=set()
for d in done:
    a=d.split('_')[-1][:-4]
    for l in open(f'cq/run/leaves_{a}.txt'):
        if l.strip(): leaves.add(tuple(sorted(map(int,l.split()))))
print('distinct leaf sets',len(leaves))
import subprocess, random, os
st=Counter(); surv={}; cand=[]
for s_ in sorted(leaves):
    Bb=BBc[list(s_)]
    m3=(form_rank_disc(U9.T@Bb.T@Bb@U9)[0],form_rank_disc(U9.T@Bb@Bb.T@U9)[0])
    if max(m3)>4: st['m3>4']+=1; continue
    cand.append(s_)
print('after m3:',len(cand),flush=True)
NL=chr(10)
inp=str(len(cand))+NL+NL.join(' '.join(map(str,BBc[list(s_)].ravel())) for s_ in cand)+NL
r=subprocess.run([os.path.abspath('cq/oqbfs.exe'),'oqtest'],input=inp,capture_output=True,text=True).stdout.split(NL)
res=[tuple(map(int,l.split())) for l in r if l.strip()]
assert len(res)==len(cand)
print('C OQ (t,d):',Counter(res),flush=True)
# independent re-check with Python oq.py: all passes + random sample of 300 C-fails
rng=random.Random(1); fails=[k for k,x in enumerate(res) if x!=(1,1)]
for k in [k for k,x in enumerate(res) if x==(1,1)]+rng.sample(fails,min(300,len(fails))):
    Bb=BBc[list(cand[k])]
    py=(int(solve(18*np.eye(9,dtype=np.int64)+15-Bb.T@Bb)[0]>0),int(solve(18*np.eye(9,dtype=np.int64)+15-Bb@Bb.T)[0]>0))
    st['py agrees' if py==res[k] else 'PY DISAGREES']+=1
for k,x in enumerate(res):
    if x[1]==0: st['FAIL d-side OQ (should not happen)']+=1; continue
    if x[0]==0: st['t-side OQ']+=1; continue
    Bb=BBc[list(cand[k])]
    sd=[side_data(Bb%3),side_data(Bb.T%3)]
    if any(3*m+4*e>13 for m,e,K,r_ in sd): st['e']+=1; continue
    st['pass']+=1
    ty=TYc[list(cand[k])]; key=canon9(ty)
    surv.setdefault(key,(ty,[q1(Bb,x_)[0] for x_ in 'td']))
print(dict(st)); print('surviving classes',len(surv), Counter(tuple(v[1]) for v in surv.values()))
np.save('final1_surv.npy',np.array([v[0] for v in surv.values()]) if surv else np.zeros((0,9,9),int))
pickle.dump(surv,open('final1_surv.pkl','wb'))
