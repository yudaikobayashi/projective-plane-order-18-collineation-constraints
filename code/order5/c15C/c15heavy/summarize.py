# sum run/done_<k>.txt -> res_<k>.json (only when every chunk is done) (+ res_<k>.npy with the PSD survivors)
import sys, json, glob, re, os, numpy as np
k=int(sys.argv[1]); nch=int(sys.argv[2])
rows={}
for l in open(f'run/done_{k}.txt'):
    p=l.split()
    if len(p)==9: rows[int(p[0])]=list(map(int,p[1:8]))
if len(rows)<nch: print(k,'chunks done',len(rows),'/',nch); sys.exit(1)
s=np.array(list(rows.values())).sum(0)
res=dict(zip(['L2pts','L2','L3nodes','local','L3','psd','border'],map(int,s)))
fs=sorted(glob.glob(f'run/keep_{k}_*.txt'),key=lambda f:int(re.findall(r'_(\d+)\.txt$',f)[0]))
keep=[np.array([int(c) for c in l.strip()]).reshape(27,27) for f in fs for l in open(f) if l.strip()]
assert len(keep)==res['psd']
if keep: np.save(f'res_{k}.npy',np.array(keep))
json.dump(res,open(f'res_{k}.tmp','w')); os.replace(f'res_{k}.tmp',f'res_{k}.json'); print(k,res)
