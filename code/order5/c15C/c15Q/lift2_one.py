# run layers 2-3 (lift2.analyse) for one level-1 survivor class k of final1_surv.npy; writes cq/l3/res_k.json (+ res_k.npy if any B survives PSD)
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"; os.environ["OMP_NUM_THREADS"]="1"
import sys, json, numpy as np
from lift2 import analyse
k=int(sys.argv[1]); S=np.load('final1_surv.npy')
r=analyse(S[k])
if isinstance(r,dict): res,keep=r,[]
else: res,keep=r
if keep: np.save(f'cq/l3/res_{k}.npy',np.array(keep))
json.dump({k2:(int(v) if isinstance(v,(int,np.integer)) else v) for k2,v in res.items()},open(f'cq/l3/res_{k}.tmp','w'))
os.replace(f'cq/l3/res_{k}.tmp',f'cq/l3/res_{k}.json')
print(k,res,flush=True)
