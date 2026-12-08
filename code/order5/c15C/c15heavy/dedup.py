# unique (G1,G2) among PSD survivors res_<k>.npy -> uniq_<k>.npy (stage-4 data depend only on G1, G2)
import sys, numpy as np
for k in map(int,sys.argv[1:]):
    B=np.load(f'res_{k}.npy').astype(np.int64); seen={}; 
    for q,b in enumerate(B):
        key=((b.T@b).astype(np.int8).tobytes(),(b@b.T).astype(np.int8).tobytes())
        seen.setdefault(key,q)
    idx=sorted(seen.values()); np.save(f'uniq_{k}.npy',B[idx]); print(k,len(B),'->',len(idx))
