# compare PSD survivors of l3c (val/keep_<k>_*.txt, chunk order) with c15Q/cq/l3/res_<k>.npy (read only)
import sys, glob, re, numpy as np
k=int(sys.argv[1]); d=sys.argv[2] if len(sys.argv)>2 else 'val'
fs=sorted(glob.glob(f'{d}/keep_{k}_*.txt'),key=lambda f:int(re.findall(r'_(\d+)\.txt$',f)[0]))
mine=[np.array([int(ch) for ch in l.strip()]).reshape(27,27) for f in fs for l in open(f) if l.strip()]
ref=np.load(f'../c15Q/cq/l3/res_{k}.npy')
print(k,'mine',len(mine),'ref',len(ref),'same order' if len(mine)==len(ref) and all((a==b).all() for a,b in zip(mine,ref)) else 'DIFF')
