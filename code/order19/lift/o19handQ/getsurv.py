import sys, os, re, subprocess, json
HERE=os.path.dirname(os.path.abspath(__file__)); C2=os.path.join(HERE,'..','o19r4cut2')
sys.path.insert(0,C2); sys.path.insert(0,os.path.join(HERE,'..')); import _prio; _prio.below_normal()
import cfpy
K,Kstr=cfpy.getK('2'); A,B=15,16; cheap=[13,14]
LA=cfpy.skeletons(K[A],True); LB=cfpy.skeletons(K[B],False)
units=[json.loads(l) for l in open(os.path.join(HERE,'..','o19sub','q4_r42.jsonl'))]
out=[]
for u in units:
    iA,iB=map(int,u['cube'].split(':'))
    res=subprocess.run([os.path.join(C2,'cf.exe'),Kstr,str(A),str(B),'one',str(iA),str(iB),'rows=13,14'],capture_output=True,text=True).stdout
    for l in res.split('\n'):
        if 'SURVIVE' in l and int(re.match(r'pairing (\d+):',l).group(1))==u['pairing']:
            pairs=[(int(a),int(b)) for a,b in re.findall(r'\((\d+),(\d+)\)',l)]
            spec=[(int(j),int(a),int(b)) for j,a,b in re.findall(r'c(\d+)=(\d+)/(\d+)',l)]
            out.append(dict(cube=u['cube'],t=u['pairing'],A={j:sorted(T) for j,T in LA[iA].items()},B={j:sorted(T) for j,T in LB[iB].items()},pairs=pairs,spec=spec,line=l))
json.dump(dict(K=K,A=A,B=B,units=out),open(os.path.join(HERE,'surv42.json'),'w'))
print(len(out)); print(out[0])
print([K[r] for r in (13,14,15,16)])
