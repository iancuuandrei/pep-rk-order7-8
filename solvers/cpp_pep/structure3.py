import sys, json
import numpy as np
sys.dont_write_bytecode=True
from structure import load
T=json.load(open('D:/pep-rk-arena/referee/tables_order8.json')); tr=T['trees']
np.set_printoptions(precision=5, suppress=True, linewidth=220)
def phis(A,s,R):
    ph=[];Ap=[]
    for t in tr:
        if t['order']>R: break
        v=np.ones(s)
        for k in t['children']: v=v*Ap[k]
        ph.append(v);Ap.append(A@v)
    return np.array(ph)
def rk(M,tol=1e-8):
    s=np.linalg.svd(M,compute_uv=False); return int((s>tol*s[0]).sum()), s
for tag in sys.argv[1:]:
    from collections import Counter
    cnt=Counter(); ex={}
    for j,A,b,c in load(tag):
        s=len(b); ph=phis(A,s,6); no=[t['order'] for t in tr[:len(ph)]]
        ranks=[rk(ph[[i for i in range(len(ph)) if no[i]<=r]])[0] for r in range(1,7)]
        # defects relative to u(EP exact): spaces of left vectors b^T * forests
        L=[]  # left vectors: b*phi_t, A^T(...) up to total order 5
        lv={1:[b]}
        allL=[b]
        for r in range(2,6):
            new=[]
            for v in lv[r-1]: new.append(A.T@v)
            for v0_r in range(1,r):
                for v in lv[r-v0_r]:
                    for i in range(len(ph)):
                        if no[i]==v0_r: new.append(v*(A@ph[i]))
            lv[r]=new
        lr=[rk(np.array(sum((lv[k] for k in range(1,r+1)),[])))[0] for r in range(1,6)]
        key=(tuple(ranks),tuple(lr),j['solution_manifold_dim']); cnt[key]+=1; ex.setdefault(key,(A,b,c,j))
    print("==",tag)
    for k,n in cnt.most_common(8): print("  n=%d right-span rank by order %s  left-span rank by order %s dim=%s"%(n,k[0],k[1],k[2]))
