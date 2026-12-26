import sys
import numpy as np
sys.dont_write_bytecode=True
from structure import load
np.set_printoptions(precision=5, suppress=True, linewidth=220)
def null(M,tol=1e-8):
    # rows = coefficient vectors z with z @ M = 0 ; M rows are the stage vectors
    u,s,vt=np.linalg.svd(M.T,full_matrices=True); r=(s>tol*s[0]).sum(); return vt[r:]
def rref(N,order):
    N=N[:,order].copy(); r=0; piv=[]
    for col in range(N.shape[1]):
        if r==N.shape[0]: break
        k=r+np.argmax(abs(N[r:,col]))
        if abs(N[k,col])<1e-7: continue
        N[[r,k]]=N[[k,r]]; N[r]/=N[r,col]
        for i in range(N.shape[0]):
            if i!=r: N[i]-=N[i,col]*N[r]
        piv.append(col); r+=1
    return N
for tag,want in (("8_4_7",(0,1)),("8_3_7",(1,2))):
    for dim in want:
        print("==",tag,"dim",dim); n=0
        for j,A,b,c in load(tag):
            if j['solution_manifold_dim']!=dim or j['max_coeff']>8: continue
            Ac=A@c; R=np.array([A@Ac,A@c**2,c*Ac,c**3,Ac,c**2,c,np.ones(8)])
            N=null(R,1e-7); N=rref(N,list(range(8)))
            names="AAc Ac2 cAc c3 Ac c2 c 1".split()
            Lm=np.array([ (b@A)@A, (b*c)@A, (b@A)*c, b*Ac, b*c**2, b@A, b*c, b]); NL=rref(null(Lm,1e-7),list(range(8)))
            print(" right:"," | ".join(" ".join(f"{v:9.5f}" for v in row) for row in N),"  left(bAA bCA bAC b.Ac bC2 bA bC b):"," | ".join(" ".join(f"{v:9.5f}" for v in row) for row in NL)); n+=1
            if n>=7: break
