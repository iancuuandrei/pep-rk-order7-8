"""Hidden-structure analysis of exact PEP solutions.
Hypothesis (discrete image of the energy-preserving continuous-stage RK family M(z,s)=1+3k(2z-1)(2s-1)):
   C2k :  A c        = k/2 c^2 - (k-1)/2 c
   D1k :  b^T A      = b^T ((1+k)/2 I - k C)
with k = 1/(1-c2) when stage 2 obeys C2k, and k=1 (classical C(2), D(1)) for p>=3."""
import sys, json, glob
import numpy as np
np.set_printoptions(precision=5, suppress=True, linewidth=200)
def load(tag, d='build/test_out'):
    r=[]
    for f in glob.glob(f'D:/pep-rk-arena/solvers/cpp_pep/{d}/PEP_{tag}_*.json'):
        j=json.load(open(f)); A=np.array([[float(v) for v in x] for x in j['A']]); b=np.array([float(v) for v in j['b']])
        r.append((j,A,b,A.sum(1)))
    return r
if __name__=="__main__":
    for tag in sys.argv[1:]:
        S=load(tag); p=int(tag.split('_')[1])
        print(f"== PEP({tag.replace('_',',')}): {len(S)} solutions")
        stat={}
        for j,A,b,c in S:
            e3=b@A@c-1/6; k=1-12*e3 if p==2 else 1.0
            k = 1-12*e3   # b^T A c = 1/4 - k/12
            D=b@A-b*((1+k)/2-k*c); C=A@c-(k/2*c**2-(k-1)/2*c)
            okD=np.abs(D).max()<1e-9; bad=[i+1 for i in range(len(b)) if abs(C[i])>1e-9]
            badD=[i+1 for i in range(len(b)) if abs(D[i])>1e-9]
            zb=[i+1 for i in range(len(b)) if abs(b[i])<1e-9]
            key=(tuple(badD),tuple(bad),tuple(zb),j['solution_manifold_dim'])
            stat.setdefault(key,[]).append((j['max_coeff'],j['I_stab_per_s'],k,c[1],c,b))
        for key,v in sorted(stat.items(),key=lambda t:-len(t[1])):
            v.sort(key=lambda t:t[0])
            print(f"  n={len(v):3d} D1k violated at stages {key[0]}  C2k violated at {key[1]}  b_i=0 at {key[2]} dim={key[3]} | best maxc={v[0][0]:.3f} k={v[0][2]:.5f} 1/(1-c2)={1/(1-v[0][3]):.5f}")
            print("        c",v[0][4]," b",v[0][5])
