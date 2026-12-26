"""General kernel hypothesis: A c = g(c), b^T A = b^T (I - g'(C)), g polynomial, g(0)=0, g(1)=1/2.
Fit g from the b^T A / b data (needs b_i != 0) and from A c; report minimal degree that fits to ~1e-9."""
import sys
import numpy as np
from structure import load
np.set_printoptions(precision=6, suppress=True, linewidth=200)
for tag in sys.argv[1:]:
    print("==",tag)
    for j,A,b,c in load(tag)[:400]:
        s=len(b); out=[]
        beta=(b@A)/b; Ac=A@c
        for deg in range(2,s):
            # unknown g_1..g_deg ; rows: A c = sum g_k c^k ; 1-beta = sum k g_k c^{k-1}
            V1=np.array([[ci**k for k in range(1,deg+1)] for ci in c]); V2=np.array([[k*ci**(k-1) for k in range(1,deg+1)] for ci in c])
            r1=np.linalg.lstsq(V1,Ac,rcond=None); e1=np.abs(V1@r1[0]-Ac).max()
            r2=np.linalg.lstsq(V2,1-beta,rcond=None); e2=np.abs(V2@r2[0]-(1-beta)).max()
            V=np.vstack([V1,V2]); y=np.concatenate([Ac,1-beta]); g=np.linalg.lstsq(V,y,rcond=None)[0]; e=np.abs(V@g-y).max()
            out.append((deg,e1,e2,e,g))
        best=[o for o in out if o[3]<1e-8]
        if best:
            d,e1,e2,e,g=best[0]; print(f" dim={j['solution_manifold_dim']} maxc={j['max_coeff']:.3f} I/s={j['I_stab_per_s']:.3f} deg g={d} joint fit err={e:.1e} g={g} g(1)={g.sum():.6f} g(c2)={np.polyval(np.r_[g[::-1],0],c[1]):.1e}")
        else: print(f" dim={j['solution_manifold_dim']} maxc={j['max_coeff']:.3f} no fit:", " ".join(f"deg{o[0]}:Ac {o[1]:.1e}/bA {o[2]:.1e}" for o in out[:5]))
