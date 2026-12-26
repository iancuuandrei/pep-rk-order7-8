"""Compare the compiled Rust evaluator to the locked arena at random tableaux."""
from pathlib import Path
import json
import subprocess
import sys
import numpy as np
import mpmath as mp
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent.parent))
from arena.polisher import eval_residual_and_jacobian_f64,eval_residual_only_mp
from referee.oracle import verify_lock
from referee.published_methods import PUBLISHED_METHODS

exe=here/"target/release/rust_pep.exe"
def run(s,p,q,mode="free",seed=1847):
    cmd=[str(exe),"--dump","--s",str(s),"--p",str(p),"--q",str(q),"--mode",mode,"--seed",str(seed)]
    return json.loads(subprocess.check_output(cmd))
def verify():
    assert verify_lock()
    with mp.workdps(70):
        for s,p,q in [(5,2,6),(6,3,6),(7,3,7),(8,4,7),(9,5,7),(10,5,8),(12,4,8)]:
            data=run(s,p,q,seed=300+s)
            x=np.array(data["x"])
            r,j=eval_residual_and_jacobian_f64(x,s,p,q)
            er=float(np.max(abs(r-np.array(data["r"]))))
            ej=float(np.max(abs(j-np.array(data["j"]).reshape(j.shape))))
            dd=eval_residual_only_mp([mp.mpf(float(v)) for v in x],s,p,q,dps=70)
            ed=max(abs(mp.mpf(v)-w) for v,w in zip(data["rdd"],dd))
            print(f"{s},{p},{q} {j.shape} abs max dr={er:.3e}, dJ={ej:.3e}, DD vs 70 digits={float(ed):.3e}, DD vs binary64 dJ={data['delta_j']:.3e}")
            assert max(er,ej,data["delta_r"],data["delta_j"])<1e-10
            assert ed<mp.mpf("1e-26")
        for s,p,q in [(5,2,6),(6,3,6)]:
            ref=PUBLISHED_METHODS[f"PEP({s},{p},{q})"]
            (here/f"logs/cal_{s}.json").write_text(json.dumps({k:ref[k] for k in ("s","p","q","A","b")}))
    assert verify_lock()
if __name__=="__main__":
    verify()
