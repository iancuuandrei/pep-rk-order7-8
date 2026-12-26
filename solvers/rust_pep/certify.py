"""Certify a saved decimal tableau with read-only referee imports."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent.parent))
from referee.oracle import verify_lock,certify_candidate
raw=here.parent.parent/"results"/"raw"/"rust_pep"
def certify(path,empirical=True):
    path=raw/path
    assert verify_lock()
    v=json.loads(path.read_text())
    res=certify_candidate(v["A"],v["b"],v["p"],v["q"],dps=80,tol_cert=1e-30,run_empirical=empirical)
    assert verify_lock()
    out=here/'logs'/(('cert_' if empirical else 'alg_')+path.name)
    out.write_text(json.dumps(res,indent=2,default=lambda t:t.item()))
    print(path.name,res['certified'],res['certified_p'],res['certified_q'],res['max_classical_residual'],res['max_pep_residual'],res['max_pep_raw_residual'],res["stability"]["I_stab_per_stage"],flush=True)
    return res
if __name__=="__main__":
    for p in sys.argv[1:]:
        if not p.startswith('--'):certify(Path(p),'--algebra' not in sys.argv)
