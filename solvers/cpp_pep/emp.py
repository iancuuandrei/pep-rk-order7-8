"""Break the referee's empirical gate down test by test (read-only import of the locked referee)."""
import sys, os, json, glob
sys.dont_write_bytecode = True
ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, ROOT)
from referee.oracle import verify_empirical_odes_mp, verify_empirical_bbm_pde
from simpl import load
n = int(sys.argv[1])
for fn in sys.argv[2:]:
    for r in sorted(load(fn), key=lambda r: -r["fitness"])[:n]:
        o = verify_empirical_odes_mp(r["A"], r["b"], expected_q=r["q"], dps=50)
        p = verify_empirical_bbm_pde(r["A"], r["b"], expected_q=r["q"])
        print(f"PEP({r['s']},{r['p']},{r['q']}) maxc={r['max_coeff']:.3f} I/s={r['I_stab_per_s']:.3f}  ODE={o['passed']} BBM={p['passed']}")
        for k, v in o["systems"].items():
            print(f"    {k:18s} pass={v['passed']} local {['%.2f'%z for z in v['local_slopes']]} (>= {r['q']+1-.25}) global {['%.2f'%z for z in v['global_slopes']]} (>= {r['q']-.25}) loc_err {['%.1e'%z for z in v['local_errors']]} glob_err {['%.1e'%z for z in v['global_errors']]}")
        print(f"    BBM slopes {['%.2f'%z for z in p['global_slopes']]} (>= {r['q']-.35}) errs {['%.1e'%z for z in p['global_errors']]}", flush=True)
