"""Build reproducible parent lists for continuation and stage deletion."""
from pathlib import Path
import json
here=Path(__file__).parent
records=[(f,json.loads(f.read_text())) for f in sorted((here.parent.parent/"results/raw/rust_pep").glob("*.json"))]
def make(name,predicate,limit=96):
    pool=[(f,r) for f,r in records if predicate(r)]
    pool.sort(key=lambda t:(t[1]["res_max"]>1e-25,-t[1]["I_stab_per_s"] if t[1]["res_max"]<1e-25 else t[1]["res_max"]))
    files=[str(f.resolve()) for f,r in pool[:limit]]
    (here/"logs"/(name+".lst")).write_text("\n".join(files)+"\n")
    print(name,len(files))
make("drop11",lambda v:v['s']==11 and v['res_max']<1e-25 and v["mode"]=="c3d1")
make("drop8",lambda v:v['s']==8 and v['res_max']<1e-25)
make("reach84",lambda v:v['s']==8 and v['mode']=='c2d1' and v['res_max']<1e-25 and v['I_stab_per_s']>0)
make("reach83",lambda v:v['s']==8 and v['mode']=='free' and v['res_max']<1e-25)
make("reach94",lambda v:v['s']==9 and v['q']==7 and v["p"]==4 and v["mode"]=='c2d1' and v['res_max']<1e-25)
make("reach95",lambda v:v['s']==9 and v['q']==7 and v["p"]==5 and v["mode"]=='c2d1' and v['res_max']<1e-25)
make("reach114",lambda v:v['s']==11 and v['mode']=='c2d1' and v['res_max']<1e-12)
make("reach124",lambda v:v['s']==12 and v['p']==4 and v['mode']=='c2d1' and v['res_max']<1e-25)
