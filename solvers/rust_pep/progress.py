import json
from pathlib import Path
import sys
import collections
base=Path(__file__).parent
best={}
top={}
for name in sys.argv[1:]:
    rows=[json.loads(line) for line in (base/'logs'/(name+'.jsonl')).read_text().splitlines() if line.endswith('}')]
    print(name,len(rows),"starts",sum(r["err"]<1e-8 for r in rows),"hits",sum(r["err"]<1e-25 for r in rows),"strict")
    for d in rows:
        t=d['s'],d['p'],d['q']
        group=best.setdefault(t,{})
        if d["err"]<group.get(d["mode"],{}).get("err",1e99):group[d["mode"]]=d
        if d["err"]<1e-25 and d["coeff"]<5 and d["stab"]>top.get(t,{}).get("stab",-1): top[t]=d
for t,r in sorted(best.items()):
    print(t,' '.join(f"{r.get(m,{'err':99})['err']:.2e}" for m in ['free','c2','d1','c2d1','c3d1','sym']), "top",round(top.get(t,{}).get("stab",-1),6))
