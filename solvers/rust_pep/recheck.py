"""Independent check of every saved tableau using 80-decimal evaluation."""
from pathlib import Path
import json
import sys
import os
from concurrent.futures import ProcessPoolExecutor
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from certify import here,raw,verify_lock
from arena.polisher import pack_tableau,eval_residual_only_mp
import mpmath as mp
from referee.oracle import compute_exact_stability
store=here/'logs'/'recheck.jsonl'

def check(name):
    d=json.loads((raw/name).read_text())
    with mp.workdps(80):
        a,b=d['A'],d['b']
        s,p,q=d['s'],d['p'],d['q']
        assert len(a)==s and len(b)==s and all(len(row)==s for row in a)
        assert all(mp.mpf(v)==0 for i,row in enumerate(a) for v in row[i:])
        x=list(map(mp.mpf,pack_tableau(a,b)))
        r=eval_residual_only_mp(x,s,p,q,dps=80)
        m=max(abs(z) for z in r)
        a=[list(map(mp.mpf,row)) for row in a]
        b=list(map(mp.mpf,b))
        v=[mp.mpf(1)]*s
        al=[mp.mpf(1)]
        for _ in range(s):
            al.append(mp.fdot(b,v))
            v=[mp.fdot(a[i][:i],v[:i]) for i in range(s)]
        stability=compute_exact_stability(al)
        return dict(name=name,mp_max=mp.nstr(m,22),mp_l2=mp.nstr(mp.sqrt(mp.fdot(r,r)),22),
                    max_coeff=float(max(map(abs,x))),I_s=stability['I_stab_per_stage'],
                    dd_gap=abs(d['res_max']-float(m)),stab_gap=abs((d['I_stab_per_s'] or 0.)-stability['I_stab_per_stage']))

if __name__=="__main__":
    assert verify_lock()
    cache={v['name']:v for v in map(json.loads,store.read_text().splitlines())} if store.exists() else {}
    names=sorted(f.name for f in raw.glob('*.json') if f.name not in cache)
    print('Re-evaluating',len(names),'new decimal tableaux,',len(cache),'reused',flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool,store.open('a') as out:
        for i,v in enumerate(pool.map(check,names,chunksize=8),1):
            print(json.dumps(v),file=out)
            cache[v['name']]=v
            if i%250==0:
                out.flush()
                print(i,'checked',flush=True)
    for k in ('dd_gap','stab_gap'):
        print(k,max((v[k],v['name']) for v in cache.values()))
    assert verify_lock()
