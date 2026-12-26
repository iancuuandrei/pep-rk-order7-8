"""Select stable candidates by requested order and independently certify them."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
from certify import certify,raw,here
def verify_one(name):
    try:
        return bool(certify(name)['certified'])
    except Exception as exc:
        print(name,repr(exc),flush=True)
        return False

def screen():
    top=int(sys.argv[1]) if len(sys.argv)>1 else 4
    by={}
    for path in raw.glob('*.json'):
        if 'hit' not in path.stem: continue
        v=json.loads(path.read_text())
        if v['res_max']>1e-27 or v['q']<7 or v["structural_max"]>1e-20:continue
        by.setdefault((v['s'],v['p'],v['q']),[]).append((v['I_stab_per_s'],v['max_coeff'],path.name))
    work=[]
    for group,ls in sorted(by.items()):
        ls.sort(key=lambda t:(t[1]>5,-t[0],t[1]))
        print('target',group,len(ls),'strict, top',ls[:2],flush=True)
        for _,_,name in ls[:top]:
            if not (here/'logs'/('cert_'+name)).exists():work.append(name)
    print("New empirical checks",len(work),flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        print(sum(pool.map(verify_one,work)),"new empirical passes")
if __name__=="__main__":screen()
