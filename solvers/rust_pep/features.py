from pathlib import Path
import numpy as np
import json
import subprocess
here=Path(__file__).parent
exe=here/"target/release/g1.exe"
raw=here.parent.parent/"results/raw/rust_pep"
def analyze(f):
    d=json.loads((raw/f).read_text());a=np.array(d['A'],float);b=np.array(d['b'],float);c=a.sum(axis=1)
    print(f)
    for k,j in [(i,j) for i in range(1,6) for j in [1,2]]:
        z=np.linalg.matrix_power(a,k)[:,j]
        print(k,j+1," ".join(f"{r:.2e}" if abs(r)>1e-14 else "-" for r in [(b*c**l)@z for l in range(6)]))
    for mode in ('free',d['mode']):
        cmd=[str(exe),"--dump","--s",str(d['s']),"--p",str(d['p']),"--q",str(d['q']),"--mode",mode,"--input",str(raw/f)]
        r=json.loads(subprocess.check_output(cmd)); mat=np.array(r['j']).reshape(-1,r['n']); U=np.linalg.svd(mat,compute_uv=False)
        print(mode, mat.shape,"rank",sum(U>1e-12),"last",U[-12:])
for f in ['g1q8_11_4_8_c3d1_000041_hit.json','g1q8_11_4_8_c3d1_000049_hit.json','g1_12_4_8_c2d1_000021_hit.json','g1_8_4_7_c2d1_000001_hit.json','g1_8_3_7_c2_000011_hit.json']:
    analyze(f)
