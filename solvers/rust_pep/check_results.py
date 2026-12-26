"""Check the published paths and counts without changing any artifact."""
from pathlib import Path
import csv
import json
import re
from certify import raw,here,verify_lock
assert verify_lock()
out=here/'report'
def load(key):
    with (out/(key+'.csv')).open(encoding='utf-8',newline='') as f:
        return list(csv.DictReader(f))
all_rows=load('all_candidates')
modes=load('per_mode')
targets=load('per_target')
totals=json.loads((out/'totals.json').read_text())
assert len(all_rows)==len(list(raw.glob('*.json')))==totals['mp_checked']
assert {Path(row['path']).name for row in all_rows}=={p.name for p in raw.glob('*.json')}
pairs=[(int(v['s']),int(v['p']),int(v['q']),v['mode']) for v in modes if int(v['q'])>6]
assert len(set(pairs))==66
assert all(len([row for row in pairs if row[:3]==t])==6 for t in {p[:3] for p in pairs})
assert sum(int(d['starts']) for d in modes if int(d['q'])>6)==totals['starts']
assert sum(int(d['hits']) for d in modes if int(d['q'])>6)==totals['hits']
assert sum(int(d['strict']) for d in modes if int(d['q'])>6)==totals['strict']
winners=0
for row in targets:
    if int(row['q'])<7:continue
    if row['status']=='certified':
        cert=json.loads(Path(row['certification']).read_text())
        assert cert['certified'] and cert['empirical_odes']['passed'] and cert['empirical_bbm']['passed']
        assert cert['certified_p']==int(row['p']) and cert['certified_q']==int(row['q'])
        assert cert['max_pep_raw_residual']<=1e-30
        assert abs(cert['stability']['I_stab_per_stage']-float(row['I_stab_per_s']))<1e-12
        winners+=1
doc=(out/'REPORT.md').read_text(encoding='utf-8')
for dest in re.findall(r'\]\(([^)]+)\)',doc):
    assert (out/dest).is_file(),dest
assert verify_lock()
print(f"Verified {len(all_rows)} files, {len(pairs)} discovery groups, {winners} exact requested-order winners, all report links, and referee lock.")
