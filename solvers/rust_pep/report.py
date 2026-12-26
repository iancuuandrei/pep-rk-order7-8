"""Consolidate all completed Rust runs. Recheck must have completed first."""
import csv
import json
from pathlib import Path
import math
import collections
from certify import raw,here,verify_lock
assert verify_lock()
logs=here/'logs'
out=here/'report'
out.mkdir(exist_ok=True)
def write(name,rows):
    with (out/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def key(v):return (v['s'],v['p'],v['q'],v['mode'])
def order(v):return key(v)[:3]
def pep(t):return 'PEP('+','.join(map(str,t))+')'
def rel(f):return Path(f).relative_to(here.parent.parent).as_posix()
def link(path):
    if not path:return ''
    return f'[{Path(path).name}](../../../{rel(path)})'
def fmt(x):return f'{float(x):.6g}'
def small(x):return f'{float(x):.8e}'
runs=[]
counter=collections.defaultdict(collections.Counter)
hist=[]
for f in sorted(logs.glob('*.summary.json')):
    run=json.loads(f.read_text())
    lines=[json.loads(line) for line in (logs/(run['run']+'.jsonl')).read_text().splitlines()]
    assert len(lines)==run['starts']
    assert run['evals']==sum(z['evals'] for z in lines)
    assert run['jac']==sum(z['jac'] for z in lines)
    for z in lines:
        c=counter[key(z)]
        c.update(starts=1,hits=int(z['err']<1e-8),strict=int(z['err']<1e-25))
        if z['q']>6:hist.append(z)
    run['args']=' '.join(run['args'])
    run['discovery']=lines[0]['q']>6
    runs.append(run)
write('campaign',runs)
cache={v['name']:v for v in map(json.loads,(logs/'recheck.jsonl').read_text().splitlines())}
allrows=[]
seen={}
for path in sorted(raw.glob('*.json')):
    d=json.loads(path.read_text())
    k=key(d)
    row=cache[path.name]
    cert=logs/('cert_'+path.name)
    attrs=json.loads(cert.read_text()) if cert.exists() else None
    status='unverified'
    if attrs:status='certified' if attrs['certified'] else 'empirical_fail' if attrs['algebraic_passed'] else 'algebraic_fail'
    elif float(row['mp_max'])>=1e-8:status='near'
    elif float(row['mp_max'])>=1e-25:status='approximate'
    else:status='residual_only'
    data={n:d[n] for n in ('s','p','q','mode','strategy','start','rng_seed')}
    # Exact string identity is a conservative deduplication criterion.
    sig=json.dumps([d['A'],d['b']])
    dup=seen.get(sig,'')
    if not dup:seen[sig]=path.name
    data.update(mp_max=row['mp_max'],mp_l2=row['mp_l2'],max_coeff=row['max_coeff'],I_stab_per_s=row['I_s'],
        dd_max=d['res_max'],dd_l2=d['res_l2'],dd_structural_max=d['structural_max'],status=status,
        actual_p=attrs['certified_p'] if attrs and attrs['algebraic_passed'] else '',
        actual_q=attrs['certified_q'] if attrs and attrs['algebraic_passed'] else '',
        referee_classical=attrs['max_classical_residual'] if attrs else '',
        referee_pep=attrs['max_pep_residual'] if attrs else '',referee_raw=attrs['max_pep_raw_residual'] if attrs else '',
        dd_solve_ms=d['dd_ms'],duplicate_of=dup,path=str(path.resolve()),certification=str(cert.resolve()) if attrs else '')
    allrows.append(data)
write('all_candidates',allrows)
write('certification',[v for v in allrows if v['certification']])
best=[]
for k,c in sorted(counter.items()):
    candidates=[d for d in allrows if key(d)==k]
    assert len([z for z in candidates if float(z['dd_max'])<1e-8])==c['hits'],k
    d=min(candidates,key=lambda v:float(v['mp_max']))
    best.append({**d,**c})
write('per_mode',best)

def passed(d):
    return d['status']=='certified' and d['actual_p']==d['p'] and d['actual_q']==d['q'] and d['max_coeff']<=5
chosen=[]
for k in sorted({order(d) for d in best}):
    candidates=[v for v in allrows if order(v)==k]
    full=[v for v in candidates if passed(v)]
    picked=min(full,key=lambda v:(-round(v['I_stab_per_s'],8),v['max_coeff'])) if full else min(candidates,key=lambda v:float(v['mp_max']))
    chosen.append(picked)
write('per_target',chosen)
discovery=[z for z in runs if z['discovery']]
summary={k:sum(z[k] for z in discovery) for k in ('starts','hits','strict','evals','jac','dd_evals','dd_jac','seconds')}
summary.update(saved=len(allrows),distinct=len(seen),cert_passes=sum(d['status']=='certified' and d['q']>=7 for d in allrows),
               empirical_fail=sum(d['status']=='empirical_fail' and d['q']>=7 for d in allrows),
               mp_checked=len(allrows),max_abs_residual_delta=max(z['dd_gap'] for z in cache.values()),max_abs_stability_delta=max(z['stab_gap'] for z in cache.values()))
summary.update(evals_per_sec=summary['evals']/summary['seconds'],jac_per_sec=summary['jac']/summary['seconds'])
assert summary['starts']==len(hist)
(out/'totals.json').write_text(json.dumps(summary,indent=2))
print(summary)
lines=['# Generation 1 • Rust PEP','',
       '## Selected results','',
       'Each discovery row shows the cleanest method at the highest certified stability per stage, rounded to eight decimals for ties. Selection requires the requested orders, maximum coefficient at most 5 and a full pass of the locked referee. Where none passed, the row shows the lowest measured residual. A small residual alone does not establish a method.','',
       '| Target | Status | Mode | Max residual | Max coefficient | I/s | Tableau | Evidence |',
       '|---|---|---|---:|---:|---:|---|---|']
for d in chosen:
    t=order(d)
    status='calibration' if d['q']==6 else 'certified' if passed(d) else 'near miss'
    print(t,status,d['mp_max'],d['max_coeff'],d['I_stab_per_s'],Path(d['path']).name)
    lines.append(f"| {pep(t)} | {status} | {d['mode']} | {small(d['mp_max'])} | {fmt(d['max_coeff'])} | {fmt(d['I_stab_per_s'])} | {link(d['path'])} | {link(d['certification'])} |")
g1=next(d for d in discovery if d['run']=='g1')
lines+=['','## Measurements','',
    f"The complete grid ran {g1['starts']:,} starts across 11 targets and six modes on 16 Rayon workers in {g1['seconds']:.3f} seconds. It evaluated {g1['evals']:,} binary64 residuals at {g1['evals_per_sec']:,.0f}/s, including {g1['jac']:,} Jacobian evaluations at {g1['jac_per_sec']:,.0f}/s.",
    '',
    f"Across {len(discovery)} discovery campaigns the solver processed {summary['starts']:,} starts in {summary['seconds']:.3f} summed run seconds. The campaigns evaluated {summary['evals']:,} binary64 residuals and {summary['dd_evals']:,} double-double residuals. The blended binary64 rate was {summary['evals_per_sec']:,.0f}/s, including {summary['jac_per_sec']:,.0f} Jacobians/s. These are end-to-end solver rates including line searches, high-precision polishing and candidate writes. They exclude compilation, table loading and independent verification. Some other workloads ran concurrently.",
    '',
    f"The solver retained all {summary['hits']:,} discovery runs below 1e-8 and a best near miss in each run group with no hit. {summary['strict']:,} runs reached below 1e-25. Counts include revisited basins and repeated polishes. The archive has {len(allrows):,} files including calibration and {len(seen):,} distinct serialized tableaux. Of the discovery files tested by the full referee, {summary['cert_passes']} passed and {summary['empirical_fail']} passed the equations but failed empirical tests.",
    '',
    'The max residual is the largest absolute classical or normalized PEP equation value in the ordered polisher specification. The 80-decimal recheck uses the stored strings. The separate structural column reports the requested simplifying identities. The referee also checks unnormalized annihilator rows, all lower orders and empirical ODE and BBM slopes. Tiny stability intervals for near misses can change drastically after polishing. The reference uses the first nonzero imaginary-axis coefficient above 1e-20.',
    '',
    f"Every serialized tableau was checked against the original polisher and stability polynomial. The maximum absolute differences from the stored Rust measurements were {summary['max_abs_residual_delta']:.3e} for residuals and {summary['max_abs_stability_delta']:.3e} for stability per stage. Independent equation checks use 80 decimal digits. The underlying Rust coefficient pairs carry about 31 decimal digits.",
    '',
    '## Calibration and limits','',
    'Both published starting tableaux reached the requested residual threshold after double-double refinement. At 80 decimals the maximum equation residuals were '+small(cache['cal5_5_2_6_free_000000_hit.json']['mp_max'])+' for PEP(5,2,6) and '+small(cache['cal6d_6_3_6_free_000000_hit.json']['mp_max'])+' for PEP(6,3,6). Both passed the algebraic and BBM checks, and both failed the separate empirical ODE gate. See the [five-stage calibration](../logs/cert_cal5_5_2_6_free_000000_hit.json) and [six-stage calibration](../logs/cert_cal6d_6_3_6_free_000000_hit.json). The selected calibration rows can also include independently found solutions.',
    '',
    'The original float64 comparisons covered seven problem sizes through order 8. The worst absolute differences were 8.826e-15 for residuals and 1.191e-13 for Jacobian entries. Fourth-order centered differences of the search and auxiliary equations in all six modes agreed within 2.750e-13. The referee SHA-256 lock was verified before and after the checks.',
    '',
    'The unresolved cases are numerical search results. They do not prove nonexistence or minimal stage counts. The empirical checks and high-precision residuals do not establish symbolic identities or publication priority.',
    '',
    '## Files','',
    '- [Per-target selection](per_target.csv) and [all mode minima](per_mode.csv) include the saved paths, double-double values and independently evaluated residuals.',
    '- [All candidate paths](all_candidates.csv) includes exact serialized duplicates and links each tested tableau to its referee output.',
    '- [Full referee checks](certification.csv) includes failures.',
    '- [Run totals and arguments](campaign.csv) and [aggregate measurements](totals.json) include the evaluation counts.',
    '- [Evaluator comparison](../logs/validation.txt) and [Rust tests](../logs/test.txt) record Jacobian checks.',
    '',
    '## Minimum residual by target and mode','',
    'This table ranks every saved tableau by its 80-decimal equation residual. The winner by residual can differ from a stable, fully tested choice above. The CSV retains 22 significant digits of each re-evaluated residual.','',
    '| Target | Mode | Starts | Below 1e-8 | Below 1e-25 | Max residual | Max structural residual | Max coefficient | I/s | File |',
    '|---|---|---:|---:|---:|---:|---:|---:|---:|---|']
for d in best:
    lines.append(f"| {pep(order(d))} | {d['mode']} | {d['starts']} | {d['hits']} | {d['strict']} | {small(d['mp_max'])} | {small(d['dd_structural_max'])} | {fmt(d['max_coeff'])} | {fmt(d['I_stab_per_s'])} | {link(d['path'])} |")
(out/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
assert verify_lock()
