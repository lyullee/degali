"""Remote audit of the immutable source6 precision-v2 case files."""
from __future__ import annotations
import json, math
from collections import Counter, defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
design=json.loads((HERE/'design.json').read_text())['cases']
expected={int(x['index']) for x in design}
rows=[]; malformed=[]; duplicate_indices=[]; seen=set()
for path in sorted(HERE.glob('case_*.json')):
    try: row=json.loads(path.read_text()); index=int(row['index'])
    except Exception as exc: malformed.append({'file':path.name,'error':repr(exc)}); continue
    if index in seen: duplicate_indices.append({'file':path.name,'index':index})
    seen.add(index); rows.append(row)
counts=Counter(row.get('status','MISSING_STATUS') for row in rows)
completed=[r for r in rows if str(r.get('status','')).startswith('COMPLETED')]
groups=defaultdict(dict)
for r in completed:
    key=(r.get('source_bin'),r.get('diameter_m'),r.get('dry_air_to_initial_liquid_mass_ratio'))
    groups[key][r.get('maximum_dt_s')]=r
pair=[]
for key,g in groups.items():
    if not {1e-3,2.5e-4,1.25e-4}.issubset(g): continue
    a,b,c=(g[x] for x in (1e-3,2.5e-4,1.25e-4))
    def rel(x,y): return abs(x-y)/max(abs(x),abs(y),1e-300)
    try:
        la,lb,lc=(float(x['final']['liquid_mass_kg']) for x in (a,b,c))
        pair.append({'source_bin':key[0],'diameter_m':key[1],'dry_air_ratio':key[2],
                     'coarse_to_mid_liquid_relative_difference':rel(la,lb),
                     'mid_to_fine_liquid_relative_difference':rel(lb,lc),
                     'all_final_clocks_exact':all(x.get('final_clock_exact') is True for x in (a,b,c)),
                     'all_mass_residuals_finite':all(math.isfinite(float(x.get('nh3_mass_residual_kg',float('nan')))) for x in (a,b,c)),
                     'all_H_residuals_finite':all(math.isfinite(float(x.get('total_enthalpy_residual_J',float('nan')))) for x in (a,b,c))})
    except Exception: pass
audit={'expected_unique_indices':len(expected),'observed_json_files':len(rows),'unique_indices':len(seen),
       'missing_indices_count':len(expected-seen),'unexpected_indices_count':len(seen-expected),
       'malformed_json_count':len(malformed),'duplicate_index_files':duplicate_indices,
       'status_counts':dict(counts),'completed_records':len(completed),
       'completed_all_clock_exact':all(r.get('final_clock_exact') is True for r in completed),
       'completed_all_mass_residuals_finite':all(math.isfinite(float(r.get('nh3_mass_residual_kg',float('nan')))) for r in completed),
       'completed_all_H_residuals_finite':all(math.isfinite(float(r.get('total_enthalpy_residual_J',float('nan')))) for r in completed),
       'complete_dt_triplets':len(pair),'max_coarse_to_mid_liquid_relative_difference':max((x['coarse_to_mid_liquid_relative_difference'] for x in pair),default=None),
       'max_mid_to_fine_liquid_relative_difference':max((x['mid_to_fine_liquid_relative_difference'] for x in pair),default=None),
       'all_triplets_clock_exact':all(x['all_final_clocks_exact'] for x in pair),
       'all_triplets_mass_H_finite':all(x['all_mass_residuals_finite'] and x['all_H_residuals_finite'] for x in pair),
       'pbs_duplicate_provenance_limit':'Duplicate PBS shards may overwrite same case filename; JSON uniqueness does not prove absence of overwrite. Do not count as replicate.',
       'scope':'Numerical audit only; generic designed source, no physical/field/recipient validation.','dt_triplets':pair,'malformed':malformed}
(HERE/'analysis_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps({k:v for k,v in audit.items() if k not in ('dt_triplets','malformed')},indent=2))
