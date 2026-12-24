"""Remote-side collector for the immutable source6 precision-v2 batch."""
from __future__ import annotations
import json, math
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
rows=[]
for path in sorted(HERE.glob('case_*.json')):
    try: rows.append(json.loads(path.read_text()))
    except Exception: pass
counts=Counter(row.get('status','MISSING_STATUS') for row in rows)
complete=[r for r in rows if str(r.get('status','')).startswith('COMPLETED')]
audit={'observed_records':len(rows),'status_counts':dict(counts),'completed_records':len(complete),
       'all_completed_clock_exact':all(r.get('final_clock_exact') is True for r in complete),
       'all_completed_residuals_finite':all(math.isfinite(float(r.get('nh3_mass_residual_kg',float('nan')))) and math.isfinite(float(r.get('total_enthalpy_residual_J',float('nan')))) for r in complete),
       'scope':'Collector only; retained withheld/numerical failures are not converted to a physical conclusion.'}
(HERE/'collection_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
