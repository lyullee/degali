"""Freeze finite-clock native source causality, budgets and convergence evidence."""
from __future__ import annotations
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from run_causal_native_source_experiment import NEW,load_case,CausalNativeSource,serialize
from verify_degadis_tail_candidate import STUDY,TARGET,hashes,sha,write_json


def independent_primary_integrals(case,end):
    source=case.source;n,w=leggauss(32)
    edges=np.unique(np.r_[0.,source.time[(source.time>0)&(source.time<end)],end]);total=np.zeros(4)
    for a,b in zip(edges[:-1],edges[1:]):
        t=(a+b)/2+(b-a)/2*n
        q=np.interp(t,source.time,source.rate);wc=np.interp(t,source.time,source.wc);h=np.interp(t,source.time,source.enthalpy)
        total+=(b-a)/2*np.array([w@(q/wc),w@q,w@(q*(1/wc-1)/(1+case.ambient.humid)),w@(q*h/wc)])
    return total


def main():
    out=NEW/'verification_final';out.mkdir(exist_ok=False);start=time.perf_counter()
    parent=STUDY/'results/ress_revision_20261023/strict_source_candidate/degadisx_pkg'
    protected={str(p):hashes(p) for p in (TARGET/'degadisx_pkg',TARGET/'strict_collector_pkg',TARGET/'strict_profile_pkg',
        parent,STUDY/'vendor',STUDY/'src',STUDY/'tools')}
    a,b=hashes(parent),hashes(NEW/'degadisx_pkg')
    changed=sorted(p for p in a if a[p]!=b[p]);assert changed==['degadisx/core/blanket.py','degadisx/core/thermo.py']
    cmd=[sys.executable,'-B','-m','pytest',str(NEW/'test_causal_native_source.py'),'-vv','-p','no:cacheprovider']
    tests=subprocess.run(cmd,capture_output=True,text=True,cwd=NEW,timeout=60)
    (out/'pytest.log').write_text(tests.stdout+tests.stderr,encoding='utf-8');assert tests.returncode==0,tests.stdout
    # Default parent API still has no new context flags, so it must reproduce
    # arrays exactly. The NEW finite-clock API is deliberately a different path.
    parity=[];env=os.environ.copy();env.pop('PYTHONPATH',None);env['PYTHONDONTWRITEBYTECODE']='1'
    for variant in ('default_explicit','default_variable_state'):
        results=[]
        for label,package in (('parent',parent),('candidate',NEW/'degadisx_pkg')):
            dest=out/f'{label}_{variant}.json'
            command=[sys.executable,'-B',str(ROOT/'tools/verify_degadis_tail_candidate.py'),'--worker',str(package),
                '--output',str(dest),'--variant',variant]
            proc=subprocess.run(command,capture_output=True,text=True,cwd=NEW,env=env,timeout=60)
            (out/f'{label}_{variant}.log').write_text(proc.stdout+proc.stderr,encoding='utf-8');assert proc.returncode==0
            results.append(np.load(dest.with_suffix('.npz')))
        x,y=results;assert set(x.files)==set(y.files) and all(np.array_equal(x[k],y[k],equal_nan=True) for k in x.files)
        parity.append(dict(variant=variant,legacy_default_arrays_bitwise_identical=True))
    # Actual cold source function is fixed; only maximum integration step changes.
    case,er1,inputs=load_case(True);convergence=[];runs=[]
    for step in (.4,.2,.1,.05,.025,.0125):
        run=CausalNativeSource(case,er1=er1,max_step_s=step);s=run.advance(30.)
        primary=independent_primary_integrals(case,30.)
        actual=np.array([s['ledger'][k] for k in ('primary_mixture','primary_NH3','primary_dry_air','primary_enthalpy')])
        convergence.append(dict(max_step_s=step,state=s['state'].tolist(),out_NH3_kg=s['ledger']['out_NH3'],
            ledger_balance_residual=s['balance_residual'].tolist(),independent_primary_integrals=primary.tolist(),
            relative_primary_integral_error=(abs(actual-primary)/np.maximum(abs(primary),1.)).tolist()))
        runs.append(s)
    reference=runs[-1]['state'];scale=np.maximum(abs(reference),1.)
    for r in convergence:r['scaled_max_state_difference_from_dt_0p0125']=float(np.max(abs(np.asarray(r['state'])-reference)/scale))
    errors=[r['scaled_max_state_difference_from_dt_0p0125'] for r in convergence[:-1]]
    assert all(errors[i+1]<errors[i] for i in range(len(errors)-1))
    sys.path.insert(0,str(NEW));from test_causal_native_source import pair
    left,right,e=pair();x=CausalNativeSource(left,er1=e);y=CausalNativeSource(right,er1=e);prefix=[]
    for t in (1.,5.,10.):
        p,q=x.advance(t),y.advance(t)
        assert np.array_equal(p['state'],q['state']) and np.array_equal(p['raw_records'],q['raw_records']) and p['ledger']==q['ledger']
        prefix.append(dict(time_s=t,state_identical=True,raw_identical=True,ledger_identical=True,
            handoff_identical=p['latest_handoff']==q['latest_handoff'],raw_rows=len(p['raw_records']),future_query_count=p['future_queries']))
    actual=[]
    for tag in ('cold_rectangle_current_version_30','cold_physical_current_version_30','cold_physical_conservative_drain','cold_physical_7200_source_only'):
        path=NEW/tag/'audit.json';record=json.loads(path.read_text(encoding='utf-8'))
        assert record['model_sha256']==sha(NEW/'causal_native_source.py')
        actual.append(dict(path=str(path),sha256=sha(path),status=record['status'],
            final_model_version=record['model_sha256']==sha(NEW/'causal_native_source.py'),
            until_s=record['requested_until_s'],result=record['result'],elapsed_s=record['elapsed_s']))
    assert all(hashes(Path(p))==v for p,v in protected.items())
    files=list((NEW/'degadisx_pkg').rglob('*.py'))+[NEW/'causal_native_source.py',NEW/'test_causal_native_source.py',
        ROOT/'tools/run_causal_native_source_experiment.py',Path(__file__)]
    snapshots={}
    for i,p in enumerate(files):
        dest=out/'source_snapshot'/str(i)/p.name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,dest)
        snapshots[str(p)]=dict(sha256=sha(p),snapshot=str(dest))
    write_json(out/'manifest.json',dict(status='NATIVE_DENSE_SOURCE_PREFIX_IMPLEMENTED_NOT_FULL_DENSE_TRANSPORT',
        tests_command=cmd,tests_returncode=tests.returncode,legacy_default_parity=parity,
        prefix_causality=prefix,time_convergence=convergence,actual_cold_cases=actual,
        parent_package=str(parent),parent_hashes=a,candidate_package_hashes=b,changed_native_files=changed,
        source_snapshot=snapshots,protected_source_hashes=protected,protected_sources_unchanged=True,
        primary_input_hashes=inputs,native_gravity_front_entrainment_thermal_closures_used=True,
        source_seed_mass_added=False,global_tend_grid_used=False,future_restart_search_used=False,
        future_radius_query_used=False,global_ALEPH_used_for_handoff=False,
        local_velocity_scope='profile-weighted current wind at source section, not downstream dense momentum',
        native_legacy_driver_equivalent=False,conservative_energy_extension=True,
        finite_drain_packets_must_be_consumed_downstream=True,
        conditional_on_identical_primary_forcing_prefix=True,
        upstream_primary_source_generator_causality_independently_validated=False,
        full_dense_source_to_receptor_causality_achieved=False,
        field_concentration_dose_or_7200_tail_qualified=False,
        elapsed_s=time.perf_counter()-start))
    print(tests.stdout.strip());print('State convergence',errors);print('DEFAULT PARITY',parity)
    print('Protected sources unchanged; native dense source only, not full transport')


if __name__=='__main__':main()
