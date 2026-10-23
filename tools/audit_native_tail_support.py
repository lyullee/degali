"""Isolated synthetic native-horizon experiment, never a research risk result."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
from types import ModuleType

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from degali.addons.native_tail_support import audit_native_time_support, finite_cloud_receptor_mass_concentration
from degali.core.atmosphere import stability_defaults
from degali.core.constants import RGAS
from degali.core.thermo import AmbientConditions,GasProperties
from degali.core.timesort import TimeSort
from degali.core.transient import TransientRun
from degali.io.inp import Case,SourceTable
from degali.run import _downwind,_er2,run_source
from scipy.integrate import quad


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def synthetic_case():
    """Finite SF6-like gas at ambient temperature, adiabatic mixing."""
    T=293.15;mw=146.06; pressure=1.
    yc=np.array([0.,.0001,.001,.01,.1,1.])
    rho=(28.96*(1-yc)+mw*yc)*pressure/(RGAS*T)
    cc=yc*mw*pressure/(RGAS*T)
    density=np.column_stack([yc,cc,rho,np.zeros(len(yc)),np.full(len(yc),T)])
    gas=GasProperties(name='SF6',mw=mw,temp=T,rho=float(rho[-1]),
        cpk=mw*600-33300,cpp=1.,ulc=.05,llc=1e-5,zzc=0.)
    ambient=AmbientConditions(tamb=T,pamb=pressure,humid=0.,tsurf=T,isofl=0,ihtfl=0,iwtfl=0)
    times=np.array([0.,1.,20.,20.1,21.1,22.1])
    n=len(times)
    source=SourceTable(time=times,rate=np.array([.2,.2,.2,.2,0.,0.]),
        radius=np.full(n,1.5),wc=np.ones(n),temp=np.full(n,T),fracv=np.zeros(n),
        enthalpy=np.zeros(n),rho=np.full(n,rho[-1]))
    stab=stability_defaults(.03,4,60.)
    return Case(titles=['synthetic finite adiabatic heavy gas','','',''],
        u0=2.,z0=10.,zr=.03,istab=4,oodist=3.,avtime=60.,indvel=1,rml=stab.rml,
        gas=gas,ambient=ambient,relhum=0.,yclow=1e-5,gmass0=0.,source=source,
        steady_state=False,density_table=None,stability=stab)


def native_run(horizon, nobs, *, run_class=TransientRun):
    started=time.perf_counter()
    src=run_source(synthetic_case(),backend='legacy')
    dw=_downwind(src,rebuild_table=False)
    er2=_er2(None)
    # Same settings in all arms; permit long spatial steps far downstream.
    er2.values.update(smxp=200.,smxg=500.)
    h=src.handoff()
    options=dict(nobs=nobs,oodist=src.case.oodist)
    if horizon is not None:
        options['profile_end_time_s']=horizon
    tr=run_class(dw,h,er2,src.vectors,**options)
    tr.hmrte=src.thermo.hmrte
    field=tr.run()
    sorter=TimeSort(field,sigxco=h['sigxco'],sigxp=h['sigxp'],sigxmd=h['sigxmd'],
        sigxfl=False,alpha1=src.alpha+1,gammaf=src.gammaf,table=src.thermo.table,
        gas=src.case.gas,ambient=src.thermo.ambient)
    support=audit_native_time_support(sorter,7200.)
    report=dict(horizon_s=horizon,nobs=nobs,runtime_s=time.perf_counter()-started,
        source_tend_s=float(h['tend']),primary_table_tend_s=src.case.source.tend,
        primary_mass_to_table_tend_kg=float(np.trapezoid(src.case.source.rate[:-2],src.case.source.time[:-2])),
        support_at_7200=support,observers=[dict(index=o.index,t0=o.t0,
            last_time_s=float(o.rows[-1,1]) if len(o.rows) else None,
            last_distance_m=float(o.rows[-1,0]) if len(o.rows) else None,
            termination=getattr(o,'profile_termination_reason',None),failure_type=o.failure_type,
            failure_stage=o.failure_stage,failure_message=o.failure_message,
            row_count=len(o.rows),rows_sha256=hashlib.sha256(o.rows.tobytes()).hexdigest()) for o in field.observers],
        settings=er2.values,finite_window_risk_qualified=False)
    print(json.dumps(report,ensure_ascii=False,allow_nan=False),flush=True)
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    study=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
    protected=[p for base in (study/'vendor',study/'src') for p in base.rglob('*.py')]
    before={str(p):sha(p) for p in protected}
    records=[]
    for horizon,nobs in ((None,3),(7200.,3),(7200.,5),(7200.,9)):
        r=native_run(horizon,nobs);records.append(r)
        (args.output/f'arm-{len(records)}.json').write_text(json.dumps(r,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    base_commit='8090aa183afa6402e5ca775434968fed42e3d504'
    baseline_source=subprocess.check_output(['git','show',base_commit+':src/degali/core/transient.py'],cwd=ROOT,text=True)
    baseline_module=ModuleType('degali.core._tail_support_frozen_baseline')
    baseline_module.__package__='degali.core'
    sys.modules[baseline_module.__name__]=baseline_module
    exec(compile(baseline_source,'frozen-baseline-transient.py','exec'),baseline_module.__dict__)
    old=native_run(None,3,run_class=baseline_module.TransientRun)
    legacy_parity=all(a['rows_sha256']==b['rows_sha256'] for a,b in zip(old['observers'],records[0]['observers']))
    after={str(p):sha(p) for p in protected}
    def cloud(left,right,n):
        a=np.zeros((n,11));a[:,0]=np.linspace(left,right,n);a[:,3]=2.;a[:,8]=3.
        return a
    def evaluate(a,targets,co=.1):
        return finite_cloud_receptor_mass_concentration(a,targets,sigxco=co,
            sigxp=1.,sigxmd=0.,complete_cloud=True,support_evidence_id='synthetic exact finite source boundaries')
    tail=evaluate(cloud(100.,120.,9),[95.])['concentration_kg_m3'][0]
    independent=quad(lambda s:2/(.1*s)*np.exp(-(95-s)**2/(2*(.1*s)**2))/np.sqrt(2*np.pi),100,120,epsabs=1e-12)[0]
    late=evaluate(cloud(7100.,7200.,17),[7090.,100.])
    dose_refinement=[]
    for dt,n in ((10.,5),(5.,9),(2.5,17)):
        t=np.arange(6800.,7500.+dt/2,dt)
        c=np.array([evaluate(cloud(s-100.,s,n),[7150.],co=.01)['concentration_kg_m3'][0] for s in t])
        dose_refinement.append(dict(dt_s=dt,profile_rows=n,integral_kg_s_m3=float(np.trapezoid(c,t))))
    files=['src/degali/core/transient.py','src/degali/run.py','src/degali/addons/native_tail_support.py',
           'tests/test_native_tail_support.py','tools/audit_native_tail_support.py']
    result=dict(schema='degali/native-tail-support-research/2026-10-23',
        base_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),
        physical_or_field_validation=False,assessment_7200_risk_approved=False,
        legacy_default_reference_commit=base_commit,legacy_default_rows_bitwise_identical=legacy_parity,
        no_missing_tail_assigned_zero=True,study_vendor_src_unchanged=before==after,
        protected_study_file_count=len(before),protected_study_hashes_before=before,
        protected_study_hashes_after=after,source_hashes={f:sha(ROOT/f) for f in files},
        synthetic_operator_checks=dict(outside_hull_mass_concentration_kg_m3=float(tail),
            independent_quad_kg_m3=float(independent),relative_quad_difference=float(abs(tail-independent)/independent),
            time_7200_receptors_m=[7090.,100.],time_7200_concentration_kg_m3=late['concentration_kg_m3'].tolist(),
            time_7200_status=late['status'].tolist(),time_and_profile_refinement=dose_refinement),
        native_experiments=records)
    (args.output/'audit.json').write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    print('study_vendor_src_unchanged',before==after,flush=True)


if __name__=='__main__':main()
