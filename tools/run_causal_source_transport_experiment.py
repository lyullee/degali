"""Prefix-causal component tests, convergence and a withheld cold NH3 diagnostic."""
from __future__ import annotations
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import STUDY,TARGET,hashes,sha,write_json
NEW=STUDY/'results/ress_revision_20261023/causal_source_transport_candidate'
sys.path.insert(0,str(NEW))
from causal_transport import CausalSourceHistory,CausalFVTransport1D


def pulse():
    h=CausalSourceHistory()
    for t,q in ((0.,1.),(2.,0.),(10.,0.)):h.append(t,q,2*q,-100*q,1.)
    return h


def main():
    out=NEW/'verification';out.mkdir(exist_ok=False)
    protected={str(p):hashes(p) for p in (TARGET/'degadisx_pkg',TARGET/'strict_collector_pkg',
        TARGET/'strict_profile_pkg',STUDY/'results/ress_revision_20261023/strict_source_candidate/degadisx_pkg',
        STUDY/'vendor',STUDY/'src',STUDY/'tools')}
    command=[sys.executable,'-B','-m','pytest',str(NEW/'test_causal_transport.py'),'-q','-p','no:cacheprovider']
    test=subprocess.run(command,capture_output=True,text=True,cwd=NEW,timeout=60)
    (out/'pytest.log').write_text(test.stdout+test.stderr,encoding='utf-8');assert test.returncode==0,test.stdout
    spatial=[]
    for cells in (40,80,160,320):
        m=CausalFVTransport1D(pulse(),length_m=20.,cells=cells,max_step_s=.005)
        s=m.advance(8.);edges=np.linspace(0.,20.,cells+1)
        exact=np.maximum(0.,np.minimum(edges[1:],8.)-np.maximum(edges[:-1],6.))
        spatial.append(dict(cells=cells,dx_m=m.dx,l1_mass_error_kg=float(np.sum(abs(s['line_inventories'][0]*m.dx-exact))),
            balance_residual=s['balance_residual'].tolist()))
    def solve(dt):return CausalFVTransport1D(pulse(),length_m=20.,cells=40,max_step_s=dt).advance(8.)
    ref=solve(.003125);temporal=[]
    for dt in (.2,.1,.05):
        s=solve(dt);temporal.append(dict(max_step_s=dt,
            l2_difference_from_semidiscrete_reference=float(np.linalg.norm(s['line_inventories']-ref['line_inventories']))))
    assert all(spatial[i+1]['l1_mass_error_kg']<spatial[i]['l1_mass_error_kg'] for i in range(len(spatial)-1))
    assert all(temporal[i+1]['l2_difference_from_semidiscrete_reference']<temporal[i]['l2_difference_from_semidiscrete_reference'] for i in range(2))
    source=STUDY/'results/ress_revision_20261023/source_history_comparison/cold/rectangle_peak.npz'
    template=source.parent/'rectangle_peak/case_template.json'
    case=json.loads(template.read_text(encoding='utf-8'));z=np.load(source);end=30.
    knots=np.unique(np.r_[0.,z['time'][(z['time']>0)&(z['time']<end)],end])
    nodes,weights=leggauss(16);reference=np.zeros(3)
    for a,b in zip(knots[:-1],knots[1:]):
        t=(a+b)/2+(b-a)/2*nodes
        q=np.interp(t,z['time'],z['rate']);w=np.interp(t,z['time'],z['wc']);h=np.interp(t,z['time'],z['enthalpy'])
        reference+=(b-a)/2*np.array([weights@q,weights@(q/w),weights@(q*h/w)])
    nh3=[]
    for step in (.5,.25,.125,.0625):
        times=np.unique(np.r_[np.arange(0.,end,step),knots]);history=CausalSourceHistory()
        for t in times:
            q=float(np.interp(t,z['time'],z['rate']));wc=float(np.interp(t,z['time'],z['wc']))
            h=float(np.interp(t,z['time'],z['enthalpy']))
            history.append(float(t),q,q/wc,q*h/wc,case['u0'])
        model=CausalFVTransport1D(history,length_m=1000.,cells=400,max_step_s=.05)
        s=model.advance(end)
        nh3.append(dict(source_sample_step_s=step,source_interpolation='left hold, not original linear arm',
            modeled_inflow=s['inflow'].tolist(),reference_piecewise_linear_integrals=reference.tolist(),
            relative_inflow_difference=(abs(s['inflow']-reference)/abs(reference)).tolist(),
            conservation_residual=s['balance_residual'].tolist(),
            passive_travel_clock_m=s['clock_displacement_m'],
            runtime_physics_scope='source-supplied line mass/enthalpy, not 3D concentration or temperature'))
    max_temperature_deficit=case['ambient']['tamb']-float(np.min(z['temp']))
    # Native ambient density from the frozen handoff, not a new gas-property model.
    h=json.loads((TARGET/'finite_cloud_cold_rectangle_peak_frozen/audit.json').read_text(encoding='utf-8'))['source_handoff']
    density_ratio=float(np.max(z['rho'])/h['rhoa'])
    assert all(hashes(Path(p))==v for p,v in protected.items())
    snapshot=out/'source_snapshot';snapshot.mkdir()
    files=[NEW/'causal_transport.py',NEW/'test_causal_transport.py',Path(__file__)]
    for p in files:
        import shutil
        shutil.copy2(p,snapshot/p.name)
    write_json(out/'manifest.json',dict(status='CAUSAL_SOURCE_OPERATOR_AND_PRESCRIBED_TRANSPORT_COMPONENTS_ONLY',
        tests_command=command,tests_returncode=test.returncode,source_hashes={str(p):sha(p) for p in files},
        spatial_convergence=spatial,temporal_convergence=temporal,cold_NH3_prefix_diagnostics=nh3,
        cold_source_sha256=sha(source),cold_template_sha256=sha(template),
        nh3_applicability=dict(status='WITHHELD_FOR_COLD_DENSE_NH3',source_to_ambient_density_ratio=density_ratio,
            maximum_source_temperature_deficit_K=max_temperature_deficit,
            reason='prescribed velocity and passive scalar enthalpy omit buoyancy, entrainment, thermal/EOS and pool dynamics'),
        component_prefix_causality_tested=True,native_full_chain_prefix_causality_achieved=False,
        original_source_arm_replaced=False,original_full_event_integrals_claimed=False,
        native_source_formation_made_causal=False,dense_nh3_tail_achieved=False,
        absolute_concentration_or_dose_approved=False,protected_source_hashes=protected,protected_sources_unchanged=True))
    print(test.stdout.strip());print('Spatial errors',[s['l1_mass_error_kg'] for s in spatial])
    print('Temporal differences',[s['l2_difference_from_semidiscrete_reference'] for s in temporal])
    print('NH3 source density ratio',density_ratio,'temperature deficit',max_temperature_deficit)


if __name__=='__main__':main()
