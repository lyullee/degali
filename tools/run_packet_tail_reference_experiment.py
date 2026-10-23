"""New conservative reference-model tests; existing solver candidates untouched."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
from scipy.integrate import quad

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
EXPERIMENT=STUDY/'results/ress_revision_20261023/conservative_packet_tail_experiment'
OLD=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'
sys.path.insert(0,str(EXPERIMENT))
from packet_transport import ADEConfig,ConservativeADEPackets,NativeShapedMassPacket,SourceSchedule,finite_rectangle_line_density,global_post_stop_tail_bound


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def files(folder,suffix=None):
    return {str(p.relative_to(folder)):sha(p) for p in folder.rglob('*') if p.is_file()
            and '__pycache__' not in p.parts and p.suffix!='.pyc' and (suffix is None or p.suffix==suffix)}
def dump(path,value):path.write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def main():
    out=EXPERIMENT/'verification';out.mkdir(exist_ok=False)
    old_code=files(OLD,'.py')
    protected={key:files(STUDY/key) for key in ('vendor','src','tools')}
    started=time.perf_counter()
    command=[sys.executable,'-B','-m','pytest',str(EXPERIMENT/'test_packet_transport.py'),'-q','-p','no:cacheprovider']
    test=subprocess.run(command,cwd=EXPERIMENT,capture_output=True,text=True,timeout=60)
    (out/'pytest.log').write_text(test.stdout+test.stderr,encoding='utf-8')
    assert test.returncode==0,test.stdout+test.stderr
    source=SourceSchedule((0.,30.),(2.,2.),'prescribed_stop')
    config=ADEConfig(1.,(2.,.5,.5),(.5,.5,.5),(0.,0.,1.))
    def model(step=2.,order=4):return ConservativeADEPackets(source,config,max_step_s=step,order=order)
    mass=[]
    for t in (.1,10.,30.,100.,7200.):
        value=model().box_mass(t,(-np.inf,-np.inf,0.),(np.inf,np.inf,np.inf))
        expected=source.emitted_mass(t)
        mass.append(dict(time_s=t,model_mass_kg=value,exact_emitted_mass_kg=expected,
                         absolute_error_kg=abs(value-expected)))
    exact=finite_rectangle_line_density(40.,100.,duration_s=30.,rate_kg_s=2.,velocity=1.,diffusivity=2.,sigma0_m=.5)
    source_refinement=[]
    for step in (12.,6.,3.,1.5):
        value=float(model(step,2).line_density(100.,[40.])[0])
        source_refinement.append(dict(max_source_cell_s=step,line_density_kg_m=value,
            exact_solution_kg_m=exact,absolute_error=abs(value-exact),relative_error=abs(value-exact)/exact))
    pulse=ConservativeADEPackets(SourceSchedule((0.,.01),(100.,100.),'prescribed_stop'),config,order=2)
    s=np.sqrt(np.array(config.initial_sigma_m)**2+20*np.array(config.diffusivity_m2_s))
    lo=np.array([10-5*s[0],-5*s[1],0.]);hi=np.array([10+5*s[0],5*s[1],1+5*s[2]])
    box=pulse.box_mass(10.,lo,hi);spatial=[]
    for n in (6,12,24):
        edges=[np.linspace(a,b,n+1) for a,b in zip(lo,hi)];axes=[(e[:-1]+e[1:])/2 for e in edges]
        xyz=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
        estimate=float(pulse.concentration(10.,xyz)['concentration_kg_m3'].sum()*np.prod((hi-lo)/n))
        spatial.append(dict(cells_each_axis=n,numerical_box_mass_kg=estimate,exact_box_mass_kg=box,absolute_error_kg=abs(estimate-box)))
    time_model=ConservativeADEPackets(SourceSchedule((0.,10.),(1.,1.),'prescribed_stop'),config,max_step_s=.5,order=4)
    reference=quad(lambda t:time_model.concentration(t,[[20.,0.,1.]])['concentration_kg_m3'][0],
                   0.,200.,points=[10.],epsabs=1e-10,epsrel=1e-8)[0]
    temporal=[]
    for dt in (8.,4.,2.):
        t=np.unique(np.r_[np.arange(0.,200.,dt),10.,200.])
        c=[time_model.concentration(v,[[20.,0.,1.]])['concentration_kg_m3'][0] for v in t]
        value=float(np.trapezoid(c,t))
        temporal.append(dict(sample_dt_s=dt,receptor_time_integral_kg_s_m3=value,
            independent_time_quadrature=reference,absolute_error=abs(value-reference)))
    points=[[100.,0.,1.],[500.,0.,1.],[7150.,0.,1.]];late=[]
    for t in (10.,30.,100.,600.,7200.,10000.):
        r=model().concentration(t,points)
        late.append(dict(time_s=t,points_xyz_m=points,concentration_kg_m3=r['concentration_kg_m3'].tolist(),
            log_concentration_kg_m3=[float(v) if np.isfinite(v) else None for v in r['log_concentration_kg_m3']],
            floating_underflow=r['numerical_underflow'].tolist(),status=r['status']))
    native=NativeShapedMassPacket(10.,5.,3.,2.,1.,1.5,1.2)
    source_after={key:files(STUDY/key) for key in ('vendor','src','tools')}
    assert files(OLD,'.py')==old_code,'An existing candidate source file changed during this run'
    assert source_after==protected,'A live protected file changed during this run; inspect before accepting'
    snapshot=out/'code_snapshot';snapshot.mkdir()
    for path in (EXPERIMENT/'packet_transport.py',EXPERIMENT/'test_packet_transport.py',Path(__file__)):
        shutil.copy2(path,snapshot/path.name)
    report=dict(schema='new-linear-ADE-packet-reference/2026-10-23',
        status='MANUFACTURED_SOLUTION_VERIFIED_NOT_NH3_VALIDATED',
        not_DEGADIS=True,not_a_drop_in_transport_patch=True,
        constant_wind_m_s=1.,diffusivity_m2_s=[2.,.5,.5],gaussian_source_sigma_m=[.5,.5,.5],
        source='manufactured 2 kg/s over 0..30 s, prescribed mathematical stop; not a physical leak termination proof',
        mass_audit=mass,source_quadrature_refinement=source_refinement,spatial_refinement=spatial,
        receptor_time_refinement=temporal,finite_source_7200_support=late,
        model_only_tail_upper_bound=global_post_stop_tail_bound(7200.,source_stop_s=30.,total_mass_kg=60.,diffusivity_m2_s=(2.,.5,.5)),
        native_shaped_snapshot=dict(mass_kg=10.,normalization_integrals=list(native.transverse_integrals),
            centre_concentration_kg_m3=float(native.concentration([[5.,0.,0.]])[0]),
            time_evolution_implemented=False,native_original_centre_concentration_preserved=False),
        tests_command=command,test_returncode=test.returncode,
        code_snapshot_sha256=files(snapshot),existing_candidate_source_hashes_unchanged=True,
        original_vendor_src_tools_hashes_unchanged=True,protected_candidate_source_before=old_code,
        protected_live_source_before=protected,
        physical_validation=False,nh3_tail_qualified=False,assessment_7200_risk_approved=False,
        manuscript_approval=False,elapsed_s=time.perf_counter()-started,
        tooling_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip())
    dump(out/'manifest.json',report)
    print(test.stdout.strip())
    print('Mass errors',max(r['absolute_error_kg'] for r in mass))
    print('Final source quadrature relative error',source_refinement[-1]['relative_error'])
    print('PASS: new reference model verified; existing solver candidates unchanged')


if __name__=='__main__':main()
