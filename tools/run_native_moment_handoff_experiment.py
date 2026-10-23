"""Native geometry handoff feasibility, NOT dense NH3 tail validation."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import argparse

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
OLD=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'
EXPERIMENT=STUDY/'results/ress_revision_20261023/conservative_packet_tail_experiment'
sys.path.insert(0,str(EXPERIMENT))
from packet_transport import NativeShapedMassPacket
from native_moment_handoff import NativeToPassiveHandoff,native_shape_moments


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def hashes(folder):return {str(p.relative_to(folder)):sha(p) for p in folder.rglob('*.py') if '__pycache__' not in p.parts}
def dump(path,data):path.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tag',default='moment_verification')
    args=parser.parse_args()
    if Path(args.tag).name!=args.tag or args.tag in ('.','..'):raise ValueError('single output name needed')
    out=EXPERIMENT/args.tag;out.mkdir(exist_ok=False)
    old=hashes(OLD);protected={k:hashes(STUDY/k) for k in ('vendor','src','tools')}
    source=OLD/'finite_cloud_cold_rectangle_peak_frozen'
    snapshot=source/'raw_snapshot_500.npy';auditfile=source/'audit.json'
    audit=json.loads(auditfile.read_text(encoding='utf-8'));h=audit['source_handoff']
    a=np.load(snapshot);i=len(a)//2;r=a[i]
    assert r[0]-r[1]>h['sigxmd']
    sx=h['sigxco']*(r[0]-r[1])**h['sigxp']
    # ONLY A UNIT-MASS GEOMETRY TEST. Native row does not supply kg inventory.
    packet=NativeShapedMassPacket(1.,float(r[0]),float(sx),float(r[10]),float(r[9]),float(r[8]),1+h['alpha'])
    clock=500.;age=((r[0]-h['oodist']+h['rmax'])**(1/(1+h['alpha'])))/h['aleph']
    t0=clock-age
    velocity=(1+h['alpha'])*h['aleph']**(1+h['alpha'])*age**h['alpha']
    exact=native_shape_moments(packet);refinements=[]
    for order in (8,16,32,64):
        bridge=NativeToPassiveHandoff(packet,clock,float(velocity),(.5,.2,.1),quadrature_order=order)
        m=bridge.quadrature_moments(clock)
        refinements.append(dict(order=order,mass_kg=m['mass_kg'],
            relative_initial_mean_z_error=abs(m['initial_mean_z_m']-exact['mean_z_m'])/exact['mean_z_m'],
            relative_initial_second_z_error=abs(m['initial_second_z_m2']-(exact['variance_z_m2']+exact['mean_z_m']**2))/(exact['variance_z_m2']+exact['mean_z_m']**2),
            relative_initial_y_variance_error=abs(m['variance_y_m2']-exact['variance_y_m2'])/exact['variance_y_m2']))
    bridge=NativeToPassiveHandoff(packet,clock,float(velocity),(.5,.2,.1),quadrature_order=64)
    mass_checks=[dict(time_s=t,mass_kg=bridge.box_mass(t,(-np.inf,-np.inf,0.),(np.inf,np.inf,np.inf))) for t in (501.,600.,7200.)]
    native_x_7200=h['oodist']+(h['aleph']*(7200-t0))**(1+h['alpha'])-h['rmax']
    passive_x_7200=packet.centre_x_m+velocity*(7200-clock)
    testfiles=[EXPERIMENT/'test_packet_transport.py',EXPERIMENT/'test_native_moment_handoff.py']
    command=[sys.executable,'-B','-m','pytest',*map(str,testfiles),'-q','-p','no:cacheprovider']
    test=subprocess.run(command,capture_output=True,text=True,cwd=EXPERIMENT,timeout=60)
    (out/'pytest.log').write_text(test.stdout+test.stderr,encoding='utf-8')
    assert test.returncode==0,test.stdout+test.stderr
    assert hashes(OLD)==old and all(hashes(STUDY/k)==v for k,v in protected.items())
    code=out/'code_snapshot';code.mkdir()
    for p in (EXPERIMENT/'native_moment_handoff.py',EXPERIMENT/'test_native_moment_handoff.py',Path(__file__)):
        shutil.copy2(p,code/p.name)
    cv2=exact['variance_z_m2']/exact['mean_z_m']**2
    result=dict(schema='native-moment-to-new-passive-reference-feasibility/2026-10-23',
        status='MASS_AND_GEOMETRY_HANDOFF_TESTED_DENSE_GAS_TAIL_NOT_ACHIEVED',
        native_input_sha256={str(p):sha(p) for p in (snapshot,auditfile)},native_row_index=i,
        transferred_inventory='synthetic 1 kg, NOT inferred from cc or erate; no NH3 concentration claim',
        native_geometry=dict(centre_x_m=packet.centre_x_m,sigma_x_m=packet.sigma_x_m,
            half_core_width_m=packet.half_core_width_m,sigma_y_m=packet.sigma_y_m,depth_m=packet.depth_m,
            alpha1=packet.alpha1,advection_velocity_m_s=float(velocity)),
        native_state_not_advanced=dict(rho_kg_m3=float(r[5]),temperature_k=float(r[7]),gamma=float(r[6]),
            state_type='computed native centreline, not packet-mean mixture state'),
        exact_shape_moments=exact,spatial_quadrature_refinement=refinements,mass_checks=mass_checks,
        single_reflected_Gaussian_cv2_limit=math.pi/2-1,native_vertical_cv2=cv2,
        single_reflected_Gaussian_cannot_match_both_z_moments=bool(cv2>math.pi/2-1),
        advection_change_diagnostic=dict(native_kinematic_x_at_7200_m=float(native_x_7200),
            frozen_handoff_velocity_x_at_7200_m=float(passive_x_7200),
            difference_m=float(passive_x_7200-native_x_7200),not_a_concentration_error_metric=True),
        diffusion_ownership='native initial shape once; only post-handoff time in new passive increments',
        concentration_method='continuous initial-shape convolution; spatial quadrature is optional and must be refined',
        entrainment_ownership='no post-handoff carrier-air closure; not a solved entrainment model',
        original_candidate_sources_unchanged=True,original_live_sources_unchanged=True,
        code_snapshot_sha256=hashes(code),tests_command=command,test_returncode=test.returncode,
        missing_physics=['gravity spreading and variable-density momentum','carrier-air entrainment and buoyancy feedback',
            'water and heat coupling','ground heat transfer','pool evaporation and finite carrier-energy handoff'],
        dense_nh3_tail_achieved=False,physical_validation=False,assessment_7200_dense_gas_comparison_approved=False,
        manuscript_approved=False)
    dump(out/'manifest.json',result)
    print(test.stdout.strip())
    print('native vertical CV^2',cv2,'single folded-Gaussian maximum',math.pi/2-1)
    print('PASS: conservative shape handoff prototype only; dense NH3 tail NOT achieved')


if __name__=='__main__':main()
