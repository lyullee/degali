"""Read-only native snapshot comparison against a NEW mass reconstruction."""
from __future__ import annotations
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT.parent.parent/'암모니아_혼소/07_위험성평가'
OLD=STUDY/'results/ress_revision_20261023/degadis_tail_candidate'
NEW=STUDY/'results/ress_revision_20261023/native_mass_sorter_experiment'
sys.path[:0]=[str(NEW),str(OLD/'strict_profile_pkg')]
from native_mass_sorter import ConservativeNativeMassSorter,represented_inventory
from degadisx.core.timesort import TimeSort


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def hashes(root):return {str(p.relative_to(root)):sha(p) for p in root.rglob('*.py') if '__pycache__' not in p.parts}


def main():
    out=NEW/'verification';out.mkdir(exist_ok=False)
    before=hashes(OLD);live={k:hashes(STUDY/k) for k in ('vendor','src','tools')}
    command=[sys.executable,'-B','-m','pytest',str(NEW/'test_native_mass_sorter.py'),'-q','-p','no:cacheprovider']
    test=subprocess.run(command,capture_output=True,text=True,cwd=NEW,timeout=60)
    (out/'pytest.log').write_text(test.stdout+test.stderr,encoding='utf-8');assert test.returncode==0,test.stdout
    folder=OLD/'finite_cloud_cold_rectangle_peak_frozen'
    a=json.loads((folder/'audit.json').read_text(encoding='utf-8'));h=a['source_handoff'];records=[];inputs={}
    for time in (120,300,500,7200):
        path=folder/f'raw_snapshot_{time}.npy';raw=np.load(path);inputs[str(path)]=sha(path)
        if len(raw)<3:continue
        alpha1=1+h['alpha'];base=represented_inventory(raw,alpha1=alpha1)
        legacy=TimeSort.__new__(TimeSort)
        legacy.sigxfl=True;legacy.sigxco=h['sigxco'];legacy.sigxp=h['sigxp'];legacy.sigxmd=h['sigxmd']
        corrected=raw.copy();legacy._correct_along_wind(corrected)
        native_record=represented_inventory(corrected,alpha1=alpha1,concentration_column=4)
        model=ConservativeNativeMassSorter(raw,snapshot_time_s=float(time),alpha1=alpha1,
            sigxco=h['sigxco'],sigxp=h['sigxp'],sigxmd=h['sigxmd'],max_cell_m=10.,quadrature_order=4)
        points=[[100.,0.,1.5],[200.,0.,1.5],[500.,0.,1.5]]
        result=model.concentration(points)
        records.append(dict(time_s=time,raw_rows=len(raw),input_represented_inventory_kg=base,
            native_corrected_record_inventory_kg=native_record,
            native_record_relative_inventory_change=(native_record-base)/base,
            new_reconstruction_all_space_inventory_kg=model.reconstructed_mass,
            new_inventory_relative_error=(model.reconstructed_mass-base)/base,
            new_point_diagnostic_kg_m3=result['diagnostic_concentration_kg_m3'].tolist(),
            source_event_inventory_complete=False,not_an_experimental_concentration_error=True))
    assert hashes(OLD)==before and all(hashes(STUDY/k)==v for k,v in live.items())
    result=dict(schema='native-record-mass-reconstruction-reference/2026-10-23',
        status='CONSERVATIVE_STORED_DOMAIN_RECONSTRUCTION_NOT_FULL_CLOUD_CERTIFICATE',
        records=records,input_sha256=inputs,policy_sha256=sha(NEW/'native_mass_sorter.py'),
        tests_returncode=test.returncode,tests_command=command,
        previous_candidates_unchanged=True,live_vendor_src_tools_unchanged=True,
        api='ConservativeNativeMassSorter(raw_rows, snapshot_time_s, alpha1, sigxco, sigxp, sigxmd)',
        changes=['source-normalized untruncated longitudinal kernel','source cross-section shape carried with mass',
                 'continuous unspread region below sigxmd','only represented inventory is conserved'],
        existing_receptor_histories_need_recalculation_if_adopted=True,
        source_collection_profile_caches_reusable_if_inputs_and_package_hashes_unchanged=True,
        dense_nh3_tail_achieved=False,future_history_dependence_resolved=False,
        manuscript_approval=False,driver_sha256=sha(Path(__file__)))
    (out/'manifest.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(test.stdout.strip())
    for r in records:print(r['time_s'],'native record inventory change',r['native_record_relative_inventory_change'],
                          'new represented mass error',r['new_inventory_relative_error'])


if __name__=='__main__':main()
