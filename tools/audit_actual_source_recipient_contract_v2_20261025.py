"""Actual-source, one-bin v2 energy-contract audit; no recipient solver call."""
from __future__ import annotations
import hashlib,json,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];SOURCE=Path(r'C:\Users\lyul\Desktop\DocuData\암모니아_혼소\07_위험성평가');OUT=ROOT/'outputs'/'actual-source-recipient-contract-v2-20261025'
sys.path[:0]=[str(ROOT/'candidates'/'nh3_finite_carrier_cohort_20261025'),str(SOURCE/'tools')]
from conservative_flash_partition_20261025 import partition
from check_conservative_flash_partition_20261025 import packet
from saturated_entry_finite_carrier_reference import SaturatedEntryFiniteCarrierReference
from actual_source_cohort_recipient_contract import ActualFlashBin,RecipientCapabilities,CohortRecipientContractError
from actual_source_cohort_recipient_contract_v2 import make_unqualified_recipient_packet_v2
def main():
 OUT.mkdir(parents=True,exist_ok=False)
 path=SOURCE/'results'/'ress_revision_20261024'/'structured_implicit_600s_20261025'/'cold_D100_fine_bins.npz'
 with np.load(path) as z:
  edges=z['edges_s'].tolist();p=packet(edges,z['ammonia_mass_kg'].tolist(),z['stagnation_energy_J'].tolist())
 row=partition(p,pressure_Pa=101325.,liquid_capture_fraction=.5,remaining_kinetic_J_kg=0.)['bins'][0]
 result_path=ROOT/'outputs'/'nurion-actual-primary-finite-carrier-bounded-integrator-20261025'/'snapshot_a03'/'case_0003.json';result=json.loads(result_path.read_text())
 d=200e-6;scaffold=SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.,diameter_m=d,dry_air_mass_kg=1e-12,gas_temperature_K=300.);m0=scaffold.initial_liquid_mass_kg;primary=m0*row['vapour_kg']/row['entrained_liquid_kg']
 model=SaturatedEntryFiniteCarrierReference(pressure_Pa=101325.,diameter_m=d,dry_air_mass_kg=20.*m0,gas_temperature_K=300.,initial_primary_vapour_nh3_mass_kg=primary,initial_primary_vapour_enthalpy_J=primary*row['vapour_enthalpy_J']/row['vapour_kg'])
 source=ActualFlashBin('cold_D100_fine_bins',0,edges[0],edges[1],row['vapour_kg']+row['entrained_liquid_kg']+row['captured_liquid_kg'],row['static_enthalpy_J']+row['kinetic_J'],row['vapour_kg'],row['vapour_enthalpy_J'],row['entrained_liquid_kg'],row['entrained_liquid_enthalpy_J'],row['captured_liquid_kg'],row['captured_liquid_enthalpy_J'],row['kinetic_J'])
 caps=RecipientCapabilities(True,True,True,True,True,True);evaluation=(edges[0]+edges[1])/2+result['tail']['liquid_extinction_time_s']
 good=make_unqualified_recipient_packet_v2(source=source,model=model,cohort_result=result,explicit_air_allocation_id='actual-source-bin0-air-ratio20',explicit_primary_allocation_id='actual-flash-primary-per-unit',evaluation_time_s=evaluation,internal_latent_transfer_diagnostic_J=None,capabilities=caps)
 assert good['status']=='UNQUALIFIED_ENERGY_CLOSED_RECIPIENT_PACKET_READY_FOR_CAPABILITY_NEGOTIATION'
 try:make_unqualified_recipient_packet_v2(source=ActualFlashBin(**{**source.__dict__,'stagnation_energy_J':source.stagnation_energy_J+1.}),model=model,cohort_result=result,explicit_air_allocation_id='actual-source-bin0-air-ratio20',explicit_primary_allocation_id='actual-flash-primary-per-unit',evaluation_time_s=evaluation,internal_latent_transfer_diagnostic_J=None,capabilities=caps)
 except CohortRecipientContractError as exc:perturbation_rejected=str(exc)
 else:raise AssertionError('actual source stagnation-energy perturbation was accepted')
 audit={'status':'ACTUAL_SOURCE_ONE_BIN_ENERGY_CONTRACT_AUDITED_NOT_RECIPIENT_QUALIFIED','source_file':str(path),'source_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'bounded_result_file':str(result_path),'bounded_result_sha256':hashlib.sha256(result_path.read_bytes()).hexdigest(),'source_bin_index':0,'source_generation_interval_s':[edges[0],edges[1]],'evaluation_time_s':evaluation,'packet_status':good['status'],'source_stagnation_energy_residual_J':good['source_energy']['source_stagnation_energy_residual_J'],'cohort_initial_reference_enthalpy_J':good['cohort_initial_reference_enthalpy_J'],'recipient_phase_reference_enthalpy_J':good['recipient_phase_reference_enthalpy_J'],'phase_reference_difference_J':good['cohort_initial_reference_enthalpy_J']-good['recipient_phase_reference_enthalpy_J'],'actual_source_stagnation_plus_1J_rejection':perturbation_rejected,'latent_diagnostic_present':False,'latent_diagnostic_in_energy_sum':good['latent_diagnostic_included_in_source_or_recipient_energy_sum'],'source_kinetic_energy_pending_resolution_J':good['source_kinetic_energy_J_pending_resolution'],'carrier_air_mass_predicted':False,'recipient_qualified':False,'physical_validation':False,'scope':'One actual source-bin accounting audit only; no recipient solver call, field validation, or 600 s cohort result.'}
 (OUT/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
