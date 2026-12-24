"""Contract, energy-reference, derivative and pure-EOS diagnostics for v29."""
from __future__ import annotations
from dataclasses import asdict
import json
from pathlib import Path
import CoolProp.CoolProp as CP
from nasa_gas_energy import ContractError, Input, MW, RU, fingerprint, nasa_molar, properties
ROOT=Path(__file__).resolve().parent

def pure_compare():
    rows=[]; tref=293.15
    for T,p in ((240.15,50000.),(293.15,101325.),(350.,250000.),(400.,500000.)):
        phase=CP.PhaseSI("T",T,"P",p,"Ammonia")
        if phase not in ("gas","supercritical_gas"): rows.append({"T_K":T,"P_Pa":p,"status":"WITHHELD_NON_GAS_HEOS","phase":phase}); continue
        cp_n,h_n=nasa_molar("NH3",T); _,href_n=nasa_molar("NH3",tref); cp_n/=MW["NH3"]; h_n=(h_n-href_n)/MW["NH3"]
        cp_e=CP.PropsSI("Cpmass","T",T,"P",p,"Ammonia"); h_e=CP.PropsSI("Hmass","T",T,"P",p,"Ammonia")-CP.PropsSI("Hmass","T",tref,"P",p,"Ammonia"); rho_e=CP.PropsSI("Dmass","T",T,"P",p,"Ammonia"); rho_i=p/(RU/MW["NH3"]*T)
        rows.append({"T_K":T,"P_Pa":p,"status":"GAS_REFERENCE_COMPARISON","phase":phase,"rho_relative_difference":abs(rho_i-rho_e)/rho_e,"cp_relative_difference":abs(cp_n-cp_e)/cp_e,"h_increment_relative_difference":None if abs(h_e)<1e-9 else abs(h_n-h_e)/abs(h_e)})
    return rows
def derivative_check():
    rows=[]; dT=.01
    for T in (240.15,293.15,400.):
      for y in (0.,.1,.9,1.):
        q=properties(Input(T,101325.,y)); lo=properties(Input(T-dT,101325.,y)); hi=properties(Input(T+dT,101325.,y)); dh=(hi.h_flow_j_kg-lo.h_flow_j_kg)/(2*dT); du=(hi.u_stored_j_kg-lo.u_stored_j_kg)/(2*dT)
        rows.append({"T_K":T,"y_NH3":y,"cp_dh_absolute_error":abs(q.cp_j_kg_k-dh),"cv_du_absolute_error":abs(q.cv_j_kg_k-du),"cp_minus_cv_minus_R_absolute_error":abs(q.cp_j_kg_k-q.cv_j_kg_k-q.R_j_kg_k),"h_minus_u_minus_p_over_rho_absolute_error":abs(q.h_flow_j_kg-q.u_stored_j_kg-q.pressure_pa/q.rho_kg_m3)})
    return rows
def reference_invariance():
    q1=properties(Input(240.15,101325.,.3));q2=properties(Input(293.15,101325.,.3));shift=.3*1e6+.7*(-3e5)
    closed=(q2.u_stored_j_kg-q1.u_stored_j_kg); closed_shift=(q2.u_stored_j_kg+shift)-(q1.u_stored_j_kg+shift)
    # Open CV: Min=2, Mout=1, Mfinal=1. Same composition; reference terms
    # cancel only when the enthalpy flows carry their actual mass factors.
    residual=q2.u_stored_j_kg+q2.h_flow_j_kg-2*q1.h_flow_j_kg; shifted=(q2.u_stored_j_kg+shift)+(q2.h_flow_j_kg+shift)-2*(q1.h_flow_j_kg+shift)
    return {"closed_delta_u_reference_shift_error":abs(closed-closed_shift),"open_cv_mass_balanced_reference_shift_error":abs(residual-shifted),"shift_j_kg":shift}
def rejections():
    base={"temperature_k":293.15,"pressure_pa":101325.,"nh3_mass_fraction":.1}; cases={"liquid":{"has_liquid":True},"aerosol":{"has_aerosol":True},"water":{"has_water":True},"ice":{"has_ice":True},"phase":{"declared_source_phase":"liquid"},"lowT":{"temperature_k":199.},"saturation":{"temperature_k":240.15,"pressure_pa":130000.,"nh3_mass_fraction":1.}}
    out=[]
    for name,u in cases.items():
      x=dict(base);x.update(u)
      try:properties(Input(**x));out.append({"case":name,"status":"UNEXPECTED_ACCEPT"})
      except ContractError as e:out.append({"case":name,"status":"REJECTED","reason":str(e)})
    return out
def main():
    pure=pure_compare();der=derivative_check();rej=rejections();data={"candidate":"v29_nasa_gas_energy_contract","fingerprint":fingerprint(),"coefficient_provenance":{"source":"Cantera 3.1 bundled nasa_gas.yaml, NASA7 low-temperature entries","species_notes":{"NH3":"TPIS89","N2":"TPIS78","O2":"TPIS89","Ar":"L 6/88"},"validity_K":[200.0,1000.0],"public_documentation":"https://www.cantera.org/dev/examples/input/gri30.html"},"disclosure":{"mixture":"ideal-gas only; no NH3-air EOS/VLE","source_handoff_approval":False,"field_approval":False,"saturation_screen":"pure-NH3 equality screen only; not an arbitrary mixture-VLE tolerance"},"pure_NH3_NASA7_vs_HEOS":pure,"caloric_derivative_checks":der,"energy_reference_invariance":reference_invariance(),"rejections":rej,"summary":{"all_rejections":all(x["status"]=="REJECTED" for x in rej),"max_cp_dh_error":max(x["cp_dh_absolute_error"] for x in der),"max_cv_du_error":max(x["cv_du_absolute_error"] for x in der),"max_identity_error":max(x["h_minus_u_minus_p_over_rho_absolute_error"] for x in der)}}
    p=ROOT/"nasa_gas_energy_audit.json";p.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf-8");print(json.dumps({"audit":str(p),**data["summary"]},indent=2))
if __name__=="__main__":main()
