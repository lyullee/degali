"""Limited 1-D Kapila-style volume-fraction split for ideal-gas diagnostics.

State is [alpha_1, m1, m2, momentum, total energy] per unit volume.  Mass,
momentum and energy use a conservative Rusanov update.  Alpha uses a face-
velocity-consistent approximation of

    D alpha / Dt + phi div(u) = 0,

with phi from the two-material mechanical-equilibrium (Kapila) closure.  The
candidate is restricted to caloric ideal gases and is not a complete Riemann
solver or a miscible NH3-air transport model.
"""
from __future__ import annotations
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import numpy as np


@dataclass(frozen=True)
class Material:
    name: str
    gas_constant_j_kg_k: float
    cv_j_kg_k: float
    u_reference_j_kg: float
    def __post_init__(self):
        vals = (self.gas_constant_j_kg_k, self.cv_j_kg_k, self.u_reference_j_kg)
        if not self.name or not all(math.isfinite(v) for v in vals) or min(vals[:2]) <= 0:
            raise ValueError("finite named material with positive R/cv required")


@dataclass(frozen=True)
class Contract:
    materials: tuple[Material, Material]
    reference_temperature_k: float
    reference_id: str
    def __post_init__(self):
        if (len(self.materials) != 2 or len({m.name for m in self.materials}) != 2
                or not math.isfinite(self.reference_temperature_k) or self.reference_temperature_k <= 0
                or not self.reference_id):
            raise ValueError("two distinct materials and valid reference required")
    @property
    def fingerprint(self):
        data = {"materials": [asdict(m) for m in self.materials], "Tref": self.reference_temperature_k,
                "reference_id": self.reference_id, "alpha_model": "kapila_mechanical_equilibrium_split"}
        return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def primitive(q, contract: Contract):
    q = np.asarray(q, float)
    if q.shape != (5,) or not np.all(np.isfinite(q)): raise ValueError("finite 5-vector required")
    alpha = float(q[0]); masses = q[1:3]; fractions = np.array((alpha, 1 - alpha))
    if not 0 <= alpha <= 1 or np.any(masses < 0) or masses.sum() <= 0: raise ValueError("bounded alpha and nonnegative masses required")
    if np.any((fractions < 1e-10) & (masses > 1e-10)): raise ValueError("MASS_WITHOUT_PHASE_VOLUME")
    rho = float(masses.sum()); u = float(q[3] / rho); internal = float(q[4] - q[3]**2 / (2*rho))
    offset = math.fsum(float(m) * (law.u_reference_j_kg - law.cv_j_kg_k * contract.reference_temperature_k)
                       for m, law in zip(masses, contract.materials))
    compliance = math.fsum(float(a) * law.cv_j_kg_k / law.gas_constant_j_kg_k for a, law in zip(fractions, contract.materials))
    p = (internal - offset) / compliance
    if not math.isfinite(p) or p <= 0: raise ValueError("NONPOSITIVE_PRESSURE")
    temps=[]; taus=[]
    for m, a, law in zip(masses, fractions, contract.materials):
        if a <= 1e-10 and m <= 1e-10:
            temps.append(float("nan")); taus.append(1/( (1+law.gas_constant_j_kg_k/law.cv_j_kg_k) * p)); continue
        if a <= 1e-10 or m <= 1e-10: raise ValueError("PHASE_VOLUME_MASS_MISMATCH")
        material_rho=m/a; temp=p/(material_rho*law.gas_constant_j_kg_k)
        if not math.isfinite(temp) or temp <= 0: raise ValueError("NONPOSITIVE_PHASE_TEMPERATURE")
        gamma=1+law.gas_constant_j_kg_k/law.cv_j_kg_k
        temps.append(temp); taus.append(1/(gamma*p))
    tau = fractions[0]*taus[0]+fractions[1]*taus[1]
    wood_c=math.sqrt(1/(rho*tau))
    phi=alpha*(1-alpha)*(taus[1]-taus[0])/tau
    return {"alpha":alpha,"masses":masses,"rho":rho,"u":u,"p":p,"temperatures":temps,
            "taus":taus,"phi":phi,"wood_c":wood_c,"internal":internal}


def state_from_common_pressure(*, alpha, pressure_pa, temperatures_k, velocity_m_s, contract: Contract):
    temps=np.asarray(temperatures_k,float); fractions=np.array((alpha,1-alpha))
    if (not 0<=alpha<=1 or not math.isfinite(pressure_pa) or pressure_pa<=0 or temps.shape!=(2,)
            or np.any(~np.isfinite(temps)) or np.any(temps<=0) or not math.isfinite(velocity_m_s)):
        raise ValueError("valid common-pressure primitive required")
    masses=np.array([a*pressure_pa/(law.gas_constant_j_kg_k*t) for a,law,t in zip(fractions,contract.materials,temps)])
    internal=math.fsum(float(m)*(law.u_reference_j_kg+law.cv_j_kg_k*(t-contract.reference_temperature_k)) for m,law,t in zip(masses,contract.materials,temps))
    rho=float(masses.sum())
    return np.array((alpha,masses[0],masses[1],rho*velocity_m_s,internal+.5*rho*velocity_m_s**2))


def physical_flux(q, contract):
    p=primitive(q,contract); q=np.asarray(q,float); u=p["u"]
    return np.array((q[1]*u,q[2]*u,q[3]*u+p["p"],(q[4]+p["p"])*u)),abs(u)+p["wood_c"]


def face_velocity(left,right,contract):
    L=primitive(left,contract); R=primitive(right,contract)
    zl=L["rho"]*L["wood_c"]; zr=R["rho"]*R["wood_c"]
    return (zl*L["u"]+zr*R["u"]+L["p"]-R["p"])/(zl+zr)


def advance_periodic(field, *, dx_m, dt_s, contract: Contract):
    old=np.asarray(field,float)
    if old.ndim!=2 or old.shape[0]<3 or old.shape[1]!=5 or not np.all(np.isfinite(old)): raise ValueError("finite periodic 5-state field required")
    if not all(math.isfinite(x) for x in (dx_m,dt_s)) or min(dx_m,dt_s)<=0: raise ValueError("positive dx/dt required")
    n=len(old); cons_faces=[]; alpha_faces=[]; u_faces=[]; speeds=[]
    for i in range(n):
        left,right=old[i],old[(i+1)%n]; fL,aL=physical_flux(left,contract); fR,aR=physical_flux(right,contract); a=max(aL,aR)
        cons_faces.append(.5*(fL+fR)-.5*a*(right[1:]-left[1:]))
        uf=face_velocity(left,right,contract); u_faces.append(uf)
        alpha_up=left[0] if uf>=0 else right[0]
        # Same Rusanov diffusion scale used by material conservative fluxes.
        alpha_faces.append(uf*alpha_up-.5*a*(right[0]-left[0])); speeds.append(a)
    cons_faces=np.asarray(cons_faces); alpha_faces=np.asarray(alpha_faces); u_faces=np.asarray(u_faces)
    cfl=max(speeds)*dt_s/dx_m
    if cfl>1: raise ValueError("CFL_EXCEEDS_ONE")
    new=old.copy(); new[:,1:]=old[:,1:]-dt_s/dx_m*(cons_faces-np.roll(cons_faces,1,axis=0))
    divu=(u_faces-np.roll(u_faces,1))/dx_m
    alpha_conv=(alpha_faces-np.roll(alpha_faces,1))/dx_m-old[:,0]*divu
    phis=np.array([primitive(cell,contract)["phi"] for cell in old])
    new[:,0]=old[:,0]-dt_s*(alpha_conv+phis*divu)
    for cell in new: primitive(cell,contract)
    return {"field":new,"CFL":cfl,"max_wave_speed":max(speeds),"face_velocities":u_faces,
            "conserved_mass_momentum_energy_residual":new[:,1:].sum(axis=0)-old[:,1:].sum(axis=0),
            "alpha_sum_change":float(new[:,0].sum()-old[:,0].sum()),"contract_sha256":contract.fingerprint,
            "qualification":False}
