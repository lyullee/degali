"""Shape moments of the NEW mass sorter, not a dense-gas evolution test."""
from __future__ import annotations
import math
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
from scipy.special import gamma

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'tools'))
from verify_degadis_tail_candidate import TARGET,STUDY,hashes,sha,write_json
NEW=STUDY/'results/ress_revision_20261023/native_mass_sorter_experiment'
sys.path.insert(0,str(NEW))
from native_mass_sorter import ConservativeNativeMassSorter


def geometry(r,a):
    b,sy,sz=r[:,10],r[:,9],r[:,8]
    iy=2*b+math.sqrt(math.pi)*sy
    y2=(2*b**3/3+b*b*math.sqrt(math.pi)*sy+2*b*sy**2+.5*math.sqrt(math.pi)*sy**3)/iy
    z1=sz*gamma(2/a)/gamma(1/a)
    z2=sz**2*gamma(3/a)/gamma(1/a)
    return iy,sz*gamma(1/a)/a,y2,z1,z2


def continuous_nodes(rows,a,order=32):
    n,w=leggauss(order);states=[];masses=[]
    for lo,hi in zip(rows[:-1],rows[1:]):
        fraction=(n+1)/2; r=lo[None,:]+fraction[:,None]*(hi-lo)[None,:]
        iy,iz,*_=geometry(r,a)
        states.extend(r);masses.extend(w*(hi[0]-lo[0])/2*r[:,3]*iy*iz)
    return np.asarray(states).reshape(-1,11),np.asarray(masses)


def moments(states,mass,a,sigma=None):
    _,_,y2,z1,z2=geometry(states,a);total=float(mass.sum())
    meanx=float(mass@states[:,0]/total);meanz=float(mass@z1/total)
    sigma=np.zeros_like(mass) if sigma is None else sigma
    return dict(mass_kg=total,mean_x_m=meanx,
        variance_x_m2=float(mass@(states[:,0]**2+sigma**2)/total-meanx**2),
        mean_y_m=0.,variance_y_m2=float(mass@y2/total),mean_z_m=meanz,
        variance_z_m2=float(mass@z2/total-meanz**2))


def main():
    out=NEW/'shape_moment_verification';out.mkdir(exist_ok=False)
    protected={str(p):hashes(p) for p in (TARGET,STUDY/'vendor',STUDY/'src',STUDY/'tools')}
    r=np.zeros((1,11));r[0,10]=1.;r[0,9]=2.;r[0,8]=3.;a=1.5
    iy,iz,y2,z1,z2=geometry(r,a)
    direct_y2=quad(lambda y:y*y*math.exp(-(max(abs(y)-1,0)/2)**2),-np.inf,np.inf)[0]/iy[0]
    direct_z1=quad(lambda z:z*math.exp(-(z/3)**a),0,np.inf)[0]/iz[0]
    direct_z2=quad(lambda z:z*z*math.exp(-(z/3)**a),0,np.inf)[0]/iz[0]
    np.testing.assert_allclose([y2[0],z1[0],z2[0]],[direct_y2,direct_z1,direct_z2],rtol=1e-9)
    import json
    rawroot=TARGET/'finite_cloud_cold_rectangle_peak_frozen'
    h=json.loads((rawroot/'audit.json').read_text(encoding='utf-8'))['source_handoff'];a=1+h['alpha']
    records=[]
    for t in (120,300,500,7200):
        raw=np.load(rawroot/f'raw_snapshot_{t}.npy')
        model=ConservativeNativeMassSorter(raw,snapshot_time_s=float(t),alpha1=a,
            sigxco=h['sigxco'],sigxp=h['sigxp'],sigxmd=h['sigxmd'],max_cell_m=10.,quadrature_order=4)
        states,m=continuous_nodes(raw,a);initial=moments(states,m,a)
        allstates=[model.states];allmass=[model.mass];allsigma=[model.sigma]
        for lo,hi in model.inactive:
            s,mm=continuous_nodes(np.array([lo,hi]),a);allstates.append(s);allmass.append(mm);allsigma.append(np.zeros_like(mm))
        rebuilt=moments(np.concatenate(allstates),np.concatenate(allmass),a,np.concatenate(allsigma))
        for key in ('mass_kg','mean_x_m','mean_y_m','variance_y_m2','mean_z_m','variance_z_m2'):
            np.testing.assert_allclose(rebuilt[key],initial[key],rtol=1e-11,atol=1e-10)
        # Kernel spreading is intentional: longitudinal variance is NOT held fixed.
        added_sigma2=float(np.concatenate(allmass)@(np.concatenate(allsigma)**2)/rebuilt['mass_kg'])
        np.testing.assert_allclose(rebuilt['variance_x_m2']-initial['variance_x_m2'],added_sigma2,rtol=1e-9,atol=1e-6)
        records.append(dict(time_s=t,native_represented_shape_moments=initial,
            reconstructed_shape_moments=rebuilt,added_longitudinal_variance_m2=added_sigma2,
            actual_snapshot_sha256=sha(rawroot/f'raw_snapshot_{t}.npy')))
    assert all(hashes(Path(p))==v for p,v in protected.items())
    write_json(out/'manifest.json',dict(status='STORED_DOMAIN_MASS_AND_TRANSVERSE_MOMENTS_PRESERVED_NOT_DENSE_DYNAMICS',
        records=records,independent_single_section_moment_integrals_passed=True,
        preserved=['represented NH3 mass','global x mean','global y mean and variance','global z mean and variance'],
        changed=['longitudinal variance increases by source-mass-weighted sigma_x squared','local cross-section concentration changes'],
        not_evolved=['velocity','mixture momentum','buoyancy','entrainment','heat and water','pool source'],
        full_event_inventory_complete=False,dense_nh3_tail_achieved=False,
        protected_sources_unchanged=True,protected_source_hashes=protected,
        policy_sha256=sha(NEW/'native_mass_sorter.py'),driver_sha256=sha(Path(__file__))))
    print('PASS: 4 snapshots, global represented mass and transverse moments; x variance intentionally changes')
    for r in records:print(r['time_s'],'added longitudinal variance',r['added_longitudinal_variance_m2'])


if __name__=='__main__':main()
