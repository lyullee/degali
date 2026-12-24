"""Follow-up candidate: event-located bounds and declared gas-film variants.

Imports the immutable CoolProp v1 snapshot.  This candidate adds numerical
event handling only; it does not predict freezing, humid-air effects, spray,
or field transport.
"""
from __future__ import annotations
import copy, math, os, sys
from pathlib import Path
from CoolProp.CoolProp import PropsSI

HERE=Path(__file__).resolve().parent
V1=Path(os.environ.get('RESS_COOLPROP_V1_ROOT',HERE.parent/'nh3_droplet_coolprop_20261025'))
if str(V1) not in sys.path:sys.path.insert(0,str(V1))
from nh3_droplet_coolprop import AmbientDryAir,CoolPropNH3,CoolPropNH3DryAirDroplet,PhysicalScopeError

class EventScopeError(PhysicalScopeError):pass

class EventLocatedNH3Droplet(CoolPropNH3DryAirDroplet):
    def __init__(self,*args,film_temperature_model='ambient',stefan_correction='none',**kwargs):
        super().__init__(*args,**kwargs)
        if film_temperature_model not in {'ambient','one_third'}:raise EventScopeError('unsupported film temperature model')
        if stefan_correction not in {'none','abramzon_sirignano_screen'}:raise EventScopeError('unsupported Stefan correction')
        self.film_temperature_model=film_temperature_model;self.stefan_correction=stefan_correction
    def _film_temperature(self):
        return self.ambient.temperature_K if self.film_temperature_model=='ambient' else self.ambient.temperature_K+(self.state.temperature_K-self.ambient.temperature_K)/3
    def transfer(self):
        s=self.props();tf=self._film_temperature()
        if not 200<=tf<=350:raise EventScopeError('WITHHELD_FILM_AIR_PROPERTY_RANGE')
        if s.pressure_Pa>=self.ambient.pressure_Pa:raise EventScopeError('WITHHELD_SURFACE_BOILING')
        rho=float(PropsSI('Dmass','T',tf,'P',self.ambient.pressure_Pa,'Air'));cp=float(PropsSI('Cpmass','T',tf,'P',self.ambient.pressure_Pa,'Air'));mu=float(PropsSI('VISCOSITY','T',tf,'P',self.ambient.pressure_Pa,'Air'));k=float(PropsSI('CONDUCTIVITY','T',tf,'P',self.ambient.pressure_Pa,'Air'))
        D=self.ambient.diffusivity_ref_m2_s*(tf/self.ambient.diffusivity_ref_temperature_K)**self.ambient.diffusivity_exponent*self.ambient.diffusivity_ref_pressure_Pa/self.ambient.pressure_Pa
        d=self.diameter_m();y=s.pressure_Pa/self.ambient.pressure_Pa;ys=y*0.01703052/(y*0.01703052+(1-y)*0.0289652);bm=ys/(1-ys)
        re=rho*self.ambient.relative_velocity_m_s*d/mu;sc=mu/(rho*D);pr=cp*mu/k;sh0=2+.6*math.sqrt(re)*sc**(1/3);nu0=2+.6*math.sqrt(re)*pr**(1/3)
        bt=float(PropsSI('Cpmass','T',s.temperature_K,'Q',1,'Ammonia'))*(self.ambient.temperature_K-s.temperature_K)/s.latent_heat_J_kg
        def F(b):return 1. if abs(b)<1e-12 else (1+b)**.7*math.log1p(b)/b
        if self.stefan_correction=='abramzon_sirignano_screen':
            if bt<=-1:raise EventScopeError('WITHHELD_STEFAN_HEAT_NUMBER_OUTSIDE_DOMAIN')
            sh=2+(sh0-2)/F(bm);nu=2+(nu0-2)/F(bt)
        else:sh,nu=sh0,nu0
        return {'diameter_m':d,'surface_pressure_Pa':s.pressure_Pa,'surface_mass_fraction':ys,'mass_rate_kg_s':math.pi*d*rho*D*sh*math.log1p(bm),'heat_rate_W':math.pi*d*k*nu*(self.ambient.temperature_K-s.temperature_K),'reynolds':re,'sh':sh,'nu':nu,'spalding_mass':bm,'spalding_heat':bt,'film_temperature_K':tf,'air_property_temperature_K':tf,'stefan_correction':self.stefan_correction}
    def _energy_root(self,*,target_energy_J,remaining_mass_kg,evaporated_mass_kg):
        lo=CoolPropNH3.triple_temperature_K+1e-6;hi=CoolPropNH3.critical_temperature_K-1e-6
        def f(t):
            p=CoolPropNH3.saturation(t);return remaining_mass_kg*p.liquid_enthalpy_J_kg+evaporated_mass_kg*p.vapour_enthalpy_J_kg-target_energy_J
        # Do not blindly assume monotonicity of h_v(T).  First perform a
        # bounded 17-point monotonicity screen of the *combined* energy map;
        # any reversal or unbracketed target is withheld.  This is a numerical
        # admissibility check, not a theorem about the entire EOS domain.
        ts=[lo+(hi-lo)*i/16 for i in range(17)]; es=[f(t)+target_energy_J for t in ts]
        if any(es[i+1] <= es[i] for i in range(16)):raise EventScopeError('WITHHELD_NONMONOTONIC_ENERGY_MAP_SCREEN')
        if f(lo)>0 or f(hi)<0:raise EventScopeError('WITHHELD_NONUNIQUE_OR_UNBRACKETED_ENERGY_ROOT')
        for _ in range(120):
            mid=(lo+hi)/2;fm=f(mid)
            if abs(fm)<=max(1e-12,abs(target_energy_J)*1e-12):return mid
            if f(lo)*fm<=0:hi=mid
            else:lo=mid
        return (lo+hi)/2
    def step(self,dt_s):
        # Locate full-evaporation event under the current explicit film flux
        # instead of losing the final partial interval in dm=min(m,mdot*dt).
        if self.mode=='conservative' and self.state.liquid_mass_kg>0:
            rate=self.transfer()['mass_rate_kg_s']
            if rate>0 and rate*dt_s>=self.state.liquid_mass_kg:
                event_dt=self.state.liquid_mass_kg/rate;out=super().step(event_dt);out['terminal_event']='COMPLETE_EVAPORATION_EVENT_LOCATED';out['event_time_s']=self.state.time_s;return out
        return super().step(dt_s)
    def run_with_events(self,*,until_s,dt_s,event_tolerance_s=1e-7):
        rows=[];terminal=None
        while self.state.time_s<until_s-1e-15 and self.state.liquid_mass_kg>0:
            prior=copy.deepcopy(self);span=min(dt_s,until_s-self.state.time_s)
            try:row=self.step(span)
            except PhysicalScopeError as exc:
                # Locate the last valid point in this failing step.  No state
                # beyond it is emitted and no zero/solid continuation is made.
                low=0.;high=span;valid=prior
                while high-low>event_tolerance_s:
                    mid=(low+high)/2;probe=copy.deepcopy(prior)
                    try:probe.step(mid);valid=probe;low=mid
                    except PhysicalScopeError:high=mid
                self.state=valid.state;terminal={'status':'SCOPE_WITHHELD_EVENT_LOCATED','reason':str(exc),'last_valid_time_s':self.state.time_s,'event_bracket_s':[prior.state.time_s+low,prior.state.time_s+high],'last_valid_temperature_K':self.state.temperature_K};break
            rows.append({'time_s':self.state.time_s,'temperature_K':self.state.temperature_K,'liquid_mass_kg':self.state.liquid_mass_kg,'diameter_m':self.diameter_m(),**{k:v for k,v in row.items() if k not in {'state'}}})
            if row.get('terminal_event'):terminal={'status':row['terminal_event'],'event_time_s':row['event_time_s']};break
        return {'status':'EVENT_LOCATED_NH3_DROPLET_CANDIDATE_NOT_SPRAY_FIELD_VALIDATED','rows':rows,'terminal':terminal,'final':vars(self.state),'energy_residual_J':self.energy_residual_J(),'film_temperature_model':self.film_temperature_model,'stefan_correction':self.stefan_correction,'scope_withheld':terminal is not None and terminal['status'].startswith('SCOPE_WITHHELD')}
