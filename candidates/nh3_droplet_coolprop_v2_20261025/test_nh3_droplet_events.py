from nh3_droplet_events import *
def make(**x):return EventLocatedNH3Droplet(AmbientDryAir(temperature_K=260,pressure_Pa=101325,relative_velocity_m_s=x.pop('velocity',0)),initial_temperature_K=x.pop('tliq',200),initial_diameter_m=x.pop('d',2.5e-4),**x)
def test_triple_event_is_located_not_clamped_or_zeroed():
 m=make();o=m.run_with_events(until_s=.2,dt_s=.002);assert o['terminal']['status']=='SCOPE_WITHHELD_EVENT_LOCATED';assert o['final']['liquid_mass_kg']>0;assert o['final']['temperature_K']>CoolPropNH3.triple_temperature_K
def test_film_option_is_explicit_and_changes_property_temperature():
 a=make(film_temperature_model='ambient').transfer();b=make(film_temperature_model='one_third').transfer();assert a['film_temperature_K']==260 and b['film_temperature_K']<260
def test_stefan_screen_is_explicit_with_nonzero_velocity():
 a=make(velocity=3,stefan_correction='none').transfer();b=make(velocity=3,stefan_correction='abramzon_sirignano_screen').transfer();assert a['sh']!=b['sh']
