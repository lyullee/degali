from nh3_droplet_events_v3 import *
def test_standard_one_third_is_surface_plus_one_third_to_free_stream():
 m=StandardFilmNH3Droplet(AmbientDryAir(temperature_K=260,pressure_Pa=101325),initial_temperature_K=200,initial_diameter_m=2.5e-4,film_alpha=1/3)
 assert m._film_temperature()==220
def test_endpoints_are_surface_and_freestream():
 a=StandardFilmNH3Droplet(AmbientDryAir(temperature_K=260,pressure_Pa=101325),initial_temperature_K=200,initial_diameter_m=2.5e-4,film_alpha=0)
 b=StandardFilmNH3Droplet(AmbientDryAir(temperature_K=260,pressure_Pa=101325),initial_temperature_K=200,initial_diameter_m=2.5e-4,film_alpha=1)
 assert a._film_temperature()==200 and b._film_temperature()==260
