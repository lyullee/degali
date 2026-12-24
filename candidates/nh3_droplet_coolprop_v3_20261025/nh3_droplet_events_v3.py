"""v3 correction: declared standard film-property interpolation.

The v2 `one_third` branch used reversed weights and is not a standard
one-third film result.  Here alpha=0 is the droplet surface and alpha=1 is the
free stream, so `T_f=T_s+alpha*(T_inf-T_s)`.
"""
from __future__ import annotations
import os,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
V2=Path(os.environ.get('RESS_COOLPROP_V2_ROOT',HERE.parent/'nh3_droplet_coolprop_v2_20261025'))
if str(V2) not in sys.path:sys.path.insert(0,str(V2))
from nh3_droplet_events import *

class StandardFilmNH3Droplet(EventLocatedNH3Droplet):
    def __init__(self,*args,film_alpha=1/3,**kwargs):
        if not 0<=film_alpha<=1:raise EventScopeError('film_alpha must be in [0,1]')
        super().__init__(*args,film_temperature_model='ambient',**kwargs)
        self.film_alpha=float(film_alpha)
    def _film_temperature(self):
        return self.state.temperature_K+self.film_alpha*(self.ambient.temperature_K-self.state.temperature_K)
    def run_with_events(self,**kwargs):
        out=super().run_with_events(**kwargs)
        out['film_alpha']=self.film_alpha
        out['film_definition']='Tfilm=Ts+alpha*(Tinf-Ts); alpha=0 surface, alpha=1 free-stream'
        out['v2_reversed_one_third_not_comparable']=True
        return out
