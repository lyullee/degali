import pytest
from CoolProp.CoolProp import PropsSI
from nh3_subcooled_interface import *
def test_subcooled_230k_uses_pressure_liquid_not_saturated_liquid():
 s=SubcooledNH3.state(230.,101325.,minimum_subcooling_pressure_Pa=100.)
 hs=PropsSI('Hmass','T',230,'Q',0,'Ammonia')
 assert s['liquid_enthalpy_J_kg']==pytest.approx(150675.95403464293)
 assert s['liquid_enthalpy_J_kg']-hs==pytest.approx(35.53300824691425)
def test_near_saturated_entry_is_withheld_without_temperature_nudge():
 ts=PropsSI('T','P',101325,'Q',0,'Ammonia')
 with pytest.raises(SubcooledScopeError,match='NEAR_SATURATION'):SubcooledNH3.state(ts,101325,minimum_subcooling_pressure_Pa=100.)
def test_flash_row_requires_subcooled_tp_enthalpy_reference():
 s=SubcooledNH3.state(230.,101325.,minimum_subcooling_pressure_Pa=100.);row={'entrained_liquid_kg':2.,'entrained_liquid_enthalpy_J':2*s['liquid_enthalpy_J_kg']}
 assert validate_flash_entrained_row(row,temperature_K=230.,ambient_pressure_Pa=101325)['status'].startswith('SUBCOOLED')
 row['entrained_liquid_enthalpy_J']-=71.066
 with pytest.raises(SubcooledScopeError,match='ENTHALPY_TP'):validate_flash_entrained_row(row,temperature_K=230.,ambient_pressure_Pa=101325)
