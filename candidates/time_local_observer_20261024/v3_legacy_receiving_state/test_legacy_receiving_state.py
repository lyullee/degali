from __future__ import annotations

import unittest

from degali.core.thermo import AmbientConditions, GasProperties
from legacy_receiving_state import ComponentInventory, LegacyReceivingAdapter, ReceivingFailure


class ReceivingStateTests(unittest.TestCase):
    def setUp(self):
        self.adapter = LegacyReceivingAdapter(GasProperties(name="NH3", mw=17.03052, temp=239.82, rho=0.86549, cpk=3845.0, cpp=1.0),
                                             AmbientConditions(tamb=290.0, pamb=1.0, humid=0.006, tsurf=290.0))

    def test_recovers_same_legacy_temperature_and_density(self):
        wc = 0.20
        wa = (1.0 - wc) / (1.0 + self.adapter.ambient.humid)
        temp = 220.0
        h = self.adapter.thermo.enthalpy(wc, wa, temp)
        state = self.adapter.state(ComponentInventory(0.2, wa, 1.0-wc-wa, h), lower_k=200.0, upper_k=300.0)
        self.assertNotIsInstance(state, ReceivingFailure)
        self.assertAlmostEqual(state.temperature_k, temp, places=8)
        direct = self.adapter.thermo.properties(wc, wa, h, ifl=-1, temp=temp)
        self.assertAlmostEqual(state.density_kg_m3, direct.rho, places=11)

    def test_narrow_temperature_range_is_preserved_as_failure(self):
        wc = 0.2; wa = (1.0-wc)/(1.0+self.adapter.ambient.humid)
        h = self.adapter.thermo.enthalpy(wc, wa, 220.0)
        result = self.adapter.state(ComponentInventory(wc, wa, 1-wc-wa, h), lower_k=239.82, upper_k=290.0)
        self.assertIsInstance(result, ReceivingFailure)

    def test_component_and_reference_heat_addition(self):
        a = ComponentInventory(1.0, 2.0, 0.1, -100.0)
        b = ComponentInventory(0.0, 1.0, 0.006, 0.0)
        total = self.adapter.add(a, b)
        self.assertEqual(total.mixture_kg, a.mixture_kg + b.mixture_kg)
        self.assertEqual(total.legacy_reference_heat_j, -100.0)

    def test_tiny_positive_rate_keeps_state_but_zero_rate_has_no_packet(self):
        wc = 0.2; wa = (1.0-wc)/(1.0+self.adapter.ambient.humid)
        h = self.adapter.thermo.enthalpy(wc, wa, 220.0)
        tiny = self.adapter.source_node_inventory(nh3_rate_kg_s=1e-12, wc=wc, enthalpy_j_kg_mixture=h)
        supported = self.adapter.state(tiny, lower_k=200.0, upper_k=300.0)
        self.assertNotIsInstance(supported, ReceivingFailure)
        zero = self.adapter.source_node_inventory(nh3_rate_kg_s=0.0, wc=wc, enthalpy_j_kg_mixture=h)
        with self.assertRaises(ValueError):
            self.adapter.state(zero, lower_k=200.0, upper_k=300.0)


if __name__ == "__main__":
    unittest.main()
