from __future__ import annotations

import unittest

from legacy_contract_ledger import CausalSourcePacketLedger, LegacyContractSource


def source(rate):
    return LegacyContractSource(time_s=[0.0, 10.0, 20.0], rate=rate,
        wc=[0.5, 0.25, 0.5], enthalpy=[-10.0, -30.0, -20.0],
        radius=[1.0, 2.0, 3.0], humidity=0.1)


class ContractLedgerTests(unittest.TestCase):
    def test_primitives_then_derived_mixture(self):
        s = source([1.0, 2.0, 1.0])
        p = s.primitive_at(5.0)
        self.assertAlmostEqual(p.nh3_kg_s, 1.5)
        self.assertAlmostEqual(p.nh3_mass_fraction, 0.375)
        # Interpolating endpoint mixture rates (2 and 8) would yield 5, not 4.
        self.assertAlmostEqual(p.nh3_kg_s / p.nh3_mass_fraction, 4.0)

    def test_component_and_reference_heat_ledger_closes(self):
        ledger = CausalSourcePacketLedger(source([1.0, 2.0, 1.0]), 2.5)
        ledger.advance_to(20.0)
        result = ledger.ledger()
        for value in result["residual"].values():
            self.assertAlmostEqual(value, 0.0, places=12)
        emitted = result["emitted"]
        self.assertAlmostEqual(emitted["mixture_kg"], emitted["nh3_kg"] + emitted["dry_air_kg"] + emitted["apparent_water_kg"], places=12)

    def test_future_change_does_not_change_prefix_inventory(self):
        a = CausalSourcePacketLedger(source([1.0, 1.0, 1.0]), 2.5)
        b = CausalSourcePacketLedger(source([1.0, 1.0, 4.0]), 2.5)
        a.advance_to(10.0)
        b.advance_to(10.0)
        self.assertEqual(a.ledger()["emitted"], b.ledger()["emitted"])


if __name__ == "__main__":
    unittest.main()
