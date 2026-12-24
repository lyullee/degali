from __future__ import annotations

import unittest

from time_local_observer import Config, PiecewiseSource, RateSegment, Receptor, run_snapshots


class TimeLocalObserverTests(unittest.TestCase):
    def setUp(self):
        self.cfg = Config(release_dt_s=0.5, transport_dt_s=0.25, end_s=40.0)
        self.receptors = (Receptor("r5", 5.0), Receptor("r10", 10.0))
        self.clock = [i * 0.25 for i in range(161)]

    def test_future_rate_does_not_change_saved_prefix(self):
        a = PiecewiseSource((RateSegment(0.0, 40.0, 1.0),))
        b = PiecewiseSource((RateSegment(0.0, 20.0, 1.0), RateSegment(20.0, 40.0, 4.0)))
        ar = run_snapshots(a, self.cfg, self.receptors, self.clock)
        br = run_snapshots(b, self.cfg, self.receptors, self.clock)
        for left, right in zip(ar["snapshots"], br["snapshots"], strict=True):
            if left["time_s"] >= 20.0:
                continue
            self.assertEqual(left["concentration_kg_m3"], right["concentration_kg_m3"])

    def test_source_parcel_ledger_closes(self):
        source = PiecewiseSource((RateSegment(0.0, 10.0, 2.0),))
        result = run_snapshots(source, self.cfg, self.receptors, [10.0])
        ledger = result["snapshots"][0]["ledger"]
        self.assertAlmostEqual(ledger["emitted_kg"], 20.0, places=12)
        self.assertAlmostEqual(ledger["residual_kg"], 0.0, places=12)
        self.assertEqual(ledger["parcels_emitted"], 20)

    def test_refinement_is_well_defined(self):
        source = PiecewiseSource((RateSegment(0.0, 20.0, 1.0),))
        coarse = run_snapshots(source, Config(release_dt_s=1.0, transport_dt_s=0.25, end_s=20.0), self.receptors, [10.0])
        fine = run_snapshots(source, Config(release_dt_s=0.5, transport_dt_s=0.25, end_s=20.0), self.receptors, [10.0])
        self.assertEqual(coarse["snapshots"][0]["ledger"]["residual_kg"], 0.0)
        self.assertEqual(fine["snapshots"][0]["ledger"]["residual_kg"], 0.0)
        self.assertGreater(coarse["snapshots"][0]["concentration_kg_m3"]["r5"], 0.0)
        self.assertGreater(fine["snapshots"][0]["concentration_kg_m3"]["r5"], 0.0)


if __name__ == "__main__":
    unittest.main()
