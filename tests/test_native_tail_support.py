from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import quad

from degali.addons.native_tail_support import (
    audit_native_time_support, finite_cloud_receptor_mass_concentration,
)
from degali.core.timesort import TimeSort
from degali.core.transient import TransientRun
from degali.run import run_transient


def cloud(left=100., right=120., n=9):
    a = np.zeros((n, 11))
    a[:, 0] = np.linspace(left, right, n)
    a[:, 1] = 0.
    a[:, 3] = 2.
    a[:, 8] = 3.
    return a


def evaluate(a, targets, **kwargs):
    return finite_cloud_receptor_mass_concentration(
        a, targets, sigxco=.1, sigxp=1., sigxmd=0.,
        complete_cloud=True, support_evidence_id="synthetic finite release exact boundaries", **kwargs)


def profile(t0=0., end=7200.):
    a = np.zeros((3, 10))
    a[:, 0] = [10., 20., 30.]
    a[:, 1] = [t0, (t0+end)/2, end]
    return SimpleNamespace(rows=a, failure_type=None)


def test_unproven_cloud_is_unknown_even_if_target_is_far_away():
    result = finite_cloud_receptor_mass_concentration(cloud(), [1e8], sigxco=.1,
        sigxp=1., sigxmd=0.)
    assert np.isnan(result["concentration_kg_m3"]).all()


def test_fixed_receptor_tail_outside_observer_hull_matches_independent_quad():
    target = 95.
    result = evaluate(cloud(), [target])
    expected = quad(lambda s: 2/(.1*s)*np.exp(-(target-s)**2/(2*(.1*s)**2))
                    /np.sqrt(2*np.pi), 100., 120., epsabs=1e-12)[0]
    assert result["concentration_kg_m3"][0] == pytest.approx(expected, rel=1e-10)
    assert expected > 0


def test_late_arrival_at_7200_is_not_padded_zero():
    # 100-second finite source, speed 1 m/s. At t=7200 its raw cloud is
    # [7100,7200]. A receptor at 7090 is already behind its raw trailing edge
    # but remains in the modeled longitudinal spreading tail.
    late = evaluate(cloud(7100., 7200., 17), [7090.])
    assert late["concentration_kg_m3"][0] > 0.
    assert late["status"][0] == "RESOLVED_FINITE_CLOUD"
    cleared = evaluate(cloud(7100., 7200., 17), [100.])
    assert cleared["concentration_kg_m3"][0] == 0.
    assert cleared["status"][0] == "MODEL_SUPPORTED_ZERO_FOUR_SIGMA"


@pytest.mark.parametrize("n, expected", [(0,"NO_TEMPORAL_SUPPORT"), (2,"SPARSE_OBSERVERS"),
                                         (3,"SNAPSHOT_AVAILABLE_NOT_TAIL_CERTIFIED")])
def test_temporal_support_never_implies_tail_clearance(n, expected):
    sorter = SimpleNamespace(tr=SimpleNamespace(observers=[profile() for _ in range(n)]))
    result = audit_native_time_support(sorter, 7200.)
    assert result["status"] == expected
    assert result["tail_clearance_certified"] is False


def test_failure_and_cutoff_and_missing_observers_are_not_zero():
    failed = profile(); failed.failure = "synthetic failure"
    sorter = SimpleNamespace(tr=SimpleNamespace(observers=[profile(), profile(), failed]))
    assert audit_native_time_support(sorter, 100.)["status"] == "FAILED_OBSERVER"
    sorter.tr.observers = [profile(), profile(), profile(), profile(end=50.)]
    assert audit_native_time_support(sorter, 100.)["status"] == "INCOMPLETE_OBSERVER_SUPPORT"
    sorter.tr.observers = [profile(end=50.)]*3
    assert audit_native_time_support(sorter, 7200.)["status"] == "NO_TEMPORAL_SUPPORT"


def test_native_sorter_drops_missing_times_but_audit_preserves_them():
    sorter = TimeSort(SimpleNamespace(observers=[profile(end=50.)]*3),
        sigxco=.1, sigxp=1., sigxmd=0., alpha1=1., gammaf=1.,
        table=None, gas=None, ambient=None)
    assert sorter.run(np.array([7200.])) == []
    assert audit_native_time_support(sorter,7200.)["missing_value_is_zero"] is False


def test_global_distance_offset_applies_once():
    a = cloud(); p = evaluate(a,[95.])["concentration_kg_m3"]
    shifted = a.copy(); shifted[:, :2] += 3.
    q = evaluate(shifted,[98.])["concentration_kg_m3"]
    np.testing.assert_allclose(p,q,rtol=1e-13)


def test_vertical_profile_and_quadrature_refinement():
    coarse = evaluate(cloud(n=3),[95.],quadrature_order=4)["concentration_kg_m3"][0]
    fine = evaluate(cloud(n=17),[95.],quadrature_order=16)["concentration_kg_m3"][0]
    assert coarse == pytest.approx(fine,rel=1e-5)
    elevated = evaluate(cloud(),[95.],height_m=3.,alpha1=1.)["concentration_kg_m3"][0]
    ground = evaluate(cloud(),[95.])["concentration_kg_m3"][0]
    assert elevated == pytest.approx(ground/np.e,rel=1e-12)


@pytest.mark.parametrize("bad", [float("nan"),float("inf"),0.,-1.])
def test_invalid_horizon_is_rejected_before_running_source(bad):
    with pytest.raises(ValueError,match="profile_end_time_s"):
        run_transient(None,profile_end_time_s=bad)
    with pytest.raises(ValueError,match="profile_end_time_s"):
        TransientRun(None,None,None,None,profile_end_time_s=bad)


def test_variable_virtual_origin_requires_a_separate_policy():
    a=cloud();a[1,1]=1.
    with pytest.raises(ValueError,match="virtual-origin"):
        evaluate(a,[95.])


def test_finite_release_time_and_profile_refinement():
    doses=[]
    for dt,n in ((10.,5),(5.,9),(2.5,17)):
        time=np.arange(6800.,7500.+dt/2,dt)
        concentration=[]
        for t in time:
            a=cloud(t-100.,t,n)
            # Narrower spread than the generic test helper, same finite source.
            r=finite_cloud_receptor_mass_concentration(a,[7150.],sigxco=.01,
                sigxp=1.,sigxmd=0.,complete_cloud=True,support_evidence_id="exact translating finite cloud")
            concentration.append(r['concentration_kg_m3'][0])
        doses.append(float(np.trapezoid(concentration,time)))
    assert abs(doses[-1]-doses[-2])/doses[-1] < 1e-4
    assert abs(doses[-1]-doses[0])/doses[-1] < 1e-4


def test_native_horizon_really_integrates_to_7200():
    import importlib.util
    from pathlib import Path
    source=Path(__file__).parents[1]/'tools/audit_native_tail_support.py'
    spec=importlib.util.spec_from_file_location('native_tail_fixture',source)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    legacy=module.native_run(None,3)
    extended=module.native_run(7200.,3)
    assert all(o['last_time_s']<7200 for o in legacy['observers'])
    assert all(o['last_time_s']==7200. for o in extended['observers'])
    assert all(o['failure_type'] is None for o in extended['observers'])
    assert extended['support_at_7200']['status']=='SNAPSHOT_AVAILABLE_NOT_TAIL_CERTIFIED'
