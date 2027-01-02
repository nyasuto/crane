import numpy as np

from crane.models.powered_rocker_compass import (
    PoweredRockerCompassParams,
    make_powered_rocker_compass,
    powered_heelstrike_map,
)
from crane.models.powered_simplest import powered_heelstrike_map as powered_simplest_map
from crane.models.rocker_compass import (
    RockerCompassParams,
    kinetic_energy,
    make_rocker_compass,
)
from crane.models.rocker_compass import (
    heelstrike_map as passive_heelstrike,
)
from crane.stride import stride

NOMINAL = {
    "m": 1.0,
    "m_h": 0.0,
    "c": 0.37,
    "rho": 0.32,
    "L": 1.0,
    "R": 0.3,
    "gamma": 0.030,
    "g": 9.81,
}


def test_pushoff_zero_equals_passive():
    pp = PoweredRockerCompassParams(**NOMINAL, push_off=0.0)
    pa = RockerCompassParams(**NOMINAL)
    for x in [
        np.array([0.30844, -0.30844, -1.26256, -0.87914]),
        np.array([0.25, -0.25, -1.1, -0.8]),
    ]:
        np.testing.assert_allclose(
            powered_heelstrike_map(x, pp), passive_heelstrike(x, pa), atol=1e-12
        )


def _strike_state():
    """受動サイクルの接地直前の状態。衝突写像に実際に入るのはこの姿勢（θ_st < 0）。"""
    model = make_rocker_compass(RockerCompassParams(**NOMINAL))
    x_strike = stride(model, model.lift(np.array([0.30844, -1.26256, -0.87914]))).x_strike
    assert x_strike[0] < 0.0
    return x_strike


def test_pushoff_matches_powered_simplest_in_massless_leg_limit():
    """push_off > 0 の退化ゲート: 脚質量→0, R→0 で Phase 5a の解析式に一致（issue #46）。

    push_off=0 の退化は符号を検証できないので、項が 0 でない点で照合する。
    """
    th, w = -0.2, -0.22
    for po in [0.05, 0.115]:
        p = PoweredRockerCompassParams(
            m=1e-9, m_h=1.0, c=0.5, rho=1e-6, L=1.0, R=1e-9, gamma=0.0, push_off=po, g=1.0
        )
        ours = powered_heelstrike_map(np.array([th, -th, w, -0.1]), p)
        simplest = powered_simplest_map(np.array([th, 2.0 * th, w, 0.0]), po)
        np.testing.assert_allclose(ours[2], simplest[2], atol=1e-7)
        assert abs(ours[2]) > abs(np.cos(2.0 * th) * w)  # 受動より前進が速い


def test_pushoff_injects_energy():
    pa = RockerCompassParams(**NOMINAL)
    x = _strike_state()
    kes = [
        kinetic_energy(
            powered_heelstrike_map(x, PoweredRockerCompassParams(**NOMINAL, push_off=po)), pa
        )
        for po in [0.0, 0.1, 0.2]
    ]
    assert kes[0] < kes[1] < kes[2]


def test_push_off_nd_scale():
    p = PoweredRockerCompassParams(**NOMINAL, push_off=0.9)
    assert np.isclose(p.push_off_nd, 0.9 / (2.0 * np.sqrt(9.81)))


def test_factory_lift_project():
    pp = PoweredRockerCompassParams(**NOMINAL, push_off=0.1)
    model = make_powered_rocker_compass(pp)
    y = np.array([0.3, -1.2, -0.85])
    np.testing.assert_allclose(model.project(model.lift(y)), y, atol=1e-12)
