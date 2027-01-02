import numpy as np

from crane.models.powered_rocker_compass import (
    PoweredRockerCompassParams,
    make_powered_rocker_compass,
)
from crane.search import find_limit_cycle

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
GUESS = np.array([0.30844, -1.26256, -0.87914])


def test_powered_cycles_exist_and_stable_across_pushoff():
    """γ=0.030 で push_off∈{0,0.1,0.3} の安定サイクルを受動 seed から追跡できる。"""
    guess = GUESS
    results = {}
    for po in [0.0, 0.1, 0.3]:
        model = make_powered_rocker_compass(PoweredRockerCompassParams(**NOMINAL, push_off=po))
        fp = find_limit_cycle(model, guess)
        assert fp.converged, f"push_off={po} not converged"
        assert np.max(np.abs(fp.eigenvalues)) < 1.0, f"push_off={po} unstable"
        results[po] = fp.y
        guess = fp.y
    # push-off で不動点が動く（受動と異なる動力サイクル）
    assert not np.allclose(results[0.0], results[0.3], atol=1e-3)
    # エネルギーが入るので歩幅（接地角）は広がる
    assert results[0.0][0] < results[0.1][0] < results[0.3][0]


def test_level_ground_cycle_exists_and_stable():
    """R=0.3 は push-off で平地 γ=0 を歩ける（重力の入力なし = 駆動は push-off だけ）。"""
    guess = GUESS
    for s in np.linspace(0.0, 1.0, 11):
        params = NOMINAL | {"gamma": 0.030 * (1.0 - s)}
        model = make_powered_rocker_compass(PoweredRockerCompassParams(**params, push_off=0.9 * s))
        fp = find_limit_cycle(model, guess)
        assert fp.converged, f"s={s} not converged"
        guess = fp.y
    assert np.max(np.abs(fp.eigenvalues)) < 1.0
