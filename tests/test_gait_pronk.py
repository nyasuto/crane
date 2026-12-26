import numpy as np

from crane.gait import (
    IDX_LO,
    IDX_PERIOD,
    IDX_TD,
    contact_at,
    gait_residual,
    identify_gait,
    in_place_pronk,
    integrate_stride,
    solve_gait,
)
from crane.models.slip_quadruped import SlipQuadParams, energy

P = SlipQuadParams()


def test_contact_flags_follow_event_times():
    """接地フラグは時刻の大小だけで決まる。周期の境界をまたぐ接地期も扱える。"""
    t_td = np.array([0.2, 0.8, 0.2, 0.5])
    t_lo = np.array([0.6, 0.1, 0.6, 0.5])  # FL は境界またぎ、FR は接地期ゼロ
    assert contact_at(0.4, t_td, t_lo).tolist() == [True, False, True, False]
    assert contact_at(0.05, t_td, t_lo).tolist() == [False, True, False, False]
    assert contact_at(0.9, t_td, t_lo).tolist() == [False, True, False, False]


def test_analytic_in_place_pronk_satisfies_residual():
    """解析ゲート: 剛性 4k の 1 次元ばね質点に帰着させた解析解が、そのまま周期残差を満たす。"""
    for y_apex in (1.02, 1.1, 1.3):
        r = gait_residual(in_place_pronk(y_apex, P), P)
        assert np.linalg.norm(r) < 1e-10


def test_solver_recovers_analytic_in_place_pronk():
    """解析解からずらした初期値で求解し、収束先が（収束先の apex 高さでの）解析解と一致する。"""
    X0 = in_place_pronk(1.1, P)
    X0[1] += 2e-3
    X0[IDX_TD] += 3e-3
    X0[IDX_LO] += 3e-3
    X0[IDX_PERIOD] -= 2e-3
    sol = solve_gait(X0, P)
    assert sol.converged and sol.residual_norm < 1e-10
    assert np.all(np.diff(sol.history) < 0)  # 残差は単調に減る
    assert np.abs(sol.X - in_place_pronk(sol.X[1], P)).max() < 1e-9
    assert identify_gait(sol.X) == "PF"


def test_in_place_pronk_conserves_energy_over_stride():
    """接地・離地（α̇ の置き換えを含む）をまたいでもエネルギーが保存する。"""
    r = integrate_stride(in_place_pronk(1.1, P), P, dense=True)
    e = np.array([energy(s, c, P) for s, c in zip(r.ys, r.contacts, strict=True)])
    assert np.ptp(e) < 1e-10
    assert r.contacts.any() and not r.contacts.all()
