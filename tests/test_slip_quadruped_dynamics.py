import numpy as np
from scipy.integrate import solve_ivp

from crane.models.slip_quadruped import (
    IDX_ALPHA,
    IDX_DALPHA,
    SlipQuadParams,
    energy,
    foot_positions,
    leg_forces,
    rhs,
    stance_leg_rates,
    torso_accel,
)

P = SlipQuadParams()
FLIGHT = np.zeros(4, dtype=bool)


def _integrate(s0, contact, t_end, p=P):
    return solve_ivp(rhs, (0.0, t_end), s0, args=(contact, p), rtol=1e-12, atol=1e-13)


def _random_state(rng):
    """胴は地面より上、脚角は ±0.6 rad、接地脚として幾何的にあり得る範囲の乱数状態。"""
    s = rng.uniform(-1.0, 1.0, 14)
    s[2] = rng.uniform(0.7, 0.95)  # y
    s[4] = rng.uniform(-0.2, 0.2)  # φ
    s[IDX_ALPHA] = rng.uniform(-0.6, 0.6, 4)
    return s


def test_flight_is_ballistic():
    """飛行相の胴は放物運動、ピッチは等速回転。"""
    s0 = np.array([0.0, 3.0, 1.1, 0.4, 0.1, -0.3, 0.2, 1.0, -0.1, 0.5, 0.3, -1.0, 0.0, 0.2])
    t = 0.7
    s = _integrate(s0, FLIGHT, t).y[:, -1]
    expect = [3.0 * t, 3.0, 1.1 + 0.4 * t - t**2 / 2, 0.4 - t, 0.1 - 0.3 * t, -0.3]
    assert np.allclose(s[:6], expect, atol=1e-10)


def test_swing_matches_published_code_formula():
    """自前導出の遊脚式が、公開コードの遊脚式（references_gan の (C)）と数値で一致する。

    公開コード（M = 1）: 後脚 α̈ = −(Tor/J − Tor·lb·sin α/(J·l) + Fx·cos θ/l + Fy·sin θ/l
                                  + α·ks/l² + φ̇²·lb·cos α/l)
    前脚は lb → −(1 − lb)。Tor/J = φ̈、Fx = ẍ、Fy = ÿ + 1。
    """
    rng = np.random.default_rng(0)
    d = P.hip_offsets
    for _ in range(100):
        s = _random_state(rng)
        contact = rng.random(4) < 0.5
        ddx, ddy, ddphi = torso_accel(s, contact, P)
        al, theta = s[IDX_ALPHA], s[IDX_ALPHA] + s[4]
        published = -(
            ddphi
            + ddphi * d * np.sin(al) / P.l
            + ddx * np.cos(theta) / P.l
            + (ddy + 1.0) * np.sin(theta) / P.l
            + al * P.ks / P.l**2
            - s[5] ** 2 * d * np.cos(al) / P.l
        )
        ours = rhs(0.0, s, contact, P)[IDX_DALPHA]
        assert np.allclose(ours[~contact], published[~contact], rtol=1e-12, atol=1e-12)


def test_stance_rate_matches_published_code_formula():
    """接地脚の α̇ が公開コードの式（後脚）と数値で一致する。"""
    rng = np.random.default_rng(1)
    for _ in range(100):
        s = _random_state(rng)
        _, dx, y, dy, phi, dphi = s[:6]
        al = s[IDX_ALPHA][0]
        th2 = 2 * (al + phi)
        published = -(
            dx + 2 * dphi * y + dx * np.cos(th2) + dy * np.sin(th2)
            - dphi * P.lb * np.sin(phi) - dphi * P.lb * np.sin(2 * al + phi)
        ) / (2 * y - 2 * P.lb * np.sin(phi))  # fmt: skip
        assert np.isclose(stance_leg_rates(s, P)[0], published, rtol=1e-12, atol=1e-12)


def _stance_check(s0, contact, t_end):
    """接地相を積分し、エネルギー drift、足先の移動量、ばね力の最小値を返す。"""
    s0 = s0.copy()
    s0[IDX_DALPHA] = np.where(contact, stance_leg_rates(s0, P), s0[IDX_DALPHA])
    sol = _integrate(s0, contact, t_end)
    e = np.array([energy(s, contact, P) for s in sol.y.T])
    feet = np.array([foot_positions(s, P)[contact] for s in sol.y.T])
    forces = np.array([leg_forces(s, contact, P)[contact] for s in sol.y.T])
    rate_gap = np.abs(sol.y[IDX_DALPHA][contact, -1] - stance_leg_rates(sol.y[:, -1], P)[contact])
    return np.ptp(e), np.ptp(feet, axis=0).max(), forces.min(), rate_gap.max()


def test_symmetric_four_leg_stance_conserves_energy():
    """全脚接地・φ=0・前後左右対称: エネルギー保存、足先固定、ピッチは励起されない。"""
    s0 = np.array([0.0, 1.5, 0.85, -0.3, 0.0, 0.0, 0.2, 0.0, 0.2, 0.0, 0.2, 0.0, 0.2, 0.0])
    contact = np.ones(4, dtype=bool)
    e_drift, foot_drift, f_min, rate_gap = _stance_check(s0, contact, 0.15)
    assert f_min > 0.0  # 区間内は全脚が圧縮
    assert e_drift < 1e-9
    assert foot_drift < 1e-9
    assert rate_gap < 1e-9
    assert abs(_integrate(s0, contact, 0.15).y[4, -1]) < 1e-12


def test_asymmetric_stance_conserves_energy():
    """後脚 2 本だけ接地、ピッチあり（遊脚は前脚）: エネルギー保存、足先固定。"""
    s0 = np.array([0.0, 2.0, 0.9, -0.4, 0.08, 0.5, 0.25, 0.0, -0.3, 1.0, 0.1, 0.0, 0.2, -0.5])
    contact = np.array([True, False, True, False])
    e_drift, foot_drift, f_min, rate_gap = _stance_check(s0, contact, 0.1)
    assert f_min > 0.0
    assert e_drift < 1e-9
    assert foot_drift < 1e-9
    assert rate_gap < 1e-9
