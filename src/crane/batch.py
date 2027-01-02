"""多数の初期値を同時に 1 歩進める一括 stride 写像（basin・統計用）。

stride.py（適応刻み、1 本ずつ）と同じ相機械を、固定刻み RK4 で配列ごと進める。
不動点と固有値には stride.py を使い、こちらは分類や統計に使う（1 歩後の誤差は 1e-8 程度）。
"""

from dataclasses import dataclass

import numpy as np

from crane.model import HybridModel, PhaseSpec
from crane.stride import T_BURN

LOCATE_ITERS = 8  # 刻み 5e-3 の中の交差は 8 回で時刻 1e-12 s 程度まで決まる


@dataclass(frozen=True)
class BatchStride:
    x_end: np.ndarray  # shape (n_state, N)。歩けなかった列は NaN
    walked: np.ndarray  # shape (N,)。最終相の衝突まで到達したか
    t_step: np.ndarray  # shape (N,)


def _rk4(phase: PhaseSpec, x: np.ndarray, h: np.ndarray) -> np.ndarray:
    def f(z):
        return np.array(np.broadcast_arrays(*phase.dynamics(0.0, z)))

    k1 = f(x)
    k2 = f(x + 0.5 * h * k1)
    k3 = f(x + 0.5 * h * k2)
    k4 = f(x + h * k3)
    return x + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def _locate(phase: PhaseSpec, x: np.ndarray, h: np.ndarray, g0: np.ndarray, g1: np.ndarray):
    """刻みの中の g=0 交差を Illinois 法で挟み、(交差までの時間, 交差点の状態) を返す。"""
    lo, hi, g_lo, g_hi = np.zeros_like(h), h.copy(), g0.copy(), g1.copy()
    t, was_left = h, None
    for _ in range(LOCATE_ITERS):
        span = g_lo - g_hi
        t = np.where(span == 0.0, hi, lo + (hi - lo) * g_lo / np.where(span == 0.0, 1.0, span))
        g = phase.event_value(_rk4(phase, x, t))
        left = g * g_lo > 0.0  # 交差は t より後ろ
        # 同じ側が 2 回続けて動いたら、動かない側の値を半分にして片側だけ縮む遅い収束を避ける
        half = np.where(left == was_left, 0.5, 1.0) if was_left is not None else 1.0
        g_lo, g_hi = np.where(left, g, half * g_lo), np.where(left, half * g_hi, g)
        lo, hi = np.where(left, t, lo), np.where(left, hi, t)
        was_left = left
    return t, _rk4(phase, x, t)


def stride_batch(
    model: HybridModel, x0: np.ndarray, *, dt: float = 5e-3, t_max: float = 10.0
) -> BatchStride:
    """x0（n_state, N）の各列を 1 歩進める。転倒・時間切れ・発散した列は walked=False。"""
    x = np.array(x0, dtype=float)
    n = x.shape[1]
    x_end, walked, t = np.full_like(x, np.nan), np.zeros(n, dtype=bool), np.zeros(n)

    with np.errstate(all="ignore"):
        active = np.arange(n)
        for phase in model.phases:
            arrived = []
            fresh = np.ones(active.size, dtype=bool)  # 相の冒頭は g=0 上なので検出を休む
            while active.size:
                z = x[:, active]
                h = np.where(fresh, T_BURN, dt)
                z_new = _rk4(phase, z, h)
                g0 = phase.event_value(z)
                g1 = phase.event_value(z_new)
                crossed = ~fresh & (g0 * g1 <= 0.0)
                fresh_now, fresh = fresh, np.zeros(active.size, dtype=bool)

                done = np.zeros(active.size, dtype=bool)
                j = np.flatnonzero(crossed)
                if j.size:
                    h_e, z_e = _locate(phase, z[:, j], h[j], g0[j], g1[j])
                    ok = np.asarray(phase.event_accept(z_e), dtype=bool)
                    hit = j[ok]
                    done[hit] = True
                    h[hit] = h_e[ok]
                    z_new[:, hit] = phase.impact(z_e[:, ok])

                x[:, active] = z_new
                t[active] += h
                alive = np.isfinite(z_new).all(axis=0) & (t[active] < t_max)
                if phase.abort_value is not None:
                    a0, a1 = phase.abort_value(z), phase.abort_value(z_new)
                    alive &= (
                        done | fresh_now | ~((a0 > 0.0) & (a1 <= 0.0) & phase.abort_accept(z_new))
                    )
                if model.fall_margin is not None:
                    alive &= model.fall_margin(z_new) > 0.0
                arrived.append(active[done & alive])
                keep = alive & ~done
                active, fresh = active[keep], fresh[keep]
            active = np.sort(np.concatenate(arrived)) if arrived else active

    walked[active] = True
    x_end[:, active] = x[:, active]
    return BatchStride(x_end=x_end, walked=walked, t_step=np.where(walked, t, np.nan))
