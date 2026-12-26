# src/crane/gait.py
"""ばね脚四足の周期解を「接地・離地の時刻を未知数にする」方式で解く。

Crane の PhaseSpec / stride はイベント検出で相を進めるので、接地順序が変わる分岐を
またげない。ここではイベント検出をせず、8 つのイベント時刻を未知数に入れ、
「その時刻に足先が地面にある」ことを残差で課す（Ding & Gan の公開コードと同じ定式化。
references_gan.py の (C)。実装は自前）。接地状態は時刻の大小だけで決まるので、
接地順序が入れ替わっても残差は連続に定義される。

未知数 X（22 個、references_gan.CODE_STATE_NAMES + CODE_TIME_NAMES の順）:
    X[0:13]  apex での状態（x を除く）: ẋ, y, ẏ, φ, φ̇, 4 脚の (α, α̇)
    X[13:21] イベント時刻: 脚ごとに (接地, 離地)、脚の順は BL, FL, BR, FR
    X[21]    周期 T（apex から次の apex まで）
残差（22 本）: 周期性 13 + 各イベントでの足先高さ 8 + 終端の ẏ 1。

注意: この方式は「その時刻に足先が地面にある」ことしか課さない。接地中に脚が自然長より
伸びていないか、遊脚が地面に潜っていないかは別に確かめる必要がある（Task 3 の check_validity）。
"""

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

from crane.models.slip_quadruped import (
    IDX_DALPHA,
    N_STATE,
    SlipQuadParams,
    foot_heights,
    rhs,
    stance_leg_rates,
)

N_UNKNOWN = 22
IDX_TD = np.array([13, 15, 17, 19])  # X の中の接地時刻（BL, FL, BR, FR）
IDX_LO = IDX_TD + 1
IDX_PERIOD = 21


@dataclass
class StrideResult:
    s_end: np.ndarray  # 1 周期後の状態（14）
    s_td: np.ndarray  # 各脚の接地時の状態（4×14、α̇ リセット前）
    s_lo: np.ndarray  # 各脚の離地時の状態（4×14）
    t_td: np.ndarray  # [0, T) に畳んだ接地時刻
    t_lo: np.ndarray
    ts: np.ndarray  # 軌道（dense=True の時のみ中身あり）
    ys: np.ndarray
    contacts: np.ndarray  # ts の各点での接地フラグ（n×4）


def contact_at(t: float, t_td: np.ndarray, t_lo: np.ndarray) -> np.ndarray:
    """時刻 t での接地フラグ。接地期が周期の境界をまたぐ脚（t_td > t_lo）も扱う。"""
    inside = (t_td < t) & (t < t_lo)
    wrapped = (t > t_td) | (t < t_lo)
    return np.where(t_td <= t_lo, inside, wrapped)


def integrate_stride(
    X: np.ndarray, p: SlipQuadParams, *, rtol: float = 1e-12, dense: bool = False
) -> StrideResult:
    """X の初期状態から 1 周期積分する。接地フラグは X のイベント時刻で決め、検出はしない。"""
    period = X[IDX_PERIOD]
    t_td, t_lo = np.mod(X[IDX_TD], period), np.mod(X[IDX_LO], period)
    s = np.concatenate([[0.0], X[0:13]])  # x=0 から。並びは [x, ẋ, y, ẏ, φ, φ̇, 脚…] になる
    s_td, s_lo = np.empty((4, N_STATE)), np.empty((4, N_STATE))
    ts, ys, cs = [], [], []

    t = 0.0
    for t_next in np.unique(np.concatenate([t_td, t_lo, [period]])):
        if t_next > t:
            contact = contact_at(0.5 * (t + t_next), t_td, t_lo)
            sol = solve_ivp(
                rhs, (t, t_next), s, args=(contact, p), method="DOP853", rtol=rtol, atol=rtol
            )
            s = sol.y[:, -1].copy()
            if dense:
                ts.append(sol.t)
                ys.append(sol.y.T)
                cs.append(np.tile(contact, (sol.t.size, 1)))
        t = t_next
        lifting = t_lo == t
        landing = t_td == t
        s_lo[lifting] = s
        s_td[landing] = s
        # 接地の瞬間に α̇ を足先固定の値へ置き換える（足質量 0 なので損失なし）
        s[IDX_DALPHA[landing]] = stance_leg_rates(s, p)[landing]

    # t=0 ちょうどのイベントは周期の終端（= 次の周期の始点）の状態で評価する
    at_zero_lo, at_zero_td = t_lo == 0.0, t_td == 0.0
    s_lo[at_zero_lo] = s
    s_td[at_zero_td] = s
    empty = np.empty((0,))
    return StrideResult(
        s_end=s,
        s_td=s_td,
        s_lo=s_lo,
        t_td=t_td,
        t_lo=t_lo,
        ts=np.concatenate(ts) if dense else empty,
        ys=np.concatenate(ys) if dense else empty,
        contacts=np.concatenate(cs) if dense else empty,
    )


def gait_residual(X: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """周期解の残差（22 本）: 周期性 13、接地・離地時の足先高さ 8、終端の ẏ。"""
    r = integrate_stride(X, p)
    legs = np.arange(4)
    foot_td = np.array([foot_heights(r.s_td[i], p)[i] for i in legs])
    foot_lo = np.array([foot_heights(r.s_lo[i], p)[i] for i in legs])
    return np.concatenate([r.s_end[1:] - X[0:13], foot_td, foot_lo, [r.s_end[3]]])


@dataclass
class GaitSolution:
    X: np.ndarray
    residual_norm: float
    converged: bool
    history: list[float] = field(default_factory=list)  # 反復ごとの残差ノルム


def residual_jacobian(fun, X: np.ndarray, r0: np.ndarray, *, h: float = 1e-7) -> np.ndarray:
    """前進差分の Jacobian。積分誤差（〜1e-12）に対して h=1e-7 なら相対誤差は 1e-5 程度。"""
    jac = np.empty((r0.size, X.size))
    for j in range(X.size):
        Xh = X.copy()
        Xh[j] += h
        jac[:, j] = (fun(Xh) - r0) / h
    return jac


def newton_min_norm(
    fun, X0: np.ndarray, *, tol: float = 1e-10, max_iter: int = 30, rcond: float = 1e-8
) -> GaitSolution:
    """最小ノルムの Newton 法（後退つき）。Jacobian が特異でも、解の族の中で X0 に近い点へ進む。"""
    X = np.asarray(X0, dtype=float).copy()
    r = fun(X)
    history = [float(np.linalg.norm(r))]
    for _ in range(max_iter):
        if history[-1] < tol:
            break
        step = -np.linalg.lstsq(residual_jacobian(fun, X, r), r, rcond=rcond)[0]
        scale = 1.0
        while scale > 1e-4:  # 残差が減るまで歩幅を半分にする
            r_new = fun(X + scale * step)
            if np.linalg.norm(r_new) < history[-1]:
                break
            scale /= 2.0
        else:
            break  # 減らせなかった。打ち切り（converged=False で返る）
        X, r = X + scale * step, r_new
        history.append(float(np.linalg.norm(r)))
    return GaitSolution(
        X=X, residual_norm=history[-1], converged=history[-1] < tol, history=history
    )


def solve_gait(X0: np.ndarray, p: SlipQuadParams, *, tol: float = 1e-10) -> GaitSolution:
    """X0 の近くの周期解を求める。

    保存系なので周期解は 1 パラメータ族をなし、Jacobian は特異。最小ノルムの Newton 法は
    族の中で X0 に近い 1 点へ収束する。族の中の位置を指定したい時は continuation.py の
    球面拘束を使う。
    """
    return newton_min_norm(lambda X: gait_residual(X, p), X0, tol=tol)


def identify_gait(X: np.ndarray, *, tol: float = 1e-6) -> str:
    """接地時刻の一致と apex の φ̇ の符号から機械的にラベルを付ける（公開コードと同じ規則）。

    これは時刻パターンの分類であって、歩容としての判定ではない（判定は動画でぽんぽこ殿が行う）。
        PF: 4 脚同時、B: 後 2 脚同時かつ前 2 脚同時、F: 後 2 脚のみ同時（前脚がばらける）、
        H: 前 2 脚のみ同時（後脚がばらける）、G: どれも同時でない。
        末尾の G / E は apex で φ̇ > 0 / φ̇ < 0（|φ̇| < 1e-9 なら付けない）。
    """
    td_bl, td_fl, td_br, td_fr = X[IDX_TD]
    hind = abs(td_bl - td_br) < tol
    front = abs(td_fl - td_fr) < tol
    if hind and front and abs(td_bl - td_fl) < tol:
        base = "PF"
    elif hind and front:
        base = "B"
    elif hind:
        base = "F"
    elif front:
        base = "H"
    else:
        base = "G"
    dphi = X[4]
    return base + ("" if abs(dphi) < 1e-9 else "G" if dphi > 0 else "E")


def in_place_pronk(y_apex: float, p: SlipQuadParams) -> np.ndarray:
    """その場 pronk（ẋ=0、φ=0、全脚 α=0、4 脚同時）の解析解を X の形で返す。

    4 脚が鉛直に揃うので、剛性 4k の 1 次元ばね質点の跳躍に帰着する:
        落下: 高さ y_apex から l まで。t_f = v = √(2(y_apex − l))
        接地: ü = −4k·u（u は釣り合い高さ l − 1/(4k) からの変位）。
              u(0) = 1/(4k)、u̇(0) = −v から u = R·cos(ωt + δ)、ω = √(4k)、
              δ = atan2(v/ω, 1/(4k))。u が初期値に戻るまで t_s = 2(π − δ)/ω
        周期: T = 2·t_f + t_s
    """
    v = np.sqrt(2.0 * (y_apex - p.l))
    omega = np.sqrt(4.0 * p.k)
    t_stance = 2.0 * (np.pi - np.arctan2(v / omega, 1.0 / (4.0 * p.k))) / omega
    X = np.zeros(N_UNKNOWN)
    X[1] = y_apex
    X[IDX_TD] = v
    X[IDX_LO] = v + t_stance
    X[IDX_PERIOD] = 2.0 * v + t_stance
    return X
