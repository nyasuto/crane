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
    foot_height_rates,
    foot_heights,
    leg_forces,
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


def solve_gait(
    X0: np.ndarray, p: SlipQuadParams, *, extra=None, tol: float = 1e-10
) -> GaitSolution:
    """X0 の近くの周期解を求める。

    保存系なので周期解は 1 パラメータ族をなし、Jacobian は特異。最小ノルムの Newton 法は
    族の中で X0 に近い 1 点へ収束する。族の中の位置を決めたい時は、追加の残差を返す関数
    extra(X) を渡す（例: 速度の固定、continuation.py の球面拘束）。
    """
    if extra is None:
        return newton_min_norm(lambda X: gait_residual(X, p), X0, tol=tol)
    return newton_min_norm(
        lambda X: np.concatenate([gait_residual(X, p), np.atleast_1d(extra(X))]), X0, tol=tol
    )


def gait_energy(X: np.ndarray, p: SlipQuadParams) -> float:
    """周期解の全エネルギー（apex は飛行中なので胴の運動 + 位置エネルギーのみ）。"""
    return float((X[0] ** 2 + X[2] ** 2 + p.J * X[4] ** 2) / 2 + X[1])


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


@dataclass
class Validity:
    violations: list[str]  # 物理的に成り立たない点（空なら妥当）
    min_stance_force: float  # 接地中のばね力の最小値（負なら脚が地面を引っ張っている）
    scuff_depth: float  # 遊脚の足先が地面より下に潜る深さの最大値（0 なら潜らない）

    @property
    def ok(self) -> bool:
        return not self.violations


def check_validity(X: np.ndarray, p: SlipQuadParams, *, tol: float = 1e-8) -> Validity:
    """時刻未知数方式の解が物理的に成り立つかを調べる。

    violations に入れるもの: イベント時刻が 1 周期の外、接地が足先の下降中でない、
    離地が上昇中でない、接地中にばね力が負。
    遊脚の潜り込み（scuffing）は violations に入れず scuff_depth に記録する。このモデルの
    遊脚は自然長のまま振れるので、胴が低い解では足先が地面の下を通る。文献の例解も同じで、
    モデルが無視している現象として扱われている（計画の Task 3 の結果を参照）。
    """
    violations: list[str] = []
    period = X[IDX_PERIOD]
    times = np.concatenate([X[IDX_TD], X[IDX_LO]])
    if period <= 0 or np.any(times < -tol) or np.any(times > period + tol):
        violations.append("event time outside one period")

    r = integrate_stride(X, p, dense=True)
    for i, leg in enumerate(("BL", "FL", "BR", "FR")):
        if foot_height_rates(r.s_td[i], p)[i] >= 0:
            violations.append(f"{leg} touchdown while foot is rising")
        if foot_height_rates(r.s_lo[i], p)[i] <= 0:
            violations.append(f"{leg} liftoff while foot is descending")

    forces = np.array([leg_forces(s, c, p) for s, c in zip(r.ys, r.contacts, strict=True)])
    min_force = float(np.where(r.contacts, forces, np.inf).min())
    if min_force < -tol:
        violations.append(f"negative stance force {min_force:.3e}")

    heights = np.array([foot_heights(s, p) for s in r.ys])
    scuff = float(max(0.0, -np.where(r.contacts, np.inf, heights).min()))
    return Validity(violations=violations, min_stance_force=min_force, scuff_depth=scuff)


@dataclass
class EventRun:
    s_end: np.ndarray
    contact_end: np.ndarray
    events: list[tuple[float, str, str]]  # (時刻, 脚, "TD" / "LO")
    ts: np.ndarray
    ys: np.ndarray


def simulate_events(
    s0: np.ndarray,
    contact0: np.ndarray,
    p: SlipQuadParams,
    t_end: float,
    *,
    rtol: float = 1e-12,
    max_events: int = 200,
) -> EventRun:
    """イベント駆動の前進シミュレーション。integrate_stride とは独立に接地・離地を検出する。

    規則は素朴な物理のまま: 遊脚の足先が下降しながら地面に達したら接地、接地脚の足先高さ
    （= 脚が自然長に戻る高さ）を上向きに横切ったら離地。遊脚の潜り込みを無視する規則は
    入れていないので、scuff_depth > 0 の解はこの規則では再現されない（早く接地する）。
    """
    s, contact, t = np.asarray(s0, dtype=float).copy(), np.asarray(contact0, dtype=bool).copy(), 0.0
    events: list[tuple[float, str, str]] = []
    ts, ys = [np.array([0.0])], [s[None, :]]
    names = ("BL", "FL", "BR", "FR")

    def make_event(i: int, direction: float):
        def event(_t, state, _contact, _p):
            return foot_heights(state, p)[i]

        event.terminal = True
        event.direction = direction
        return event

    while t < t_end and len(events) < max_events:
        guards = [make_event(i, 1.0 if contact[i] else -1.0) for i in range(4)]
        sol = solve_ivp(
            rhs, (t, t_end), s, args=(contact.copy(), p), method="DOP853",
            rtol=rtol, atol=rtol, events=guards,
        )  # fmt: skip
        t, s = sol.t[-1], sol.y[:, -1].copy()
        ts.append(sol.t)
        ys.append(sol.y.T)
        if sol.status != 1:
            break
        # 同時刻のイベントをまとめて処理する（足先が地面上にあり、向きが合う脚すべて）
        on_ground = np.abs(foot_heights(s, p)) < 1e-9
        rate = foot_height_rates(s, p)
        landing = on_ground & ~contact & (rate < 0)
        lifting = on_ground & contact & (rate > 0)
        s[IDX_DALPHA[landing]] = stance_leg_rates(s, p)[landing]
        for i in np.flatnonzero(landing | lifting):
            events.append((float(t), names[i], "TD" if landing[i] else "LO"))
        contact = (contact | landing) & ~lifting
    return EventRun(
        s_end=s, contact_end=contact, events=events, ts=np.concatenate(ts), ys=np.concatenate(ys)
    )
