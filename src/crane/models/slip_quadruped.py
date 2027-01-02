# src/crane/models/slip_quadruped.py
"""剛体胴 + 無質量ばね脚 4 本の矢状面四足（Ding & Gan 2024 型）。保存系。

無次元化: 胴質量 1、g = 1、胴長 1。規約は公開コードに合わせる（references_gan.py の (C)）。
式は本ファイルで sympy から自前導出する。公開コードは移植しない。

状態 s（14 個）:
    [x, ẋ, y, ẏ, φ, φ̇, α_BL, α̇_BL, α_FL, α̇_FL, α_BR, α̇_BR, α_FR, α̇_FR]
    (x, y) は胴 COM、φ は胴ピッチ（反時計回り正）。脚の順は後左、前左、後右、前右。
    α は胴に対する脚角。脚の絶対角 θ = α + φ は鉛直下向きから測り、足先 = hip + ℓ·(sin θ, −cos θ)。
    hip（後脚の付け根）は COM から胴軸に沿って −lb、肩（前脚）は +(1 − lb)。

接地脚（contact=True）:
    足先は地面の 1 点に固定。脚長は ℓ = hip 高さ / cos θ で決まり、ばね力 k·(l − ℓ) が
    足先から hip の向きに胴へ働く。α は独立な自由度ではなく、足先固定の拘束から
    α̇, α̈ が胴の運動で決まる（_build の stance 側）。

遊脚（contact=False）:
    長さ l の振り子（足先質量 m_o）が hip のねじりばね κ で胴につながる。
    κ = ks·m_o と置くと運動方程式は m_o で割り切れ、m_o → 0 でも α の式はそのまま残る。
    胴への反力は m_o に比例して消えるので、遊脚は胴の運動に影響しない。
    遊脚のエネルギーも m_o に比例して消えるため、energy() には含めない。

接地・離地の切替は呼び出し側（gait.py）が contact フラグで与える。接地の瞬間に α̇ を
stance_leg_rates() の値へ置き換える（足質量 0 なので衝突損失は無い）。
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import sympy as sp

LEGS: tuple[str, ...] = ("BL", "FL", "BR", "FR")
N_STATE = 14
IDX_ALPHA = np.array([6, 8, 10, 12])
IDX_DALPHA = IDX_ALPHA + 1


@dataclass(frozen=True)
class SlipQuadParams:
    k: float = 10.0  # 脚ばねの剛性（1 脚あたり）
    ks: float = 20.0  # 振り出しばね κ/m_o（遊脚の固有振動数は √ks / l）
    J: float = 2.0  # 胴のピッチ慣性
    l: float = 1.0  # 脚の自然長（胴長 = 1）
    lb: float = 0.5  # COM から hip までの距離

    @property
    def hip_offsets(self) -> np.ndarray:
        """各脚の付け根の、COM からの胴軸方向の符号つき距離。"""
        return np.array([-self.lb, 1.0 - self.lb, -self.lb, 1.0 - self.lb])


def _solve_linear(expr, x):
    """x について 1 次の式 expr = 0 を解く（係数を直接読む。sp.solve の簡約が遅いため）。"""
    return -expr.subs(x, 0) / expr.diff(x)


@lru_cache(maxsize=1)
def _build():
    """1 脚ぶんの式を記号導出して lambdify する。d は付け根の符号つき距離。"""
    t = sp.Symbol("t")
    d, length, ks = sp.symbols("d l ks")
    xf, yf, phf, alf = (sp.Function(n)(t) for n in ("x", "y", "phi", "alpha"))
    theta = alf + phf
    hip = sp.Matrix([xf + d * sp.cos(phf), yf + d * sp.sin(phf)])

    # plain symbols への置換（高階の微分から先に置き換える）
    y, phi, al = sp.symbols("y phi alpha")
    dx, dy, dphi, dal = sp.symbols("dx dy dphi dalpha")
    ddx, ddy, ddphi, ddal = sp.symbols("ddx ddy ddphi ddalpha")
    to_sym = [
        (xf.diff(t, 2), ddx), (yf.diff(t, 2), ddy), (phf.diff(t, 2), ddphi),
        (alf.diff(t, 2), ddal),
        (xf.diff(t), dx), (yf.diff(t), dy), (phf.diff(t), dphi), (alf.diff(t), dal),
        (yf, y), (phf, phi), (alf, al),
    ]  # fmt: skip

    # --- 接地脚: 足先の水平位置 hip_x + hip_y·tan θ が一定 ---
    foot_x = hip[0] + hip[1] * sp.tan(theta)
    dal_st = _solve_linear(foot_x.diff(t).subs(to_sym), dal)
    ddal_st = _solve_linear(foot_x.diff(t, 2).subs(to_sym), ddal).subs(dal, dal_st)
    f_stance = sp.lambdify(
        (y, phi, al, dx, dy, dphi, ddx, ddy, ddphi, d), [dal_st, ddal_st], "numpy", cse=True
    )

    # --- 遊脚: 胴の運動を与えた足先質量の振り子（m_o で割った Lagrangian） ---
    foot = hip + length * sp.Matrix([sp.sin(theta), -sp.cos(theta)])
    v = foot.diff(t)
    lagr = v.dot(v) / 2 - foot[1] - ks * alf**2 / 2  # g = 1、κ/m_o = ks
    eom = (lagr.diff(alf.diff(t)).diff(t) - lagr.diff(alf)).subs(to_sym)
    ddal_sw = sp.simplify(_solve_linear(eom, ddal))
    f_swing = sp.lambdify(
        (phi, al, dphi, ddx, ddy, ddphi, d, length, ks), ddal_sw, "numpy", cse=True
    )

    return f_stance, f_swing


def hip_heights(s: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """4 脚の付け根の高さ。"""
    return s[2] + p.hip_offsets * np.sin(s[4])


def foot_heights(s: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """自然長に伸びた脚の足先の高さ。0 を横切る時が接地・離地。"""
    return hip_heights(s, p) - p.l * np.cos(s[IDX_ALPHA] + s[4])


def foot_height_rates(s: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """foot_heights の時間微分（状態の α̇ をそのまま使う）。接地は負、離地は正で 0 を横切る。"""
    theta = s[IDX_ALPHA] + s[4]
    hip_rate = s[3] + p.hip_offsets * np.cos(s[4]) * s[5]
    return hip_rate + p.l * np.sin(theta) * (s[IDX_DALPHA] + s[5])


def foot_positions(s: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """接地脚とみなした時の足先の水平位置（脚を地面まで伸ばした交点）。"""
    hip_x = s[0] + p.hip_offsets * np.cos(s[4])
    return hip_x + hip_heights(s, p) * np.tan(s[IDX_ALPHA] + s[4])


def leg_forces(s: np.ndarray, contact: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """4 脚のばね力（圧縮で正、遊脚は 0）。負になったら離地しているべき状態。"""
    leg_len = hip_heights(s, p) / np.cos(s[IDX_ALPHA] + s[4])
    return np.where(contact, p.k * (p.l - leg_len), 0.0)


def torso_accel(
    s: np.ndarray, contact: np.ndarray, p: SlipQuadParams
) -> tuple[float, float, float]:
    """胴の (ẍ, ÿ, φ̈)。"""
    theta = s[IDX_ALPHA] + s[4]
    f = leg_forces(s, contact, p)
    fx = -np.sum(f * np.sin(theta))
    fy = np.sum(f * np.cos(theta))
    torque = np.sum(p.hip_offsets * f * np.cos(s[IDX_ALPHA]))  # r × F = d·F·cos(θ − φ)
    return fx, fy - 1.0, torque / p.J


def stance_leg_rates(s: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """4 脚それぞれを接地脚とみなした時の α̇（足先固定の拘束から）。接地時のリセットに使う。"""
    f_stance, _ = _build()
    rate, _ = f_stance(s[2], s[4], s[IDX_ALPHA], s[1], s[3], s[5], 0.0, 0.0, 0.0, p.hip_offsets)
    return rate


def rhs(t: float, s: np.ndarray, contact: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """ṡ。contact は長さ 4 の bool（LEGS の順）。接地脚の α̇ は状態ではなく拘束の値を使う。"""
    f_stance, f_swing = _build()
    ddx, ddy, ddphi = torso_accel(s, contact, p)
    al, d = s[IDX_ALPHA], p.hip_offsets
    dal_st, ddal_st = f_stance(s[2], s[4], al, s[1], s[3], s[5], ddx, ddy, ddphi, d)
    ddal_sw = f_swing(s[4], al, s[5], ddx, ddy, ddphi, d, p.l, p.ks)

    out = np.empty(N_STATE)
    out[0:6] = [s[1], ddx, s[3], ddy, s[5], ddphi]
    out[IDX_ALPHA] = np.where(contact, dal_st, s[IDX_DALPHA])
    out[IDX_DALPHA] = np.where(contact, ddal_st, ddal_sw)
    return out


def energy(s: np.ndarray, contact: np.ndarray, p: SlipQuadParams) -> float:
    """胴の運動・位置エネルギー + 接地脚のばねエネルギー。"""
    spring = np.sum(leg_forces(s, contact, p) ** 2) / (2 * p.k)
    return float((s[1] ** 2 + s[3] ** 2 + p.J * s[5] ** 2) / 2 + s[2] + spring)
