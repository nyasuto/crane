# src/crane/continuation.py
"""保存系の周期解の枝を追跡する（割線予測 + 球面拘束の修正子）。

保存系の周期解は 1 パラメータ族（枝）をなすので、gait_residual だけでは枝の上の位置が
決まらない。直前の解からの距離を radius に固定する残差を 1 本足して、枝に沿って 1 点ずつ進む。
距離は apex の状態 13 成分で測る（イベント時刻は含めない。公開コードと同じ取り方）。
折り返し（速度が極値を取る点）も、枝に沿った距離で進むのでそのまま通過できる。
"""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from crane.gait import (
    check_validity,
    gait_residual,
    identify_gait,
    in_place_pronk,
    residual_jacobian,
    solve_gait,
)
from crane.models.slip_quadruped import SlipQuadParams

N_DIST = 13  # 距離を測る成分（apex の状態）


@dataclass
class Branch:
    X: np.ndarray  # 枝の上の解（n×22、追跡した順）
    stop_reason: str
    residuals: np.ndarray  # 各点の残差ノルム
    radii: np.ndarray  # 各点に進んだ時の歩幅

    @property
    def speeds(self) -> np.ndarray:
        return self.X[:, 0]


def corrector_step(
    X_prev: np.ndarray, X_pred: np.ndarray, p: SlipQuadParams, radius: float, *, tol: float
):
    """X_pred の近くで、X_prev から距離 radius にある周期解を求める。"""

    def sphere(X):
        return np.linalg.norm(X[:N_DIST] - X_prev[:N_DIST]) - radius

    return solve_gait(X_pred, p, extra=sphere, tol=tol)


def trace_branch(
    X1: np.ndarray,
    X2: np.ndarray,
    p: SlipQuadParams,
    *,
    radius: float = 0.05,
    max_steps: int = 200,
    speed_range: tuple[float, float] = (-0.1, 10.0),
    min_radius: float = 1e-3,
    tol: float = 1e-9,
    stop_when: Callable[[np.ndarray, np.ndarray], str | None] | None = None,
    log: Callable[[str], None] | None = None,
) -> Branch:
    """X1 → X2 の向きに枝を追跡する。X1, X2 は枝の上の近い 2 点（収束済みの解）。

    修正子が収束しなければ歩幅を半分にして同じ点からやり直す。成功が続けば元の歩幅まで戻す。
    停止理由（stop_reason）: "max_steps" / "speed_range" / "corrector_failed" / "invalid: …" /
    "closed"（始点に戻った）/ stop_when が返した文字列。
    stop_when(X_prev, X_new) は新しい点を枝に加えた後に呼ばれる（分岐検出などに使う）。
    """
    xs = [np.asarray(X1, dtype=float), np.asarray(X2, dtype=float)]
    residuals, radii = [0.0, 0.0], [0.0, float(np.linalg.norm(xs[1][:N_DIST] - xs[0][:N_DIST]))]
    step = radius
    reason = "max_steps"

    while len(xs) < max_steps + 2:
        direction = xs[-1] - xs[-2]
        direction /= np.linalg.norm(direction[:N_DIST])
        sol = corrector_step(xs[-1], xs[-1] + step * direction, p, step, tol=tol)
        # 予測と逆向き（来た道を戻る解）に落ちた場合も失敗として扱う
        went_back = np.dot(sol.X[:N_DIST] - xs[-1][:N_DIST], direction[:N_DIST]) < 0
        if not sol.converged or went_back:
            step /= 2.0
            if step < min_radius:
                reason = "corrector_failed"
                break
            continue

        xs.append(sol.X)
        residuals.append(sol.residual_norm)
        radii.append(step)
        if log is not None:
            log(
                f"step {len(xs) - 2:4d}  speed={sol.X[0]:8.4f}  y={sol.X[1]:.4f}  "
                f"dphi={sol.X[4]:+.4f}  T={sol.X[21]:.4f}  {identify_gait(sol.X):3s}  "
                f"res={sol.residual_norm:.1e}  radius={step:.4f}  iters={len(sol.history) - 1}"
            )

        validity = check_validity(sol.X, p)
        if not validity.ok:
            reason = "invalid: " + "; ".join(validity.violations)
            break
        if not speed_range[0] <= sol.X[0] <= speed_range[1]:
            reason = "speed_range"
            break
        if len(xs) > 4 and np.linalg.norm(sol.X[:N_DIST] - xs[0][:N_DIST]) < step:
            reason = "closed"
            break
        if stop_when is not None and (why := stop_when(xs[-2], xs[-1])) is not None:
            reason = why
            break
        step = min(radius, step * 2.0)

    return Branch(
        X=np.array(xs), stop_reason=reason, residuals=np.array(residuals), radii=np.array(radii)
    )


def start_pronk_branch(
    p: SlipQuadParams, *, y_guess: float = 1.1, speeds: tuple[float, float] = (0.05, 0.10)
) -> tuple[np.ndarray, np.ndarray]:
    """前進 pronk の枝の最初の 2 点を、その場 pronk の解析解から速度を固定して求める。

    その場 pronk は apex 高さを自由に選べる族だが、前進 pronk の枝はそのうち 1 点（遊脚の
    振動と跳躍の周期が合う高さ）からしか生えない。速度を小さな値に固定して解くと、
    高さは解の側で決まる。y_guess によっては別の前進 pronk の族に収束する。
    """

    points = []
    X0 = in_place_pronk(y_guess, p)
    for speed in speeds:
        X0 = X0.copy()
        X0[0] = speed
        sol = solve_gait(X0, p, extra=lambda X, v=speed: X[0] - v)
        if not sol.converged:
            raise RuntimeError(f"pronk start failed at speed {speed}: {sol.history}")
        points.append(sol.X)
        X0 = sol.X
    return points[0], points[1]


def energy_left_null(X: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    """gait_residual の Jacobian の左零ベクトル（エネルギー保存に由来する残差の冗長性）。

    どんな X でも 1 周期の前後でエネルギーは 1 次まで変わらない（接地・離地のずれによる
    ばねエネルギーの跳びは 2 次）。よって周期性の残差の ∇E 方向の成分は常に 1 次で 0 になり、
    u = ∇E（apex の状態 13 成分、残りは 0）が左零ベクトルになる。
    """
    u = np.zeros(X.size)
    u[0], u[1], u[2], u[4] = X[0], 1.0, X[2], p.J * X[4]
    return u / np.linalg.norm(u)


def _bordered(X: np.ndarray, tangent: np.ndarray, p: SlipQuadParams) -> np.ndarray:
    r0 = gait_residual(X, p)
    jac = residual_jacobian(lambda Y: gait_residual(Y, p), X, r0)
    n = X.size
    bordered = np.zeros((n + 1, n + 1))
    bordered[:n, :n] = jac
    bordered[:n, n] = energy_left_null(X, p)
    bordered[n, :n] = tangent / np.linalg.norm(tangent)
    return bordered


def bifurcation_indicator(X: np.ndarray, tangent: np.ndarray, p: SlipQuadParams) -> float:
    """枝の上で符号を変える所が分岐点になる指標（符号つきの最小特異値）。

    保存系なので Jacobian J（22×22）は正則点でも階数 21（右零ベクトル = 枝の接線、左零ベクトル =
    energy_left_null）。この自明な零方向を縁取りで除いた 23×23 行列 [[J, u], [tᵀ, 0]] は
    正則点で正則、分岐点で特異になる。折り返し（速度の極値）では特異にならない。
    """
    bordered = _bordered(X, tangent, p)
    sign, _ = np.linalg.slogdet(bordered)
    return float(sign * np.linalg.svd(bordered, compute_uv=False)[-1])


@dataclass
class Bifurcation:
    X: np.ndarray  # 分岐点の近似（枝の 2 点を指標の零点で線形補間して修正した解）
    null: np.ndarray  # 枝から外れる方向（22、ノルム 1）
    index: int  # 枝の何番目の点の直後か
    indicator: tuple[float, float]  # 挟んだ 2 点での指標

    @property
    def speed(self) -> float:
        return float(self.X[0])


def find_bifurcations(
    branch_X: np.ndarray,
    p: SlipQuadParams,
    *,
    stride: int = 1,
    log: Callable[[str], None] | None = None,
) -> list[Bifurcation]:
    """枝に沿って指標の符号変化を探し、分岐点と枝から外れる方向を返す。

    stride > 1 なら stride 点おきに指標を計算する（指標 1 回 = 残差 23 回ぶんの計算）。
    枝の両端の点は接線を片側差分で取る。
    """
    idx = list(range(0, len(branch_X), stride))
    if idx[-1] != len(branch_X) - 1:
        idx.append(len(branch_X) - 1)
    values = []
    for i in idx:
        lo, hi = max(i - 1, 0), min(i + 1, len(branch_X) - 1)
        values.append(bifurcation_indicator(branch_X[i], branch_X[hi] - branch_X[lo], p))
        if log is not None:
            log(f"indicator  point {i:4d}  speed={branch_X[i, 0]:8.4f}  value={values[-1]:+.4e}")

    found = []
    for (i, a), (j, b) in zip(zip(idx, values, strict=True), zip(idx[1:], values[1:], strict=True)):
        if a * b >= 0:
            continue
        w = a / (a - b)  # 指標が 0 になる位置（線形補間）
        tangent = branch_X[j] - branch_X[i]
        guess = branch_X[i] + w * tangent
        # 枝の上に戻す: 接線方向の位置を固定して解く
        unit = tangent / np.linalg.norm(tangent)
        sol = solve_gait(guess, p, extra=lambda X, g=guess, t=unit: t @ (X - g))
        X_star = sol.X if sol.converged else guess
        _, _, vt = np.linalg.svd(_bordered(X_star, tangent, p))
        null = vt[-1, : X_star.size]
        found.append(
            Bifurcation(X=X_star, null=null / np.linalg.norm(null), index=i, indicator=(a, b))
        )
    return found


def switch_branch(
    bif: Bifurcation, p: SlipQuadParams, *, eps: float = 0.02, sign: float = 1.0
) -> tuple[np.ndarray, np.ndarray] | None:
    """分岐点から null 方向へ外れた枝の最初の 2 点を返す。乗れなければ None。

    null 方向の変位を eps、2·eps に固定して解く。sign = ±1 で反対側の枝を選ぶ
    （対称性が破れる分岐では、鏡像の解か、別の歩容の枝になる）。
    """
    points = []
    for k in (1.0, 2.0):
        offset = sign * k * eps
        guess = bif.X + offset * bif.null if not points else 2.0 * points[0] - bif.X
        sol = solve_gait(guess, p, extra=lambda X, d=offset: bif.null @ (X - bif.X) - d)
        if not sol.converged:
            return None
        points.append(sol.X)
    return points[0], points[1]
