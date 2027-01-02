# src/crane/basin.py
"""Basin of attraction の分類とスライス計算。

各 Poincaré 断面点から stride 写像を前進反復し「収束 / 転倒 / 未決」を分類する。
basin_slice は全点を配列で同時に進める（batch.py）。classify_ic は 1 点ずつ高精度に積分する
検算用で、両者の一致は tests/test_batch.py で確かめる。

未決（UNDECIDED）は「反復の上限までに決まらなかった」であって、転倒でも非収束でもない。
上限が足りないと収束の遅いサイクルの basin を小さく見せる（issue #47）。
"""

from __future__ import annotations

import warnings
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from crane.batch import stride_batch
from crane.model import HybridModel
from crane.search import section_jacobian
from crane.stride import StrideError, stride

CONVERGED = 0
FELL = 1
UNDECIDED = 2

UNDECIDED_WARN = 0.01  # 未決率がこれを超えたら警告する
MAX_STRIDES_CAP = 2000


def classify_ic(
    model: HybridModel,
    y0: np.ndarray,
    fixed_point: np.ndarray,
    *,
    max_strides: int = 20,
    converge_tol: float = 1e-3,
) -> int:
    """断面点 y0 から stride を最大 max_strides 反復し basin 分類を返す。

    deviation<converge_tol で CONVERGED / StrideError で FELL /
    上限まで未収束で UNDECIDED。

    収束判定は一発ヒューリスティック: 軌道が一時的に converge_tol 以内を
    通過しただけでも CONVERGED と判定する。局所安定な固定点に対する標準的
    かつ安全な basin ヒューリスティックである。
    """
    fp = np.asarray(fixed_point, dtype=float)
    x = model.lift(np.asarray(y0, dtype=float))
    for _ in range(max_strides):
        try:
            x = stride(model, x).x_end
        except StrideError:
            return FELL
        if np.linalg.norm(model.project(x) - fp) < converge_tol:
            return CONVERGED
    return UNDECIDED


def strides_to_converge(
    eigenvalues: np.ndarray, start: float, converge_tol: float, *, margin: float = 2.0
) -> int:
    """ずれ start が線形の減衰で converge_tol に届く歩数に余裕 margin を掛けた反復上限。"""
    lam = float(np.max(np.abs(eigenvalues)))
    if lam >= 1.0:
        raise ValueError(f"不安定なサイクル（max|λ|={lam:.3f}）に basin は定義できない")
    n = np.log(converge_tol / start) / np.log(max(lam, 1e-6))
    return int(np.clip(np.ceil(margin * n), 20, MAX_STRIDES_CAP))


def classify_batch(
    model: HybridModel,
    y0: np.ndarray,
    fixed_point: np.ndarray,
    *,
    max_strides: int,
    converge_tol: float = 1e-3,
    dt: float = 5e-3,
) -> np.ndarray:
    """断面点の列 y0（n_section, N）を一括で分類する。判定規則は classify_ic と同じ。"""
    fp = np.asarray(fixed_point, dtype=float)[:, None]
    x = model.lift(np.asarray(y0, dtype=float))
    codes = np.full(x.shape[1], UNDECIDED)
    active = np.arange(x.shape[1])
    for _ in range(max_strides):
        if not active.size:
            break
        r = stride_batch(model, x, dt=dt)
        codes[active[~r.walked]] = FELL
        active, x = active[r.walked], r.x_end[:, r.walked]
        close = np.linalg.norm(model.project(x) - fp, axis=0) < converge_tol
        codes[active[close]] = CONVERGED
        active, x = active[~close], x[:, ~close]
    return codes


@dataclass(frozen=True, eq=False)
class BasinResult:
    grid: np.ndarray  # (resolution, resolution) 分類コード。row=ax1, col=ax0
    ax0_vals: np.ndarray  # 横軸（axes[0]）の値
    ax1_vals: np.ndarray  # 縦軸（axes[1]）の値
    axes: tuple[int, int]
    fixed_point: np.ndarray
    basin_fraction: float  # 窓内 CONVERGED 率（比較スカラー）
    undecided_fraction: float  # 窓内 UNDECIDED 率。basin_fraction の誤差の上限
    max_strides: int
    model_name: str


def basin_slice(
    make_fn: Callable,
    params,
    fixed_point: np.ndarray,
    *,
    axes: tuple[int, int] = (0, 1),
    half_widths: tuple[float, float],
    resolution: int,
    model_name: str,
    max_strides: int | None = None,
    converge_tol: float = 1e-3,
) -> BasinResult:
    """fixed_point 中心、axes 以外の断面座標を不動点値に固定して 2D 掃引。

    max_strides=None なら、固有値と窓の大きさから上限を決める。
    """
    model = make_fn(params)
    fp = np.asarray(fixed_point, dtype=float)
    if max_strides is None:
        eig = np.linalg.eigvals(section_jacobian(model, fp))
        max_strides = strides_to_converge(eig, float(np.hypot(*half_widths)), converge_tol)
    a0, a1 = axes
    ax0_vals = np.linspace(fp[a0] - half_widths[0], fp[a0] + half_widths[0], resolution)
    ax1_vals = np.linspace(fp[a1] - half_widths[1], fp[a1] + half_widths[1], resolution)
    # row-major: 外側 ax1（縦）, 内側 ax0（横）
    v0, v1 = np.meshgrid(ax0_vals, ax1_vals)
    y0 = np.tile(fp[:, None], (1, v0.size))
    y0[a0], y0[a1] = v0.ravel(), v1.ravel()

    grid = classify_batch(
        model, y0, fp, max_strides=max_strides, converge_tol=converge_tol
    ).reshape(resolution, resolution)
    undecided = float(np.mean(grid == UNDECIDED))
    if undecided > UNDECIDED_WARN:
        warnings.warn(
            f"{model_name}: {undecided:.1%} が {max_strides} 歩で未決。"
            "basin_fraction を結論に使う前に max_strides を増やすこと",
            stacklevel=2,
        )
    return BasinResult(
        grid=grid,
        ax0_vals=ax0_vals,
        ax1_vals=ax1_vals,
        axes=(a0, a1),
        fixed_point=fp,
        basin_fraction=float(np.mean(grid == CONVERGED)),
        undecided_fraction=undecided,
        max_strides=max_strides,
        model_name=model_name,
    )
