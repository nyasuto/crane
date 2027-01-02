# src/crane/model.py
"""Hybrid dynamics モデルの共通インターフェース（多相対応）。"""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np


def stance_margin(x: np.ndarray):
    """stance 脚が水平になるまでの余裕 [rad]。負なら転倒。全二足モデルで x[0] = θ_st。"""
    return np.pi / 2.0 - np.abs(x[0])


@dataclass(frozen=True)
class PhaseSpec:
    """連続相 1 つ: 力学 + 終端イベント + 相末衝突写像。

    どの関数も x の先頭軸が状態成分で、shape (n_state,) と (n_state, N) の両方を受ける
    （後者は batch.py が使う）。

    - dynamics(t, x) -> xdot
    - event_value(x) -> float   (g(x)=0 が相終端面)
    - event_accept(x) -> bool   (g=0 交差を相終端として受理するか)
    - impact(x) -> x'           (相終端の衝突写像。最終相では脚交換を含む)
    - abort_value(x) -> float   (任意。下向きに 0 を横切り abort_accept なら転倒とみなす)
    """

    dynamics: Callable[[float, np.ndarray], list | np.ndarray]
    event_value: Callable[[np.ndarray], float]
    event_accept: Callable[[np.ndarray], bool]
    impact: Callable[[np.ndarray], np.ndarray]
    abort_value: Callable[[np.ndarray], float] | None = None
    abort_accept: Callable[[np.ndarray], bool] | None = None


@dataclass(frozen=True)
class HybridModel:
    """1 stride = phases を順に通過する相機械（パラメータ束縛済み）。

    - phases: 連続相の列。各相は event 受理時に impact を適用して次相へ
    - lift(y) -> x / project(x) -> y: Poincaré 断面（最終相の衝突直後）座標変換
    - fall_margin(x) -> float: 負になったら転倒として打ち切る（None なら t_max まで積分）
    """

    phases: tuple[PhaseSpec, ...]
    lift: Callable[[np.ndarray], np.ndarray]
    project: Callable[[np.ndarray], np.ndarray]
    fall_margin: Callable[[np.ndarray], float] | None = None
