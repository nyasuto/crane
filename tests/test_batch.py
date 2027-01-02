"""一括シミュレータ（batch.py）が、適応刻みの stride.py と同じ結果を返すことのゲート。"""

import sys
from pathlib import Path

import numpy as np
import pytest

from crane.basin import FELL, classify_batch, classify_ic
from crane.batch import stride_batch
from crane.models.rocker_compass import RockerCompassParams, make_rocker_compass
from crane.search import find_limit_cycle
from crane.stride import stride

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from basin_map import _registry

REG = _registry()


@pytest.mark.parametrize("name", list(REG))
def test_one_stride_matches_adaptive_integrator(name):
    make_fn, params, guess, _, _ = REG[name]
    model = make_fn(params)
    guess = np.asarray(guess, dtype=float)
    y0 = np.column_stack([guess, guess * 1.01, guess * 0.99])
    r = stride_batch(model, model.lift(y0))
    for i in range(y0.shape[1]):
        ref = stride(model, model.lift(y0[:, i]))
        assert r.walked[i]
        np.testing.assert_allclose(r.x_end[:, i], ref.x_end, atol=1e-6)
        assert abs(r.t_step[i] - ref.t_step) < 1e-6


@pytest.mark.parametrize("name", ["compass", "rocker_compass", "kneed"])
def test_classification_matches_classify_ic(name):
    """窓を横切る線の上で、分類が 1 点ずつの高精度計算と全点一致する。"""
    make_fn, params, guess, _, (w0, w1) = REG[name]
    model = make_fn(params)
    fp = find_limit_cycle(model, np.asarray(guess)).y
    s = np.linspace(-1.0, 1.0, 9)
    y0 = np.tile(fp[:, None], (1, s.size))
    y0[0] += w0 * s
    y0[1] -= 0.3 * w1 * s
    ours = classify_batch(model, y0, fp, max_strides=40)
    theirs = [classify_ic(model, y0[:, i], fp, max_strides=40) for i in range(s.size)]
    assert list(ours) == theirs
    assert len(set(theirs)) > 1  # 両方の分類を含む（片側だけの一致は証拠にならない）


def test_stance_leg_past_horizontal_is_a_fall():
    p = RockerCompassParams(m=1.0, m_h=0.0, c=0.37, rho=0.32, L=1.0, R=0.3, gamma=0.03)
    model = make_rocker_compass(p)
    y = np.array([[0.3], [3.0], [0.0]])  # 後ろ向きに倒れ込む初速
    assert classify_batch(model, y, np.zeros(3), max_strides=3)[0] == FELL


@pytest.mark.parametrize("name", ["kneed", "rocker_kneed"])
@pytest.mark.parametrize("foot_contact", ["landing", "any"])
def test_bent_knee_contact_rule_agrees_between_engines(name, foot_contact):
    """issue #6: 膝が曲がったままの接地を転倒とする設定でも、2 つの積分器の分類が一致する。"""
    make_fn, params, guess, _, (w0, w1) = REG[name]
    model = make_fn(params, foot_contact=foot_contact)
    fp = find_limit_cycle(make_fn(params), np.asarray(guess)).y
    s = np.linspace(-1.0, 1.0, 9)
    y0 = np.tile(fp[:, None], (1, s.size))
    y0[0] += 0.5 * w0 * s
    y0[1] -= 0.15 * w1 * s
    ours = classify_batch(model, y0, fp, max_strides=40)
    theirs = [classify_ic(model, y0[:, i], fp, max_strides=40) for i in range(s.size)]
    assert list(ours) == theirs
