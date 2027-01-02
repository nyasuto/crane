import numpy as np
import pytest

from crane import references as ref
from crane.basin import CONVERGED, BasinResult, basin_slice, strides_to_converge
from crane.models.simplest import SimplestParams, make_simplest
from crane.search import find_limit_cycle


def _simplest_fp():
    model = make_simplest(SimplestParams(gamma=ref.GAMMA_REF))
    fp = find_limit_cycle(model, np.array([ref.LONG_PERIOD_THETA, ref.LONG_PERIOD_THETA_DOT]))
    assert fp.converged
    return fp.y


def test_basin_slice_shape_and_center():
    y_star = _simplest_fp()
    res = basin_slice(
        make_simplest,
        SimplestParams(gamma=ref.GAMMA_REF),
        y_star,
        axes=(0, 1),
        half_widths=(0.002, 0.002),
        resolution=5,
        model_name="simplest",
    )
    assert isinstance(res, BasinResult)
    assert res.grid.shape == (5, 5)
    # 奇数解像度なので中心セルは不動点そのもの → CONVERGED
    assert res.grid[2, 2] == CONVERGED
    assert 0.0 < res.basin_fraction <= 1.0


def test_undecided_is_reported_and_warned():
    """上限が足りない時は、黙って basin を小さく見せずに警告する（issue #47）。"""
    with pytest.warns(UserWarning, match="未決"):
        res = basin_slice(
            make_simplest,
            SimplestParams(gamma=ref.GAMMA_REF),
            _simplest_fp(),
            half_widths=(0.002, 0.002),
            resolution=5,
            model_name="simplest",
            max_strides=1,
        )
    assert res.undecided_fraction > 0.5
    assert res.basin_fraction + res.undecided_fraction <= 1.0


def test_stride_budget_follows_eigenvalue():
    """収束の遅いサイクルほど上限が増える。0.1 → 1e-3 は λ=0.867 で約 32 歩、余裕 2 倍で 65 歩。"""
    assert strides_to_converge(np.array([0.1]), 0.1, 1e-3) == 20
    assert strides_to_converge(np.array([0.867, 0.05]), 0.1, 1e-3) == 65
    with pytest.raises(ValueError):
        strides_to_converge(np.array([1.01]), 0.1, 1e-3)
