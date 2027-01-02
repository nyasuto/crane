import numpy as np
import pytest

from crane import references_gan as ref
from crane.gait import (
    IDX_LO,
    IDX_PERIOD,
    IDX_TD,
    check_validity,
    gait_residual,
    identify_gait,
    in_place_pronk,
    simulate_events,
)
from crane.models.slip_quadruped import SlipQuadParams

P = SlipQuadParams()
FLIGHT = np.zeros(4, dtype=bool)

needs_mat = pytest.mark.skipif(
    not ref.MAT_DIR.exists(), reason="例解データは gitignore 済み。data/references/gan/ が必要"
)


def _initial_state(X):
    return np.concatenate([[0.0], X[0:13]])


def _event_times(run, kind):
    return np.array([t for t, _, k in run.events if k == kind])


def test_in_place_pronk_is_valid():
    v = check_validity(in_place_pronk(1.1, P), P)
    assert v.ok, v.violations
    assert v.scuff_depth < 1e-9
    assert v.min_stance_force > -1e-9


def test_validity_flags_wrong_event_times():
    """接地時刻を遅らせる（足先が地面の下に入ってから接地扱いにする）と、離地側で破綻が出る。"""
    X = in_place_pronk(1.1, P)
    X[IDX_LO] += 0.1  # 脚が自然長より伸びても接地を続ける
    assert not check_validity(X, P).ok


def test_event_driven_matches_timing_unknown_pronk():
    """独立のイベント駆動シミュレータが、時刻未知数方式のイベント時刻を 3 周期ぶん再現する。"""
    X = in_place_pronk(1.1, P)
    period = X[IDX_PERIOD]
    run = simulate_events(_initial_state(X), FLIGHT, P, 3 * period)
    expect_td = np.repeat(X[IDX_TD][0] + period * np.arange(3), 4)
    expect_lo = np.repeat(X[IDX_LO][0] + period * np.arange(3), 4)
    assert np.allclose(_event_times(run, "TD"), expect_td, atol=1e-8)
    assert np.allclose(_event_times(run, "LO"), expect_lo, atol=1e-8)
    assert np.allclose(run.s_end[1:], X[0:13], atol=1e-8)
    assert not run.contact_end.any()


@needs_mat
@pytest.mark.parametrize("name", list(ref.MAT_BRANCHES))
def test_published_branches_satisfy_our_residual(name):
    """文献ゲート: 公開の例解（枝から 5 列）が自前の残差を満たし、ラベルと妥当性も合う。"""
    X, _ = ref.load_branch(name)
    label = "PF" if name == "PK" else name
    for c in np.linspace(0, X.shape[1] - 1, 7).astype(int)[1:-1]:  # 端点（分岐点付近）は除く
        assert np.linalg.norm(gait_residual(X[:, c], P)) < 1e-8
        assert identify_gait(X[:, c]) == label
        v = check_validity(X[:, c], P)
        assert v.ok, (name, c, v.violations)


@needs_mat
def test_event_driven_reproduces_slow_published_pronk():
    """潜り込みの無い遅い前進 pronk は、素朴な接地規則のイベント駆動でも再現できる。"""
    X, _ = ref.load_branch("PK")
    x = X[:, np.argmin(np.abs(X[0] - 1.0))]
    assert check_validity(x, P).scuff_depth < 1e-9
    run = simulate_events(_initial_state(x), FLIGHT, P, x[IDX_PERIOD])
    assert np.allclose(np.sort(_event_times(run, "TD")), np.sort(x[IDX_TD]), atol=1e-8)
    assert np.allclose(np.sort(_event_times(run, "LO")), np.sort(x[IDX_LO]), atol=1e-8)
    assert np.allclose(run.s_end[1:], x[0:13], atol=1e-7)


@needs_mat
def test_fast_published_solutions_scuff():
    """観察の記録: 速い例解では遊脚の足先が地面の下を通る（モデルは scuffing を無視している）。"""
    X, _ = ref.load_branch("PK")
    assert check_validity(X[:, -1], P).scuff_depth > 0.1
    Xg, _ = ref.load_branch("GG")
    assert check_validity(Xg[:, Xg.shape[1] // 2], P).scuff_depth > 0.05
