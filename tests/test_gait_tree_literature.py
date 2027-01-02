import json
from pathlib import Path

import numpy as np
import pytest

from crane import references_gan as ref
from crane.continuation import energy_left_null, find_bifurcations, switch_branch
from crane.gait import gait_residual, identify_gait, in_place_pronk, residual_jacobian
from crane.models.slip_quadruped import SlipQuadParams

P = SlipQuadParams()
RUNS = Path(__file__).resolve().parents[1] / "data" / "runs"

needs_mat = pytest.mark.skipif(not ref.MAT_DIR.exists(), reason="例解データが必要")


def _jacobian(X):
    return residual_jacobian(lambda Y: gait_residual(Y, P), X, gait_residual(X, P))


def test_energy_gradient_is_left_null_vector():
    """エネルギー保存に由来する残差の冗長性: u = ∇E が Jacobian の左零ベクトルになる。"""
    X = in_place_pronk(1.1, P)
    assert np.linalg.norm(energy_left_null(X, P) @ _jacobian(X)) < 1e-4


@needs_mat
def test_energy_gradient_is_left_null_vector_on_gallop():
    X, _ = ref.load_branch("GG")
    x = X[:, X.shape[1] // 2]
    assert np.linalg.norm(energy_left_null(x, P) @ _jacobian(x)) < 1e-4


@needs_mat
def test_bifurcation_a_found_on_published_pronk_branch():
    """公開の PK 枝の一部（速度 4.2〜4.7）で指標の符号変化を探すと、分岐 A（論文 4.4）が見つかり、
    両側へ外れると bound の 2 枝（BG と BE）に乗る。"""
    published, _ = ref.load_branch("PK")
    cols = np.flatnonzero((published[0] > 4.2) & (published[0] < 4.7))[::4]
    bifs = find_bifurcations(published[:, cols].T, P)
    assert len(bifs) == 1
    speed, _, children = ref.BIFURCATION_SPEEDS["A"]
    assert abs(bifs[0].speed - speed) <= ref.BIFURCATION_SPEED_TOL
    labels = set()
    for sign in (1.0, -1.0):
        pts = switch_branch(bifs[0], P, sign=sign)
        assert pts is not None
        labels.add(identify_gait(pts[1]))
    assert labels == set(children)


def _latest_tree() -> dict | None:
    trees = sorted(RUNS.glob("*gait_tree*/tree.json"))
    return json.loads(trees[-1].read_text()) if trees else None


@pytest.mark.skipif(_latest_tree() is None, reason="scripts/gait_tree.py の出力（tree.json）が必要")
def test_tree_bifurcation_speeds_match_literature():
    """文献ゲート: 例解に頼らず計算した樹の分岐速度 A〜G が、論文の値と ±0.1 で一致する。"""
    found: dict[str, list[dict]] = {}
    for b in _latest_tree()["bifurcations"]:
        if b["letter"]:
            found.setdefault(b["letter"], []).append(b)
    assert set(found) == set(ref.BIFURCATION_SPEEDS), sorted(found)
    for letter, entries in found.items():
        for b in entries:
            assert b["within_tol"], (letter, b["speed"], b["published_speed"])
