import numpy as np
import pytest

from crane import references_gan as ref

needs_mat = pytest.mark.skipif(
    not ref.MAT_DIR.exists(), reason="例解データは gitignore 済み。data/references/gan/ が必要"
)


def test_gan_provenance_present():
    assert "arxiv.org" in ref.PROVENANCE and "6b7afba" in ref.PROVENANCE


def test_gan_bifurcation_speeds_sane():
    assert set(ref.BIFURCATION_SPEEDS) == set("ABCDEFG")
    for speed, parent, children in ref.BIFURCATION_SPEEDS.values():
        assert 0.0 < speed < 10.0
        assert parent == "PF" or parent in ref.MAT_BRANCHES
        assert all(c in ref.MAT_BRANCHES for c in children)


def test_gan_unknown_layout():
    assert len(ref.CODE_STATE_NAMES) == 13
    assert len(ref.CODE_TIME_NAMES) == 9
    assert len(ref.CODE_PARA_NAMES) == len(ref.MAT_PARA) == 7


@needs_mat
@pytest.mark.parametrize("name", list(ref.MAT_BRANCHES))
def test_gan_mat_branch_loads(name):
    X, para = ref.load_branch(name)
    assert X.shape == (22, ref.MAT_BRANCHES[name][1])
    assert np.all(np.isfinite(X))
    assert tuple(para) == ref.MAT_PARA


@needs_mat
def test_gan_mat_pronk_starts_in_place():
    X, _ = ref.load_branch("PK")
    assert abs(X[0, 0]) < 0.01  # 第 1 列はその場 pronk（dx ≈ 0）
    assert np.allclose(X[[3, 4], 0], 0.0, atol=1e-6)  # ピッチなし
