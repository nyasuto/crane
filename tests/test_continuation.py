import numpy as np
import pytest

from crane import references_gan as ref
from crane.continuation import start_pronk_branch, trace_branch
from crane.gait import check_validity, gait_energy, gait_residual, identify_gait
from crane.models.slip_quadruped import SlipQuadParams

P = SlipQuadParams()


@pytest.fixture(scope="module")
def pronk_branch():
    X1, X2 = start_pronk_branch(P)
    return trace_branch(X1, X2, P, radius=0.2, max_steps=8)


def test_pronk_branch_points_are_solutions(pronk_branch):
    """枝の上の全点が周期解で、pronk に分類され、妥当性違反が無い。"""
    assert pronk_branch.stop_reason == "max_steps"
    assert len(pronk_branch.X) == 10
    for X in pronk_branch.X:
        assert np.linalg.norm(gait_residual(X, P)) < 1e-9
        assert identify_gait(X) == "PF"
        assert check_validity(X, P).ok


def test_pronk_branch_advances_monotonically(pronk_branch):
    """追跡は一方向に進む: 速度と全エネルギーが枝に沿って単調に増える。"""
    assert np.all(np.diff(pronk_branch.speeds) > 0)
    energies = [gait_energy(X, P) for X in pronk_branch.X]
    assert np.all(np.diff(energies) > 0)


def test_pronk_branch_steps_have_requested_radius(pronk_branch):
    """修正子は直前の解からの距離（apex の状態 13 成分）を歩幅に保つ。"""
    dist = np.linalg.norm(np.diff(pronk_branch.X[1:, :13], axis=0), axis=1)
    assert np.allclose(dist, pronk_branch.radii[2:], atol=1e-8)


@pytest.mark.skipif(not ref.MAT_DIR.exists(), reason="例解データが必要")
def test_pronk_branch_lies_on_published_branch(pronk_branch):
    """文献ゲート: 自力で始点から追跡した枝が、公開の PK 枝の上に乗っている。

    公開の枝は離散点なので、速度で線形補間した値と比べる（許容幅は補間誤差ぶん）。
    """
    published, _ = ref.load_branch("PK")
    order = np.argsort(published[0])
    for X in pronk_branch.X:
        for row in (1, 21):  # apex 高さ、周期
            expect = np.interp(X[0], published[0, order], published[row, order])
            assert abs(X[row] - expect) < 1e-4
