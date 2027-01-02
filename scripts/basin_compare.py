# scripts/basin_compare.py
"""Phase 4a: 円弧足は basin を広げるか。同じ体型・勾配で足半径 R だけを変えて比べる。

出典の違うモデルどうし（例: Hsu Chen の点足と McGeer の円弧足）を比べると、足形状のほかに
質量配分・脚長・勾配も変わり、差の原因が分からない（issue #48）。ここでは 3 つの体型それぞれで
R だけを動かす。参考として、文献の公称 5 モデルの basin も並べて描く（大小の比較には使わない）。
Usage: uv run python scripts/basin_compare.py [--resolution 60]
"""

import argparse
import json
from dataclasses import replace

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from basin_map import _registry
from matplotlib.colors import ListedColormap

from crane import references_goswami as ref_c
from crane import references_kneed as ref_k
from crane.basin import basin_slice
from crane.models.rocker_compass import RockerCompassParams, make_rocker_compass
from crane.models.rocker_kneed import RockerKneedParams, make_rocker_kneed
from crane.runs import new_run_dir
from crane.search import find_limit_cycle

WINDOW = (0.16, 0.65)
R_VALUES = [1e-9, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30]  # 1e-9 は点足の極限


def _families():
    """体型の名前 -> (make_fn, R 以外を固定したパラメータ, R=0 側の初期推測)。"""
    reg = _registry()
    goswami = RockerCompassParams(
        m=ref_c.M_LEG, m_h=ref_c.M_HIP, c=ref_c.B, rho=1e-9, L=ref_c.A + ref_c.B,
        R=1e-9, gamma=ref_c.GAMMA_GAIT, g=ref_c.G,
    )  # fmt: skip
    hsu_chen = RockerKneedParams(
        m_h=ref_k.M_HIP, m_t=ref_k.M_THIGH, m_s=ref_k.M_SHANK, l_t=ref_k.L_THIGH,
        l_s=ref_k.L_SHANK, b_t=ref_k.B_THIGH, b_s=ref_k.B_SHANK, R=1e-9,
        gamma=ref_k.GAMMA_GAIT, g=ref_k.G,
    )  # fmt: skip
    return {
        "compass / Goswami body": (make_rocker_compass, goswami, ref_c.SECTION_GUESS, 1e-9),
        "compass / McGeer body": (*reg["rocker_compass"][:3], 0.3),
        "kneed / Hsu Chen body": (make_rocker_kneed, hsu_chen, ref_k.SECTION_GUESS, 1e-9),
        "kneed / McGeer body": (*reg["rocker_kneed"][:3], 0.2),
    }


def sweep(name, make_fn, params, guess, start_R, resolution):
    """start_R から両方向へサイクルを追い、R ごとの basin を返す。見失った R は飛ばす。"""
    fixed = {}
    for direction in (1, -1):
        y = np.asarray(guess, dtype=float)
        for R in sorted(
            (r for r in R_VALUES if (r - start_R) * direction >= 0), reverse=direction < 0
        ):
            fp = find_limit_cycle(make_fn(replace(params, R=R)), y)
            if not fp.converged or np.max(np.abs(fp.eigenvalues)) >= 1.0:
                print(f"{name}: R={R:.2f} で安定サイクルを見失った", flush=True)
                break
            y, fixed[R] = fp.y, fp
    rows = []
    for R in sorted(fixed):
        fp = fixed[R]
        res = basin_slice(
            make_fn, replace(params, R=R), fp.y,
            half_widths=WINDOW, resolution=resolution, model_name=f"{name} R={R:.2f}",
        )  # fmt: skip
        row = {
            "R": R, "basin_fraction": res.basin_fraction,
            "undecided_fraction": res.undecided_fraction,
            "max_lambda": float(np.max(np.abs(fp.eigenvalues))), "fixed_point": fp.y.tolist(),
        }  # fmt: skip
        rows.append(row)
        print(f"{name}: R={R:.2f} basin={res.basin_fraction:.4f} "
              f"undecided={res.undecided_fraction:.4f} |lambda|={row['max_lambda']:.3f}", flush=True)  # fmt: skip
    return rows


def plot_nominal(resolution: int, out) -> dict:
    """文献の公称 5 モデルの basin を並べる（体型も勾配も違うので大小の比較には使わない）。"""
    fractions = {}
    cmap = ListedColormap(["#2ca02c", "#d62728", "#999999"])
    reg = _registry()
    order = ["simplest", "compass", "rocker_compass", "kneed", "rocker_kneed"]
    fig, axs = plt.subplots(1, len(order), figsize=(4 * len(order), 4))
    for ax, name in zip(axs, order):
        make_fn, params, guess, axes, half_widths = reg[name]
        fp = find_limit_cycle(make_fn(params), guess)
        r = basin_slice(
            make_fn, params, fp.y, axes=axes, half_widths=half_widths,
            resolution=resolution, model_name=name,
        )  # fmt: skip
        fractions[name] = r.basin_fraction
        ax.imshow(
            r.grid, origin="lower", aspect="auto", cmap=cmap, vmin=0, vmax=2,
            interpolation="nearest",
            extent=[r.ax0_vals[0], r.ax0_vals[-1], r.ax1_vals[0], r.ax1_vals[-1]],
        )  # fmt: skip
        ax.plot(r.fixed_point[axes[0]], r.fixed_point[axes[1]], "k*", markersize=10)
        ax.set_title(f"{name}\nfrac={r.basin_fraction:.3f}")
        print(f"nominal {name}: {r.basin_fraction:.4f}", flush=True)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)
    return fractions


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--resolution", type=int, default=60)
    args = parser.parse_args()
    run_dir = new_run_dir("basin_compare")

    results = {k: sweep(k, *v, args.resolution) for k, v in _families().items()}
    nominal = plot_nominal(args.resolution, run_dir / "basin_nominal.png")

    fig, ax = plt.subplots(figsize=(7, 5))
    for name, rows in results.items():
        ax.plot([r["R"] for r in rows], [r["basin_fraction"] for r in rows], "o-", label=name)
    ax.set_xlabel("foot radius R (body and slope fixed)")
    ax.set_ylabel("basin_fraction")
    ax.set_title("Does a rounded foot widen the basin?")
    ax.legend()
    ax.grid(alpha=0.3)
    fig.savefig(run_dir / "basin_vs_R.png", dpi=150)
    plt.close(fig)

    (run_dir / "basin_compare.json").write_text(
        json.dumps({"window": WINDOW, "controlled": results, "nominal": nominal}, indent=2)
    )
    print(f"outputs -> {run_dir}")


if __name__ == "__main__":
    main()
