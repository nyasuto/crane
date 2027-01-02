"""Phase 5b デモ: 動力付き rocker_compass の動力サイクル → 多歩 → アニメ。既定は平地 γ=0。

受動サイクル（γ=0.030, push_off=0）から (γ, push_off) を同時に動かして追跡する。
Usage: uv run python scripts/walk_powered_rocker.py [--push-off 0.9] [--gamma 0.0] [--strides 30] [--perturb 0.005]
"""

import argparse
import json
import sys

import numpy as np

from crane.models.powered_rocker_compass import (
    PoweredRockerCompassParams,
    make_powered_rocker_compass,
)
from crane.runs import new_run_dir
from crane.search import find_limit_cycle
from crane.stride import StrideError, stride
from crane.viz import animate_rocker, plot_phase_portrait


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--push-off", type=float, default=0.9, help="[N·s]")
    parser.add_argument("--gamma", type=float, default=0.0, help="斜面角 [rad]")
    parser.add_argument("--strides", type=int, default=30)
    parser.add_argument("--perturb", type=float, default=0.005)
    args = parser.parse_args()

    y = np.array([0.30844, -1.26256, -0.87914])
    for s in np.linspace(0.0, 1.0, 16):
        p = PoweredRockerCompassParams(
            m=1.0,
            m_h=0.0,
            c=0.37,
            rho=0.32,
            L=1.0,
            R=0.3,
            gamma=0.030 + s * (args.gamma - 0.030),
            push_off=s * args.push_off,
            g=9.81,
        )
        model = make_powered_rocker_compass(p)
        fp = find_limit_cycle(model, y)
        if not fp.converged:
            sys.exit(f"ERROR: gamma={p.gamma:.4f}, push_off={p.push_off:.3f} でサイクルを見失った")
        y = fp.y
    lam = np.abs(fp.eigenvalues)
    print(f"converged (gamma={args.gamma}, push_off={args.push_off}): y*={fp.y} |lambda|={lam}")

    run_dir = new_run_dir(f"powered_rocker_g{args.gamma:g}_P{args.push_off:g}")
    y0 = fp.y * (1.0 + args.perturb)
    x = model.lift(y0)
    strides = []
    for i in range(args.strides):
        try:
            result = stride(model, x)
        except StrideError as e:
            print(f"stride {i}: FELL ({e})")
            break
        deviation = float(np.linalg.norm(model.project(result.x_end) - fp.y))
        print(f"stride {i}: t={result.t_step:.4f} deviation={deviation:.3e}")
        strides.append(result)
        x = result.x_end

    plot_phase_portrait(strides, run_dir / "phase_portrait.png")
    animate_rocker(strides, p.L, p.R, p.gamma, run_dir / "walk.mp4")

    meta = {
        "gamma": args.gamma,
        "push_off": args.push_off,
        "push_off_nd": p.push_off_nd,
        "R": p.R,
        "fixed_point": fp.y.tolist(),
        "eigenvalues_abs": lam.tolist(),
        "stable": bool(lam.max() < 1.0),
        "n_strides_completed": len(strides),
    }
    (run_dir / "meta.json").write_text(json.dumps(meta, indent=2))
    print(f"outputs -> {run_dir}")


if __name__ == "__main__":
    main()
