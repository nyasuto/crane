"""ばね脚四足の歩容の樹を計算する（pronk を根に、対称性が破れる分岐をたどる）。

その場 pronk の解析解から出発し、例解データは使わない。手順:
    1. 前進 pronk の枝（PF）を速度 0 → speed_max まで追跡
    2. PF の上の分岐点から両側へ外れ、bound の 2 枝を追跡
    3. bound の枝の上の分岐点から外れ、左右対称が破れた枝を「対称な枝に戻るまで」追跡
    4. その枝の上の分岐点から外れ、さらに対称性が破れた枝を同様に追跡
枝は <run_dir>/<名前>.npy、分岐点は <名前>_bifs.npz に保存し、あれば再計算しない。
最後に tree.json（分岐速度と文献値の照合）と tree.png を書く。

Usage:
    uv run python scripts/gait_tree.py                      # 新しい run（1 時間前後かかる）
    uv run python scripts/gait_tree.py --run-dir data/runs/<既存の run>   # 続きから
"""

import argparse
import json
import multiprocessing as mp
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from crane import references_gan as ref
from crane.continuation import (
    Bifurcation,
    find_bifurcations,
    start_pronk_branch,
    switch_branch,
    trace_branch,
)
from crane.gait import IDX_TD, check_validity, gait_energy, identify_gait
from crane.models.slip_quadruped import SlipQuadParams
from crane.runs import new_run_dir
from crane.viz import animate_slip_quadruped, plot_footfall

P = SlipQuadParams()
SKIP_ENDS = 3  # 枝の両端（分岐点のすぐ隣）では指標が 0 に近く符号が当てにならないので除く
COLORS = {"PF": "C0", "B": "C1", "F": "C2", "H": "C8", "G": "C4"}
# 論文の分岐点の名前 ← (分岐点のラベル, 生まれる枝の頭文字)
LETTERS = {
    ("PF", "B"): "A",
    ("BG", "H"): "B",
    ("BE", "H"): "C",
    ("BG", "F"): "D",
    ("BE", "F"): "E",
    ("FG", "G"): "F",
    ("HE", "G"): "G",
}


def _logger(path: Path):
    t0 = time.time()

    def log(msg: str) -> None:
        with path.open("a") as f:
            f.write(f"[{time.time() - t0:7.0f}s] {msg}\n")

    return log


def lr_asymmetry(X: np.ndarray) -> np.ndarray:
    """左右の接地時刻の差（後脚、前脚）。0 を横切ると左右対称な枝に戻ったことになる。"""
    td = X[IDX_TD]
    return np.array([td[0] - td[2], td[1] - td[3]])


def job_trace(args) -> tuple[str, str, int]:
    """枝を 1 本追跡して保存する。rejoin=True なら左右対称な枝に戻った所で止める。"""
    name, X1, X2, run_dir, radius, speed_range, rejoin = args
    out = Path(run_dir) / f"{name}.npy"
    if out.exists():
        return name, "cached", len(np.load(out))
    log = _logger(Path(run_dir) / f"{name}.log")
    watched = np.abs(lr_asymmetry(X2)) > 1e-6

    def stop_when(X_prev, X_new):
        crossed = (lr_asymmetry(X_prev) * lr_asymmetry(X_new) < 0) & watched
        return f"rejoined symmetric branch near speed {X_new[0]:.3f}" if crossed.any() else None

    branch = trace_branch(
        X1, X2, P, radius=radius, max_steps=1500, speed_range=speed_range,
        stop_when=stop_when if rejoin else None, log=log,
    )  # fmt: skip
    log(f"stop: {branch.stop_reason}")
    np.save(out, branch.X)
    (Path(run_dir) / f"{name}.stop").write_text(branch.stop_reason)
    return name, branch.stop_reason, len(branch.X)


def job_bifurcations(args) -> str:
    """枝の上の分岐点を探し、各分岐点から両側へ外れた枝の最初の 2 点も求めて保存する。"""
    name, run_dir, skip_ends = args
    out = Path(run_dir) / f"{name}_bifs.npz"
    if out.exists():
        return name
    log = _logger(Path(run_dir) / f"{name}_bifs.log")
    X = np.load(Path(run_dir) / f"{name}.npy")
    sub = X[skip_ends : len(X) - skip_ends] if skip_ends else X
    bifs = find_bifurcations(sub, P, log=log)
    starts = np.full((len(bifs), 2, 2, X.shape[1]), np.nan)  # [分岐, 符号(+,-), 点, 未知数]
    for k, bif in enumerate(bifs):
        for s, sign in enumerate((1.0, -1.0)):
            pts = switch_branch(bif, P, sign=sign)
            if pts is not None:
                starts[k, s] = pts
            got = "failed" if pts is None else identify_gait(pts[1])
            log(f"bifurcation {k} speed={bif.speed:.4f} sign={sign:+.0f} -> {got}")
    np.savez(
        out,
        X=np.array([b.X for b in bifs]).reshape(len(bifs), X.shape[1]),
        null=np.array([b.null for b in bifs]).reshape(len(bifs), X.shape[1]),
        index=np.array([b.index + skip_ends for b in bifs], dtype=int),
        indicator=np.array([b.indicator for b in bifs]).reshape(len(bifs), 2),
        starts=starts,
    )
    return name


def load_bifs(run_dir: Path, name: str) -> tuple[list[Bifurcation], np.ndarray]:
    d = np.load(run_dir / f"{name}_bifs.npz")
    bifs = [
        Bifurcation(X=x, null=n, index=int(i), indicator=tuple(v))
        for x, n, i, v in zip(d["X"], d["null"], d["index"], d["indicator"], strict=True)
    ]
    return bifs, d["starts"]


def child_jobs(run_dir: Path, parent: str, args, *, rejoin: bool, signs=(0,)) -> list:
    """parent の分岐点ごとに、外れた枝の追跡ジョブを作る。名前は <parent>.<分岐番号><符号>。"""
    _, starts = load_bifs(run_dir, parent)
    jobs = []
    for k in range(len(starts)):
        for s in signs:
            if np.isnan(starts[k, s]).any():
                continue
            name = f"{parent}.{k}{'+-'[s]}"
            speed_range = (-0.1, args.speed_max) if not rejoin else (1.0, args.speed_max + 2.0)
            jobs.append(
                (name, starts[k, s, 0], starts[k, s, 1], str(run_dir), args.radius, speed_range, rejoin)
            )  # fmt: skip
    return jobs


def label_runs(X: np.ndarray) -> list[dict]:
    """枝に沿ったラベルの並び（同じラベルが続く区間ごとに速度の範囲を付ける）。"""
    labels = [identify_gait(x) for x in X]
    runs, start = [], 0
    for i in range(1, len(X) + 1):
        if i == len(X) or labels[i] != labels[start]:
            seg = X[start:i, 0]
            runs.append(
                {"label": labels[start], "points": i - start,
                 "speed_min": float(seg.min()), "speed_max": float(seg.max())}
            )  # fmt: skip
            start = i
    return runs


def summarize(run_dir: Path) -> dict:
    """保存済みの枝と分岐点から tree.json の中身を組み立て、文献値と照合する。"""
    branches, bifurcations = {}, []
    for path in sorted(run_dir.glob("*.npy")):
        name = path.stem
        X = np.load(path)
        stop = (run_dir / f"{name}.stop").read_text() if (run_dir / f"{name}.stop").exists() else ""
        scuff = max(check_validity(x, P).scuff_depth for x in X[:: max(1, len(X) // 10)])
        branches[name] = {
            "points": len(X),
            "stop_reason": stop,
            "labels": label_runs(X),
            "energy_range": [float(min(gait_energy(x, P) for x in X)),
                             float(max(gait_energy(x, P) for x in X))],
            "max_scuff_depth_sampled": float(scuff),
        }  # fmt: skip
        if not (run_dir / f"{name}_bifs.npz").exists():
            continue
        bifs, starts = load_bifs(run_dir, name)
        for k, bif in enumerate(bifs):
            children = [
                None if np.isnan(starts[k, s]).any() else identify_gait(starts[k, s, 1])
                for s in (0, 1)
            ]
            parent_label = identify_gait(bif.X)
            letter = next(
                (LETTERS[(parent_label, c[0])] for c in children
                 if c and (parent_label, c[0]) in LETTERS), None,
            )  # fmt: skip
            entry = {
                "branch": name, "index": bif.index, "speed": bif.speed,
                "parent_label": parent_label, "children": children, "letter": letter,
            }  # fmt: skip
            if letter:
                published = ref.BIFURCATION_SPEEDS[letter][0]
                entry["published_speed"] = published
                entry["diff"] = bif.speed - published
                entry["within_tol"] = bool(abs(bif.speed - published) <= ref.BIFURCATION_SPEED_TOL)
            bifurcations.append(entry)
    return {"params": P.__dict__, "provenance": ref.PROVENANCE,
            "branches": branches, "bifurcations": bifurcations}  # fmt: skip


def export_fixture(run_dir: Path, summary: dict, out: Path) -> None:
    """分岐点 A〜G を挟む 2 点と、分かれた枝の始点だけを抜き出す（CI の文献ゲート用）。"""
    fixture = {}
    for b in summary["bifurcations"]:
        if not b["letter"] or b["letter"] in fixture:
            continue
        branch = np.load(run_dir / f"{b['branch']}.npy")
        bifs, starts = load_bifs(run_dir, b["branch"])
        k = next(i for i, bif in enumerate(bifs) if bif.index == b["index"])
        fixture[b["letter"]] = {
            "branch": b["branch"],
            "speed": b["speed"],
            "bracket": branch[b["index"] : b["index"] + 2].tolist(),
            "children": {
                label: starts[k, s, 1].tolist()
                for s, label in enumerate(b["children"])
                if label is not None
            },
        }
    out.write_text(json.dumps({k: fixture[k] for k in sorted(fixture)}, indent=1))
    print(f"wrote {out}  ({''.join(sorted(fixture))})")


def plot_tree(run_dir: Path, summary: dict) -> None:
    """樹の図: 横軸は前進速度、縦軸は apex での胴ピッチ角速度。ラベルごとに色分け。"""
    fig, ax = plt.subplots(figsize=(10, 6))
    seen = set()
    for path in sorted(run_dir.glob("*.npy")):
        X = np.load(path)
        labels = np.array([identify_gait(x)[0] if identify_gait(x) != "PF" else "PF" for x in X])
        for key, color in COLORS.items():
            y = np.where(labels == key, X[:, 4], np.nan)
            ax.plot(X[:, 0], y, color=color, lw=1.5, label=None if key in seen else key)
            seen.add(key)
    for b in summary["bifurcations"]:
        X = np.load(run_dir / f"{b['branch']}_bifs.npz")["X"]
        match = X[np.argmin(np.abs(X[:, 0] - b["speed"]))]
        ax.plot(match[0], match[4], "ko", ms=5)
        ax.annotate(b["letter"] or "?", (match[0], match[4]), textcoords="offset points",
                    xytext=(5, 5), fontsize=11)  # fmt: skip
    ax.set_xlabel("forward speed at apex  [sqrt(g l)]")
    ax.set_ylabel("pitch rate at apex")
    ax.set_title(
        "Gait tree of the spring-leg quadruped (labels are timing patterns, not judgments)"
    )
    ax.legend(title="timing pattern")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(run_dir / "tree.png", dpi=150)
    plt.close(fig)


def representatives(run_dir: Path) -> dict[str, np.ndarray]:
    """ラベルごとの代表解: そのラベルが最も長く続く区間の中央の点。"""
    best: dict[str, tuple[int, np.ndarray]] = {}
    for path in sorted(run_dir.glob("*.npy")):
        X = np.load(path)
        labels = [identify_gait(x) for x in X]
        start = 0
        for i in range(1, len(X) + 1):
            if i == len(X) or labels[i] != labels[start]:
                if i - start > best.get(labels[start], (0, None))[0]:
                    best[labels[start]] = (i - start, X[(start + i) // 2])
                start = i
    return {label: x for label, (_, x) in sorted(best.items())}


def render(run_dir: Path) -> None:
    """代表解ごとの動画と、まとめた接地図を書く。歩容としての判定はぽんぽこ殿が動画で行う。"""
    reps = representatives(run_dir)
    for label, x in reps.items():
        scuff = check_validity(x, P).scuff_depth
        title = f"{label}  speed={x[0]:.2f}  swing-foot dip={scuff:.2f}"
        animate_slip_quadruped(x, P, run_dir / f"gait_{label}.mp4", title=title)
        print(f"wrote gait_{label}.mp4  ({title})", flush=True)
    plot_footfall(
        [(f"{k}  speed={x[0]:.2f}", x) for k, x in reps.items()], run_dir / "footfall.png"
    )
    np.savez(run_dir / "representatives.npz", **reps)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, default=None)
    parser.add_argument("--speed-max", type=float, default=7.0)
    parser.add_argument("--radius", type=float, default=0.2)
    parser.add_argument("--procs", type=int, default=4)
    parser.add_argument("--summary-only", action="store_true")
    parser.add_argument("--export-fixture", type=Path, default=None)
    parser.add_argument("--no-video", action="store_true")
    args = parser.parse_args()
    run_dir = args.run_dir or new_run_dir("gait_tree")
    run_dir.mkdir(parents=True, exist_ok=True)
    print(f"run dir: {run_dir}", flush=True)

    with mp.get_context("spawn").Pool(args.procs) as pool:

        def run(stage: str, fn, jobs: list) -> list:
            t0 = time.time()
            results = pool.map(fn, jobs) if jobs else []
            print(f"{stage}: {results}  ({time.time() - t0:.0f}s)", flush=True)
            return results

        if not args.summary_only:
            # 1. pronk の枝
            if not (run_dir / "PF.npy").exists():
                X1, X2 = start_pronk_branch(P)
                speed_range = (-0.1, args.speed_max)
                run("trace PF", job_trace,
                    [("PF", X1, X2, str(run_dir), args.radius, speed_range, False)])  # fmt: skip
            run("bifurcations on PF", job_bifurcations, [("PF", str(run_dir), 0)])
            # 2. bound の枝（分岐点の両側）
            level1 = run("trace from PF", job_trace,
                         child_jobs(run_dir, "PF", args, rejoin=False, signs=(0, 1)))  # fmt: skip
            names1 = [r[0] for r in level1]
            run("bifurcations on level 1", job_bifurcations,
                [(n, str(run_dir), SKIP_ENDS) for n in names1])  # fmt: skip
            # 3. 左右対称が破れた枝（片側だけ。反対側は左右を入れ替えた鏡像）
            jobs2 = [j for n in names1 for j in child_jobs(run_dir, n, args, rejoin=True)]
            names2 = [r[0] for r in run("trace level 2", job_trace, jobs2)]
            run("bifurcations on level 2", job_bifurcations,
                [(n, str(run_dir), SKIP_ENDS) for n in names2])  # fmt: skip
            # 4. さらに対称性が破れた枝
            jobs3 = [j for n in names2 for j in child_jobs(run_dir, n, args, rejoin=True)]
            names3 = [r[0] for r in run("trace level 3", job_trace, jobs3)]
            run("bifurcations on level 3", job_bifurcations,
                [(n, str(run_dir), SKIP_ENDS) for n in names3])  # fmt: skip

    summary = summarize(run_dir)
    (run_dir / "tree.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False))
    plot_tree(run_dir, summary)
    print(f"{'letter':6s} {'speed':>8s} {'paper':>6s} {'diff':>7s}  parent -> children  (branch)")
    for b in sorted(summary["bifurcations"], key=lambda b: (b["letter"] or "~", b["speed"])):
        pub = f"{b['published_speed']:6.1f} {b['diff']:+7.3f}" if b["letter"] else " " * 14
        print(f"{b['letter'] or '-':6s} {b['speed']:8.4f} {pub}  "
              f"{b['parent_label']} -> {b['children']}  ({b['branch']})")  # fmt: skip
    print(f"wrote {run_dir / 'tree.json'} and tree.png")
    if args.export_fixture:
        export_fixture(run_dir, summary, args.export_fixture)
    if not args.no_video:
        render(run_dir)


if __name__ == "__main__":
    main()
