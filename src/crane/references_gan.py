# src/crane/references_gan.py
"""Ding, Sanyal, Gan "Breaking Symmetries Leads to Diverse Quadrupedal Gaits"
(IEEE RA-L 2024, arXiv 2303.04857) の公表数値。歩容の系統樹 Stage 1〜2 の照合対象。

出所は 3 種類あり、必ず区別する（Claude の記憶は数値ゲートに使わない）:
    (P) 論文本文。https://arxiv.org/html/2303.04857v3 を 2026-12-24 と 2026-12-25 に
        HTML 全文で取得し、逐語で確認した記述。
    (C) 公開コード。https://github.com/DLARlab/BreakingSymmetryLeadstoDiverseGaits
        commit 6b7afba9b854abd481223aca3634a035d0e92841（2024-08-08）を読み取りのみで確認。
        論文本文に記載のない規約はここから。コードは移植しない（README は BSD 3-Clause と
        書くが LICENSE ファイルが無く、GitHub 上はライセンス未設定の扱い）。
    (D) 例解データ。同 commit の Section1_exemplary_solutions/*.mat を 2026-12-25 に取得し、
        git blob SHA の一致を確認。data/references/gan/ に置く（gitignore 済み、コミットしない）。

モデル (P, Section II-A):
    剛体胴（質量 M、ピッチ慣性 I）と 4 本の脚（自然長 l_o、足先の集中質量 m_o）。
    胴長は l_o に等しい。脚は剛性 k_leg の線形ばね。脚は「振動数 ω_swing のねじりばね」で
    胴につながる。足質量 m_o→0 の極限を取り、m = M + 4 m_o = M（保存系、衝突損失なし）。
    正規化は全質量 m、l_o、g。速度の単位は √(g·l_o)。
    Poincaré 断面は飛行期の apex（q̇_z = 0, q̈_z < 0）。

論文に無いもの (P):
    - 遊脚の運動方程式。先行研究 [12]（Gan ほか 2018、二足）に委譲され、本文には無い。
    - k_leg が 1 脚あたりか 1 対あたりか。"stiffness k_leg along the leg" とあるのみ。
    - 安定性（固有値）の解析。

論文とコードの食い違い（未解決。どちらが図の値かは不明）:
    論文は ω_swing = 20 [√(g/l_o)] と書く。コードは Para(2) を
    "ks: swing stiffness of legs, omega = sqrt(ks)" と注記し、遊脚式に α·ks/l² の形で入れ、
    値は 20。コードの注記どおりなら ω = √20 ≈ 4.47 で、論文の 20 と一致しない。
    例解データ (D) は ks = 20 で生成されている。本プロジェクトの再現は (C)(D) の規約
    （ks = 20 を剛性として使う）に合わせ、論文表記との差はここに記録するにとどめる。

分岐速度と例解データの関係（未解決）:
    論文の分岐速度 A〜G は有効 2 桁。A〜E は q̇_x、F・G は ẋ と表記され、同じ量かは
    本文に明記が無い。pronk の節には "varying average speeds" という表現もあり、
    apex 速度か平均速度かは本文だけでは確定しない。
    (D) の枝の端点は BE の始点（4.43）が A=4.4 と合うが、HE・FG・FE の始点も 4.42 付近で、
    C=6.1, D=5.7, E=4.8 とは一致しない。ファイルの端点は分岐点とは限らない。
    したがって分岐速度ゲートは「自前で検出した分岐点」と下記の値の照合で行う。
"""

from pathlib import Path

PROVENANCE: str = (
    "Ding, Sanyal, Gan (2024) 'Breaking Symmetries Leads to Diverse Quadrupedal Gaits', "
    "IEEE RA-L, arXiv 2303.04857. 本文: https://arxiv.org/html/2303.04857v3 "
    "(取得日 2026-12-24 / 2026-12-25、HTML 全文、逐語確認). "
    "公開コードと例解: https://github.com/DLARlab/BreakingSymmetryLeadstoDiverseGaits "
    "commit 6b7afba9b854abd481223aca3634a035d0e92841 (取得日 2026-12-25、blob SHA 一致)."
)

# --- (P) 論文本文の値 ---------------------------------------------------------

# Section III: "k_leg = 10 [mg/l_o], ω_swing = 20 [√(g/l_o)], and I = 2 [m l_o²]"
PAPER_K_LEG: float = 10.0
PAPER_OMEGA_SWING: float = 20.0
PAPER_INERTIA: float = 2.0

# 分岐点の前進速度（単位 √(g·l_o)、有効 2 桁）。値: (速度, 親の枝, 生まれる枝)。
# 枝の名前: PF=pronk、BG/BE=bound、HG/HE=half-bound、FG/FE、GG/GE=gallop（論文の表記）。
BIFURCATION_SPEEDS: dict[str, tuple[float, str, tuple[str, ...]]] = {
    "A": (4.4, "PF", ("BG", "BE")),
    "B": (4.6, "BG", ("HG",)),
    "C": (6.1, "BE", ("HE",)),
    "D": (5.7, "BG", ("FG",)),
    "E": (4.8, "BE", ("FE",)),
    "F": (6.0, "FG", ("GG",)),
    "G": (6.2, "HE", ("GE",)),
}
# 有効 2 桁なので、照合の許容幅は ±0.1 を下限とする。
BIFURCATION_SPEED_TOL: float = 0.1

# --- (C) 公開コードの規約（論文本文に記載なし） -------------------------------

# 無次元化: 胴質量 1、g = 1、胴長 1。hip は COM の後方 lb、肩は前方 1 − lb。
# Para = [k, ks, J, l, osa, lb, kr]
#   k   脚の線形剛性。後脚 kb = 2k/(1 + 1/kr)、前脚 kf = 2k/(1 + kr)（kb + kf = 2k）。
#   ks  遊脚の剛性（コード注記: omega = sqrt(ks)）
#   J   胴のピッチ慣性
#   l   脚の自然長 / 胴長
#   osa 遊脚の中立角
#   lb  COM から hip までの距離
#   kr  後脚と前脚の剛性比 kb/kf
CODE_PARA_NAMES: tuple[str, ...] = ("k", "ks", "J", "l", "osa", "lb", "kr")

# 未知数 22 個の並び。脚の順は BL, FL, BR, FR。
CODE_STATE_NAMES: tuple[str, ...] = (
    "dx", "y", "dy", "phi", "dphi",
    "alphaBL", "dalphaBL", "alphaFL", "dalphaFL",
    "alphaBR", "dalphaBR", "alphaFR", "dalphaFR",
)  # fmt: skip
CODE_TIME_NAMES: tuple[str, ...] = (
    "tBL_TD", "tBL_LO", "tFL_TD", "tFL_LO",
    "tBR_TD", "tBR_LO", "tFR_TD", "tFR_LO",
    "tAPEX",
)  # fmt: skip

# 歩容識別で「時刻が一致」とみなす閾値。
CODE_TIMING_MATCH_TOL: float = 1e-6

# --- (D) 例解データ -----------------------------------------------------------

# 各ファイルは変数 results（29 行 × N 列）1 つ。1 列が 1 周期解。
# 行 0〜12 = CODE_STATE_NAMES、行 13〜21 = CODE_TIME_NAMES、行 22〜28 = Para。
MAT_DIR: Path = Path(__file__).resolve().parents[2] / "data" / "references" / "gan"

# 枝の名前 → (ファイル名, 列数 N)。ファイル名の「20_2」は ks=20, J=2 と読める。
MAT_BRANCHES: dict[str, tuple[str, int]] = {
    "PK": ("PK_20_2.mat", 359),
    "BG": ("BD1_20_2_BG.mat", 176),
    "BE": ("BD1_20_2_BE.mat", 144),
    "HG": ("BD1_20_2_HG.mat", 538),
    "HE": ("BD1_20_2_HE.mat", 180),
    "FG": ("BD1_20_2_FG.mat", 212),
    "FE": ("BD1_20_2_FE.mat", 228),
    "GG": ("BD1_20_2_GG.mat", 277),
    "GE": ("BD1_20_2_GE.mat", 200),
}

# 全ファイル・全列で一定だった Para の実値（2026-12-25 確認）。
MAT_PARA: tuple[float, ...] = (10.0, 20.0, 2.0, 1.0, 0.0, 0.5, 1.0)


def load_branch(name: str):
    """例解データの枝を (未知数 22×N, Para 7) で返す。ファイルが無ければ FileNotFoundError。"""
    from scipy.io import loadmat

    results = loadmat(MAT_DIR / MAT_BRANCHES[name][0])["results"]
    return results[:22], results[22:, 0]
