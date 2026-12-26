# 歩容の系統樹 Stage 1〜2: 剛体胴ばね脚四足の樹を再現する Implementation Plan

**ステータス:** ドラフト（未承認）。下の「着手前に決めること」が決まるまで実装しない。

**Goal:** Ding & Gan 2024 の剛体胴ばね脚四足を自前導出で実装し、pronk を根とする歩容の樹
（bound、half-bound、gallop）を再現する。これが Stage 3（背骨追加）の退化ゲートの錨になる。

**Architecture:** 既存の `HybridModel` / `PhaseSpec`（固定順イベント駆動）は探索に使わない。
接地・離地時刻を未知数にした周期残差を新規に書き、scipy の最小二乗で解く。
検算用に、独立実装のイベント駆動シミュレータを別に持つ。

**Tech Stack:** sympy、numpy、scipy、matplotlib（すべて既存）。新依存なし。

**設計ドキュメント:** `docs/2026-12-24-gait-tree-design.md`（「Stage 0 の確認結果」を先に読むこと）

---

## 着手前に決めること（ぽんぽこ殿）

1. ~~例解 `.mat` をダウンロードして照合に使うか~~ → **取得して使う（ぽんぽこ殿 2026-12-25）**。
   Task 0 と Task 3 のゲートは「不動点の数値一致」に強化する。下の「例解の確認結果」を参照。
2. 公開コードの扱い（同 2）。本計画は「移植しない、式は自前導出、数値の突き合わせのみ」を前提に書いた。
3. ブランチは **main から `feature/gait-tree` を切った（ぽんぽこ殿 2026-12-25）**。フェーズ名は未決。
   （経緯）当初の作業ブランチは `feature/phase6-quadruped`（main 未マージ、Phase 6/7 を含む）。
   新ブランチを main から切るか、Phase 6/7 を先に閉じてマージするか。
4. 接地脚の剛性の規約。論文は k_leg=10（単位 mg/l_o、m は全質量）、コードは胴質量 M=1 で k=10。
   足質量→0 では一致するはずだが、Task 0 で確認して `references_gan.py` に明記する。

## 例解の確認結果（2026-12-25 取得）

- 出典: `DLARlab/BreakingSymmetryLeadstoDiverseGaits` の `Section1_exemplary_solutions/`、
  commit `6b7afba9b854abd481223aca3634a035d0e92841`（2024-08-08）。9 個とも git blob SHA の一致を確認。
- 置き場所: `data/references/gan/`（`data/` は gitignore 済み。ライセンス未確定のためコミットしない）。
- 中身は「例解 1 点」ではなく**枝の全体**だった。各ファイルは変数 `results`（29 行 × N 列）1 つで、
  1 列が 1 つの周期解。行 1〜22 が未知数（初期状態 13 + 時刻 8 + tAPEX）、行 23〜29 が `Para`。
- `Para` は全ファイル・全列で一定: `[k, ks, J, l, osa, lb, kr] = [10, 20, 2, 1, 0, 0.5, 1]`。
  ファイル名の「20_2」は ks=20, J=2 と読める。
- 枝ごとの点数と前進速度（行 1、apex での dx）の範囲:

  | ファイル | N | 始点 | 終点 | 最小 | 最大 |
  |---|---|---|---|---|---|
  | PK | 359 | −0.007 | 10.04 | −0.007 | 10.04 |
  | BG | 176 | 4.274 | 10.02 | 4.192 | 10.02 |
  | BE | 144 | 4.432 | 10.02 | 4.418 | 10.02 |
  | HG | 538 | 4.506 | 4.425 | 3.092 | 4.506 |
  | HE | 180 | 4.425 | 6.048 | 4.425 | 6.137 |
  | FG | 212 | 4.424 | 5.646 | 4.424 | 5.993 |
  | FE | 228 | 4.427 | 4.834 | 3.839 | 4.834 |
  | GG | 277 | 5.912 | 4.939 | 4.939 | 5.912 |
  | GE | 200 | 4.939 | 6.136 | 4.939 | 6.136 |

  HG の終点と HE の始点、GG の終点と GE の始点は同じ列（枝がつながっている）。
- **ks の意味（Task 0 で確認、食い違いは残る）。** 論文本文には遊脚の運動方程式が無い
  （先行研究 [12] に委譲）。論文は ω_swing=20 [√(g/l_o)] と書くが、コードは
  「ks: swing stiffness, omega = sqrt(ks)」と注記して ks=20 を使う（ω=√20≈4.47）。
  例解は ks=20 で生成されているので、再現は**コードと例解の規約（ks=20 を剛性として使う）**に
  合わせる。論文の図がどちらの値かは不明。`references_gan.py` に記録済み。
- **未解決 2: 枝の端点と論文の分岐速度 A〜G の対応。** BE の始点 4.43 は A=4.4 と合うが、
  HE・FG・FE の始点も 4.42 付近で、論文の C=6.1, D=5.7, E=4.8 とは一致しない。
  ファイルの端点が分岐点とは限らない（枝の途中から保存、折り返しあり）。Task 5 のゲートは
  「端点の速度」ではなく「自前で検出した分岐点」と論文値の照合のままにし、`.mat` は
  「同じ枝の上に乗っているか」（残差と、最近傍列との距離）の確認に使う。
- 追加で使えるゲート: PK 枝の第 1 列（その場 pronk、y=1.1171, tAPEX=1.5645）は、
  Task 2 の解析解ゲートと独立に突き合わせられる。

## 無次元化と記号（公開コードの規約に合わせる。照合を楽にするため）

- 胴質量 1、g=1、胴長 1。hip は COM の後方 `lb`、肩は前方 `1−lb`。脚の自然長 `l`。
- 状態 14 個: `x, ẋ, y, ẏ, φ, φ̇` と 4 脚（後左 BL、前左 FL、後右 BR、前右 FR）の `α, α̇`。
- 脚角 α は胴に対する相対角。脚の絶対角は `α+φ`（鉛直下向き基準）。
- パラメータ: `k`（脚ばね）、`ks`（振り出しばね、ω=√ks）、`J`（胴ピッチ慣性）、`l`、`lb`。
  公開コードにある静止角 `osa` と前後剛性比 `kr` は Stage 1〜2 では 0 と 1 に固定し、引数に含めない。

## File Structure

- Create: `src/crane/references_gan.py` — 文献値と provenance
- Create: `src/crane/models/slip_quadruped.py` — モデル（導出、力学、エネルギー）
- Create: `src/crane/gait.py` — 時刻未知数の周期残差、求解、歩容識別、妥当性チェック
- Create: `src/crane/continuation.py` — 枝の追跡、分岐検出、枝切替
- Create: `scripts/gait_tree.py` — 樹の計算と図（Task 6）
- Modify: `src/crane/viz.py` — ばね脚四足のアニメ（Task 6）
- Tests: `test_references_gan.py`、`test_slip_quadruped_dynamics.py`、`test_gait_pronk.py`、
  `test_gait_validity.py`、`test_continuation.py`、`test_gait_tree_literature.py`

ファイル 4 つの新設は多めだが、モデル・周期解・追跡は Stage 3 で背骨モデルから再利用するので分ける。

---

## Task 0: 文献値の記録

- [x] `references_gan.py` に、設計メモ「照合に使える数値」の分岐速度 A〜G、パラメータ
      （k_leg=10、ω_swing=20、I=2）、非対称モデルの記述を provenance（URL、取得日 2026-12-24、
      取得形態 = HTML 全文）付きで記録する。有効 2 桁であることを明記する。
- [x] 公開コードから読み取った規約（無次元化、未知数 22 個の並び、歩容識別の閾値 1e-6）を
      「コード由来、論文本文に記載なし」と区別して記録する。
- [x] （`.mat` 使用が許可された場合のみ）例解を `data/references/gan/` に置き、`scipy.io.loadmat` で
      読めることを確認する。`Para` の実値を記録し、「20_2」の意味を確定する。
- [x] `test_references_gan.py`: 値の型と範囲の健全性テスト。

**コミット:** `docs: add Ding & Gan reference values with provenance`

## Task 1: モデルの導出と不変量

- [x] 接地脚の運動学的従属を sympy で導出する。足先位置 `hip + l_leg·[sin(α+φ), −cos(α+φ)]` の
      水平成分を固定、鉛直成分を 0 とする拘束から `α̇` と `α̈` を `(y, φ, ẋ, ẏ, φ̇, ẍ, ÿ, φ̈)` の式で得る。
- [x] 胴の力学: 接地脚のばね力（脚軸方向、`(l − hip高さ/cos(α+φ))·k`）の合力とトルク。
- [x] 遊脚の振り出し振動子: 足質量 m_o の振り子を導出し、`ks` を m_o に比例させたまま m_o→0 の
      極限を sympy で取る。導出した式が公開コードの遊脚の式と数値的に一致するかを、
      ランダムな状態 100 点で突き合わせる（一致しなければ STOP して報告）。
- [x] 接地・離地での脚角速度リセット（運動学的な値へ）。
- [x] `energy(state, contact, p)`: 胴の運動・位置エネルギー + 接地脚のばねエネルギー。
- [x] `test_slip_quadruped_dynamics.py`:
  - 飛行相で胴が放物運動する（解析解と 1e-10）
  - 全脚接地・φ=0・左右前後対称の状態から、エネルギー drift < 1e-9
  - 接地脚の足先が動かない（位置 drift < 1e-9）

**結果（2026-12-26）:**
- 遊脚式は κ = ks·m_o と置くと m_o で割り切れ、極限操作なしで公開コードの式と一致した
  （ランダム 100 点、1e-12）。接地脚の α̇ も公開コードの式と 1e-12 で一致。
- 離地でのリセットは不要だった。接地中は α̇ を拘束の α̈ で積分するので、接地時に一度
  拘束の値へ置き換えれば離地まで拘束の値を保つ（テストで差 < 1e-9 を確認）。
- 先行確認（スクラッチ、テスト化は Task 3）: 例解 9 枝 × 各 5 列を自前モデルで 1 周期積分し、
  周期性の残差は最大 1.5e-10、足先の接地条件の残差は最大 2.7e-10。
- sympy の導出は初回 約 6 秒（`lru_cache`）。

**コミット:** `feat: spring-leg quadruped model with massless-leg limit`

## Task 2: 時刻未知数の周期残差と、その場 pronk の解析ゲート

- [x] `gait_residual(X, p)`: 未知数 22（初期状態 13 + イベント時刻 8 + apex 時刻）。イベント時刻を
      ソートして区間ごとに `solve_ivp`（rtol=atol=1e-12）で積分し、接地フラグは時刻の大小で決める。
      残差 = 周期性 13 + 足先接地条件 8 + apex の ẏ=0。
- [x] `solve_gait(X0, p)`: `scipy.optimize.least_squares`（method="lm"）。収束履歴を残す。
- [x] `identify_gait(X)`: 時刻の一致で pronk / bound / half-bound（前・後）/ gallop を分類し、
      apex の φ̇ の符号で G / E を付ける。**これは機械的なラベルで、歩容としての判定ではない。**
- [x] **解析ゲート（文献不要の退化ゲート）**: ẋ=0、φ=0、4 脚同時のその場 pronk は、剛性 4k の
      1 次元ばね質点の跳躍に帰着する。周期 = 飛行時間 + 接地中の半周期相当を解析式で出し、
      数値解と 1e-9 で一致させる。
- [x] `test_gait_pronk.py`: 上の解析ゲート、残差ノルム < 1e-10、分類が pronk。

**結果（2026-12-26）:**
- 解析解（`in_place_pronk`）をそのまま残差に入れて 9e-13（apex 高さ 1.02 / 1.1 / 1.3）。
  解析解からずらして求解すると 3 反復で 8.6e-14 に収束し、収束先と解析解の差は 6.7e-13。
- 計画からの変更: 求解は `least_squares(method="lm")` をやめ、最小ノルムの Newton 法
  （`np.linalg.lstsq` + 歩幅半減）を自前で書いた。LM は特異な Jacobian と積分誤差のもとで
  停止判定に届かず、400 秒で終わらなかったため。積分は DOP853、rtol=atol=1e-12。
- 先行確認（スクラッチ、テスト化は Task 3）: 例解 9 枝の各 1 列で残差 1.6e-12〜1.9e-10、
  `identify_gait` のラベルは 9 枝ともファイル名と一致。
- 所要時間: 残差 1 回 約 0.1 秒、求解 1 点 8〜20 秒。**ただし HG 枝の近くで 1 点 199 秒の例があった**
  （ずらした初期値の途中で積分が重くなる）。Task 4 の追跡では予測子が良いので軽くなる見込みだが未確認。

**コミット:** `feat: timing-unknown periodic gait solver with in-place pronk gate`

## Task 3: 妥当性チェックと独立検算

- [ ] `check_validity(X, p)`: 接地中に脚長が自然長以下、ばね力 ≥ 0、遊脚の足先が地面より上、
      イベント時刻が 1 周期内。違反の種類と時刻を返す。
- [ ] 独立実装のイベント駆動シミュレータ `simulate_events(state0, p, t_end)`: 接地（脚長 = l かつ
      短縮中）と離地（脚長 = l かつ伸長中）を `solve_ivp` の events で検出する。
- [ ] `test_gait_validity.py`: Task 2 の pronk 解をイベント駆動で 3 周期流し、時刻未知数方式の
      イベント時刻と 1e-8 で一致、状態が周期的に戻ること。
- [ ] （`.mat` 使用が許可された場合）例解 9 種を `gait_residual` に入れて残差 < 1e-8、
      `identify_gait` の結果がファイル名の歩容と一致。**ここが最強の文献ゲートになる。**

**コミット:** `feat: gait validity check and independent event-driven simulator`

## Task 4: 枝の追跡（pronk 枝）

- [ ] `continuation.py` の `trace_branch(X1, X2, p, radius, max_steps)`: 割線予測 +
      「直前解からの距離 = radius」を残差に足した修正子。停止理由を必ず返す
      （収束失敗、妥当性違反、速度範囲外、周回、分岐検出）。
- [ ] その場 pronk から前進 pronk の枝（PF）を速度 0 → 7 まで追跡する。
- [ ] `test_continuation.py`: 枝上の全点で残差 < 1e-9、エネルギーが枝に沿って単調、
      全点が pronk に分類され妥当性違反なし。

**コミット:** `feat: secant-predictor continuation for conservative gait branches`

## Task 5: 分岐検出と枝切替、樹の再現（文献ゲート）

- [ ] 分岐検出: 拡大 Jacobian（残差 + 球面拘束）の最小特異値を枝に沿って監視し、符号付き指標
      （行列式の符号または最小特異値の極小）で分岐点を挟み込む。保存系由来の自明な零方向を
      除いたうえで判定する。公開コードの「左右一致の対の数」判定は補助として併用する。
- [ ] 枝切替: 分岐点で零空間方向へ小さく摂動して `solve_gait`、元の枝と異なる解に収束したら
      そこから `trace_branch`。
- [ ] PF → BG / BE、BG → HG / FG、BE → HE / FE、FG → GG、HE → GE の順に樹を伸ばす。
- [ ] `test_gait_tree_literature.py`: 分岐速度 A〜G が `references_gan.py` の値と ±0.1 で一致
      （文献が有効 2 桁のため）。各枝の歩容ラベルが文献と一致。
- [ ] 一致しない分岐があれば緩和せず、どの分岐がどれだけずれたかを報告して STOP する。

**コミット:** `feat: bifurcation detection and branch switching; reproduce gait tree`

## Task 6: 可視化と観察

- [ ] `viz.py` にばね脚四足のアニメ（胴、4 脚、接地中の脚は色を変える）。
- [ ] `scripts/gait_tree.py`: 樹の図（横軸 ẋ、縦軸 φ̇、枝ごとに色）、各枝の代表解の mp4、
      接地図（footfall diagram）、`tree.json` を `data/runs/<timestamp>_gait_tree/` に出力。
- [ ] **ぽんぽこ殿の目視判定**: 各枝の動画が、その名前の歩容に見えるか。機械的ラベルと
      見た目が食い違う枝があれば記録する（Heron の「バネ前進」の教訓）。
- [ ] README と GOALS.md に結果とゲートの合否を追記。

**コミット:** `feat: gait tree visualization and demo script` / `docs: record gait tree results`

---

## この計画でやらないこと

- 背骨（Stage 3、別計画）
- 固有値と basin（Stage 4。Task 3 のイベント駆動シミュレータが土台になる）
- 前後非対称（`lb`≠0.5、`kr`≠1）。引数は `lb` だけ残し、樹の再現は対称モデルで行う
- walk / trot など飛行相のない歩容（Ding & Gan の対象外。Gan 2016 の全文入手後に検討）

## リスク

| リスク | 対策 |
|---|---|
| 遊脚の式が自前導出と公開コードで一致しない | Task 1 の突き合わせで検出。差の原因（極限の取り方、規約）を報告して STOP |
| Levenberg–Marquardt が別の解や非物理解に落ちる | Task 3 の妥当性チェックを追跡の各点で必ず通す |
| 分岐速度が ±0.1 で合わない | パラメータ規約（Task 0 の 4）を再確認。`.mat` があれば不動点で直接比較 |
| 1 点の求解が遅い（22 未知数 × 有限差分 × 高精度積分） | まず 1 点の所要時間を測って報告。必要なら変分方程式や並列化を別タスクで提案 |
