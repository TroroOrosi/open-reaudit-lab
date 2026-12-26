# Open Re-Audit Lab — Case #01: Pantheon+SH0ES (Brout et al. 2022)

**English / 日本語**

公開論文の主要数値を、著者リポジトリのコードを取得・実行せず、公開データ4点と手で書き替えられる仕様ファイル（`spec.json`）から再計算し（実装には外部AIを使っており、学習データ由来の影響は排除できません）、**「仕様の読み落としを1つずつ直すと、出力がどこまで変わるか」**と**「前処理・前提の選択1つで結論が動くか保たれるか」**をブラウザと 1 コマンドで検証できるオープン再現プロジェクトの第1号です。

An open, single-command independent re-audit and specification-sensitivity lab for **Brout et al. (2022, *ApJ* 938, 110; arXiv:2202.04077)** *The Pantheon+ Analysis: Cosmological Constraints* (1,701 light curves of 1,550 Type Ia supernovae + full 1701×1701 `STAT+SYS` covariance).

## 検証対象 / Target Paper & Data

- **Paper**: Brout, D. et al. (2022), *ApJ*, 938, 110 — DOI: `10.3847/1538-4357/ac8e04` / arXiv: `2202.04077v2`
- **Target Table**: Table 3 (Flat ΛCDM) — Pantheon+SH0ES: $H_0 = 73.6 \pm 1.1\text{ km s}^{-1}\text{Mpc}^{-1}$, $\Omega_M = 0.334 \pm 0.018$; Pantheon+ SNe Ia alone: $\Omega_M = 0.334 \pm 0.018$
- **External Reference**: Planck 2018 (Planck Collaboration 2020, *A&A* 641, A6; DOI: `10.1051/0004-6361/201833910`) — $H_0 = 67.4 \pm 0.5$, $\Omega_M = 0.315 \pm 0.007$
- **Data Source**: Fetched directly at runtime from [`PantheonPlusSH0ES/DataRelease`](https://github.com/PantheonPlusSH0ES/DataRelease) (not redistributed in this repository).

## 対話ラボ / Interactive lab

https://troroorosi.github.io/open-reaudit-lab/

## 1 コマンド再現 / One-Command Reproduction

Requirements: Git, Python 3.10+ with pip, and Node.js (for the JavaScript syntax check). Pantheon+ files are downloaded from the official DataRelease at runtime.

First, clone the repository and enter its directory:

```text
git clone https://github.com/TroroOrosi/open-reaudit-lab.git
cd open-reaudit-lab
```

Then run the command for your shell.

**Windows PowerShell 5.1**

```powershell
cmd.exe /d /c "python -m pip install -r requirements.txt && python reproduce.py && python test_reproduce.py"
```

**PowerShell 7 or Bash**

```text
python -m pip install -r requirements.txt && python reproduce.py && python test_reproduce.py
```

If `numpy` is already installed:

```bash
python reproduce.py
python test_reproduce.py
```

- `reproduce.py` downloads the 4 official data files into `./data/`, verifies SHA-256 checksums, solves all 4 correction stages and 13 sensitivity variants from `spec.json`, writes `results.json`, and regenerates the standalone interactive HTML lab `docs/index.html`.
- Open `docs/index.html` in any browser (zero external CDN dependencies; works offline).

## 主な実測結果 / Key Empirical Findings

1. **論文公表値の再計算**: 著者コードを取得・実行せず `spec.json` とフル共分散行列から最尤推定した結果、$H_0 = 73.53 \pm 1.02\text{ km s}^{-1}\text{Mpc}^{-1}$・$\Omega_M = 0.3318 \pm 0.0180$（SNe Ia単独 $\Omega_M = 0.3316 \pm 0.0182$）となり、Brout et al. (2022) Table 3（$H_0=73.6\pm1.1$, $\Omega_M=0.334\pm0.018$）との差は公表誤差に対して $H_0$ が $0.06\sigma$、$\Omega_M$ が $0.12\sigma$。
2. **素朴な初稿の想定例 → 仕様どおりの訂正（3段階の軌跡）**:
   - 仕様書を読まずに組んだ場合を想定した「対角誤差のみ + 重複CID削除 + `zCMB`」（Stage 0。特定の AI の出力ではない）では、$H_0 = 72.06 \pm 1.87$, $\Omega_M = 0.3768 \pm 0.0202$, $\chi^2/\text{dof} = 0.450$ となり、**Planck 2018 との 5.41σ のハッブルテンションが 2.41σ（3σ未満）に縮んで見える**。
   - README の警告と論文 Sec.2 に合わせて ①フル共分散行列（`4.46σ`）→ ②重複CID保持（`5.07σ`）→ ③`zHD`＋`(1+zHEL)`（`5.41σ`）と1項目ずつ訂正するごとに論文公表値へ収束する過程を全記録。
   - **実際の AI は間違えなかった**: Gemini・Grok・GPT (Codex)・Claude Sonnet に公式 README の警告を渡さず1回ずつ解かせたところ、4つとも Stage 3 と同じ選択をした（スクリプトは未実行）。質問文と全回答: [`ai_trials/2026-12-24.md`](ai_trials/2026-12-24.md)
3. **頑健性と仕様依存性の対比（誇張なし）**:
   - 非対角成分を含む共分散行列で $H_0$ を推定した11条件では、$H_0 = 73.00 \sim 73.69$、Planck 2018 との標準化差は $4.75\sigma \sim 5.51\sigma$。対角誤差のみでは $3.87\sigma$。
   - $\Omega_M$ は公開時の13条件で $0.328 \sim 0.362$ の範囲を取る。
   - なお公開データ `Pantheon+SH0ES.dat` は全 1,701 行、単純な `CID` 列のユニーク数は 1,543 件。

## 別の前処理案を試す / Propose an Alternative Specification

`spec.json` の `sensitivity_cases` に1項目追加して `python reproduce.py --offline` を実行するだけで、新しい前処理条件の結果とグラフが `docs/index.html` に反映されます。妥当な別案は GitHub Issue / PR でお寄せください。

## ロードマップ（第2号以降）

- **Case #01（本件）**: Pantheon+SH0ES (Brout et al. 2022) Flat ΛCDM 独立再計算＆前提感度ラボ
- **Case #02（次期）**: wCDM / w0waCDM 拡張および DESI BAO 公開データとの結合検証
- **Case #03（次期）**: 有名 AI 評価ベンチマーク公開生データの採点ルール感度検証（仕様の読み落とし→訂正の評価ベンチマーク化）
