#!/usr/bin/env python3
"""Verification tests for Open Re-Audit Lab Case #01 (Pantheon+SH0ES)."""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent

# Published full-covariance H0 cases. Cases you add to spec.json are checked for consistency
# (rows drawn == rows fitted), but are not required to agree with the published conclusion.
PUBLISHED_FULL_COV = {
    "baseline", "stat_only", "frame_zcmb", "frame_zhel", "no_zhel_factor", "zmin_0",
    "zmin_0023", "zmin_005", "zmax_05", "shoes_hf", "dedup_cid",
}


def test_outputs_exist_and_valid():
    results_path = HERE / "results.json"
    html_path = HERE / "docs" / "index.html"
    assert results_path.exists(), "results.json not found; run reproduce.py first"
    assert html_path.exists(), "docs/index.html not found; run reproduce.py first"

    res = json.loads(results_path.read_text(encoding="utf-8"))
    assert res["total_light_curves"] == 1701
    assert res["total_unique_sne"] == 1543  # distinct CID strings in Pantheon+SH0ES.dat
    assert len(res["data_checksums_sha256"]) == 4

    # 1. Baseline matches Brout et al. (2022) Table 3 within tolerance (0.25 sigma)
    pub = res["spec"]["paper"]["published_values"]["pantheon_plus_shoes"]
    base = next(x["fit"] for x in res["sensitivity"] if x["id"] == "baseline")
    assert abs(base["H0"] - pub["H0"]) < 0.25 * pub["H0_err"], f"H0 mismatch: {base['H0']} vs {pub['H0']}"
    assert abs(base["Om"] - pub["Om"]) < 0.25 * pub["Om_err"], f"Om mismatch: {base['Om']} vs {pub['Om']}"
    assert 0.80 < base["chi2_dof"] < 1.05, f"Unexpected chi2/dof: {base['chi2_dof']}"

    # 2. SNe Ia alone matches Brout et al. (2022) abstract Om = 0.334 ± 0.018
    sn_only = next(x["fit"] for x in res["sensitivity"] if x["id"] == "sn_only")
    assert sn_only["H0"] is None
    assert abs(sn_only["Om"] - 0.334) < 0.25 * 0.018

    # 3. Constructed naive stage exhibits severe distortion (Hubble tension collapses below 3 sigma!)
    st0 = res["audit_trail"][0]["fit"]
    st3 = res["audit_trail"][-1]["fit"]
    assert st0["chi2_dof"] < 0.6, f"Expected abnormally low chi2/dof for DIAG trap, got {st0['chi2_dof']}"
    assert st0["planck_H0_tension_sigma"] < 3.0, f"Expected naive AI tension < 3 sigma, got {st0['planck_H0_tension_sigma']}"
    assert abs(st0["Om"] - base["Om"]) > 0.04, f"Expected >0.04 Om shift in naive AI stage, got {st0['Om']}"
    assert st3["H0"] == base["H0"] and st3["Om"] == base["Om"]

    # 4. Hubble tension persists (>4.5 sigma) across all 11 full-covariance H0 variants,
    #    while diagonal-only collapses below 4.0 sigma
    ids = [x["id"] for x in res["sensitivity"]]
    assert len(ids) == len(set(ids)), "Duplicate id in sensitivity_cases; give your added case a new id"
    full_cov_h0 = [x["fit"] for x in res["sensitivity"] if x["id"] in PUBLISHED_FULL_COV]
    diag_h0 = next(x["fit"] for x in res["sensitivity"] if x["id"] == "diag_only")
    assert len(full_cov_h0) == len(PUBLISHED_FULL_COV) == 11
    for c in full_cov_h0:
        assert c["planck_H0_tension_sigma"] > 4.5, f"Unexpected low full-cov tension: {c}"
    assert diag_h0["planck_H0_tension_sigma"] < 4.0
    h0_cases = full_cov_h0

    # The diagram must reflect the same row selection as the fit, including SH0ES flags and CID deduplication.
    for case in res["sensitivity"]:
        plot = case["plot_data"]
        n_cal = len(plot["cal_points"])
        assert n_cal == case["fit"]["n_cal"], case["id"]
        assert n_cal + sum(b["count"] for b in plot["hf_bins"]) == case["fit"]["n"], case["id"]

    # 5. HTML embeds JSON cleanly and JS parses cleanly with Node
    html = html_path.read_text(encoding="utf-8")
    assert "__EMBEDDED_RESULTS_JSON__" not in html
    assert "Pantheon+SH0ES" in html
    m = re.search(r"<script>(.*)</script>", html, flags=re.S)
    assert m, "Inline script not found in docs/index.html"
    js_code = m.group(1)
    with tempfile.NamedTemporaryFile("w", suffix=".js", encoding="utf-8", delete=False) as tf:
        tf.write(js_code)
        js_path = Path(tf.name)
    try:
        proc = subprocess.run(["node", "--check", str(js_path)], capture_output=True, text=True)
        assert proc.returncode == 0, f"JS syntax error: {proc.stderr}"
    finally:
        js_path.unlink(missing_ok=True)

    print("[PASS] All 5 verification suites passed!")
    print(f"  Stage 0 (constructed naive example): H0={st0['H0']}±{st0['H0_err']}, Om={st0['Om']}±{st0['Om_err']}, chi2/dof={st0['chi2_dof']}")
    print(f"  Stage 3 (Baseline): H0={base['H0']}±{base['H0_err']}, Om={base['Om']}±{base['Om_err']}, chi2/dof={base['chi2_dof']}")
    print(f"  Tension range across 11 full-cov cases: {min(c['planck_H0_tension_sigma'] for c in h0_cases)}σ .. {max(c['planck_H0_tension_sigma'] for c in h0_cases)}σ (diag-only: {diag_h0['planck_H0_tension_sigma']}σ)")


if __name__ == "__main__":
    test_outputs_exist_and_valid()
