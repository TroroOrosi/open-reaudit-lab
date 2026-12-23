#!/usr/bin/env python3
"""Independent Re-Audit & Specification Sensitivity Lab for Pantheon+SH0ES (Brout et al. 2022).

Single-command reproducible pipeline:
  1. Verifies or downloads official Pantheon+SH0ES public data (Brout+2022 / Scolnic+2022)
     and computes SHA-256 checksums.
  2. Reads human-editable `spec.json` (Single Source of Truth).
  3. Runs independent Flat LCDM full-covariance chi-square minimization (profile MLE + Fisher errors)
     without reading author analysis scripts, for both:
       - AI naive implementation -> human spec review 4-stage audit trail
       - 13 single-assumption sensitivity cases
  4. Outputs `results.json` and regenerates the standalone interactive lab `docs/index.html`.

Dependencies: Python 3.10+ and NumPy (no SciPy required).
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import math
import shutil
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

C_KMS = 299792.458
GL_X, GL_W = np.polynomial.legendre.leggauss(32)
GL_T = 0.5 * (GL_X + 1.0)
GL_WT = 0.5 * GL_W


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_data(spec: dict[str, Any], data_dir: Path, allow_download: bool = True) -> dict[str, str]:
    data_dir.mkdir(parents=True, exist_ok=True)
    base_url = spec["data_sources"]["base_raw_url"]
    checksums: dict[str, str] = {}
    for fn in spec["data_sources"]["files"]:
        dst = data_dir / fn
        if not dst.exists():
            if not allow_download:
                raise FileNotFoundError(f"Missing required data file (offline mode): {dst}")
            url = base_url + urllib.request.quote(fn)
            print(f"[download] {url} -> {dst}", flush=True)
            req = urllib.request.Request(url, headers={"User-Agent": "open-reaudit-lab/1.0"})
            with urllib.request.urlopen(req, timeout=90) as r:
                dst.write_bytes(r.read())
        checksums[fn] = sha256_file(dst)
    return checksums


def load_table(path: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as f:
        header = f.readline().strip().split()
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            d: dict[str, Any] = {}
            for k, v in zip(header, parts):
                if k == "CID":
                    d[k] = v
                elif k in ("IDSURVEY", "IS_CALIBRATOR", "USED_IN_SH0ES_HF", "NDOF"):
                    d[k] = int(v)
                else:
                    d[k] = float(v)
            rows.append(d)
    return rows


def load_cov(path: Path) -> np.ndarray:
    tokens = path.read_text(encoding="utf-8").split()
    n = int(tokens[0])
    arr = np.array(tokens[1 : 1 + n * n], dtype=np.float64)
    if arr.size != n * n:
        raise ValueError(f"Covariance file {path} expected {n*n} values, got {arr.size}")
    return arr.reshape((n, n))


def mu_theory(z_cosmo: np.ndarray, z_hel: np.ndarray, H0: float, Om: float) -> np.ndarray:
    zp = z_cosmo[:, None] * GL_T[None, :]
    ez = np.sqrt(Om * (1.0 + zp) ** 3 + (1.0 - Om))
    dc = z_cosmo * np.sum(GL_WT[None, :] / ez, axis=1)
    dl_mpc = (C_KMS / H0) * (1.0 + z_hel) * dc
    return 5.0 * np.log10(dl_mpc) + 25.0


def build_mask(rows: list[dict[str, Any]], params: dict[str, Any]) -> np.ndarray:
    z_col = params["z_col"]
    z_vals = np.array([r[z_col] for r in rows], dtype=np.float64)
    is_cal = np.array([r["IS_CALIBRATOR"] == 1 for r in rows], dtype=bool)
    in_hf = np.array([r["USED_IN_SH0ES_HF"] == 1 for r in rows], dtype=bool)

    if params.get("shoes_hf_only", False):
        mask = in_hf | (is_cal if params["use_calibrators"] else False)
    else:
        z_cut = (z_vals > params["z_min"]) & (z_vals < params["z_max"])
        mask = (z_cut | is_cal) if params["use_calibrators"] else z_cut

    if params.get("dedup_cid", False):
        seen: set[str] = set()
        uniq = np.zeros(len(rows), dtype=bool)
        for i, r in enumerate(rows):
            if mask[i] and r["CID"] not in seen:
                seen.add(r["CID"])
                uniq[i] = True
        mask = uniq

    return mask


def fit_case(
    rows: list[dict[str, Any]],
    cov_sys: np.ndarray,
    cov_stat: np.ndarray,
    params: dict[str, Any],
    planck: dict[str, Any],
) -> dict[str, Any]:
    mask = build_mask(rows, params)
    idx = np.where(mask)[0]
    sub_rows = [rows[i] for i in idx]
    n = len(sub_rows)

    z_col = params["z_col"]
    use_zhel = bool(params["use_zhel"])
    use_calibrators = bool(params["use_calibrators"])
    cov_mode = params["cov"]

    z_cosmo = np.array([r[z_col] for r in sub_rows], dtype=np.float64)
    z_hel = np.array([r["zHEL"] if use_zhel else r[z_col] for r in sub_rows], dtype=np.float64)
    mb = np.array([r["m_b_corr"] for r in sub_rows], dtype=np.float64)
    ceph = np.array([r["CEPH_DIST"] for r in sub_rows], dtype=np.float64)
    is_cal = np.array([r["IS_CALIBRATOR"] == 1 for r in sub_rows], dtype=bool)

    use_full_cov = cov_mode in ("STAT+SYS", "STATONLY")
    if use_full_cov:
        cov_src = cov_sys if cov_mode == "STAT+SYS" else cov_stat
        C = cov_src[np.ix_(idx, idx)]
        L = np.linalg.cholesky(C)
        Linv = np.linalg.inv(L)
        Cinv = Linv.T @ Linv
    else:
        sig = np.array([r["m_b_corr_err_DIAG"] for r in sub_rows], dtype=np.float64)
        inv_var = 1.0 / (sig ** 2)

    if not use_calibrators:
        if use_full_cov:
            Cinv_1 = Cinv @ np.ones(n)
            denom = float(np.sum(Cinv_1))

            def eval_om_sn(Om: float) -> tuple[float, float]:
                y = mb - mu_theory(z_cosmo, z_hel, 70.0, Om)
                M = float(np.dot(Cinv_1, y)) / denom
                r = y - M
                return float(r @ (Cinv @ r)), M
        else:
            denom = float(np.sum(inv_var))

            def eval_om_sn(Om: float) -> tuple[float, float]:
                y = mb - mu_theory(z_cosmo, z_hel, 70.0, Om)
                M = float(np.dot(inv_var, y)) / denom
                r = y - M
                return float(np.sum(inv_var * r * r)), M

        oms = np.linspace(0.15, 0.55, 81)
        bi = int(np.argmin([eval_om_sn(om)[0] for om in oms]))
        a, b = float(oms[max(0, bi - 2)]), float(oms[min(len(oms) - 1, bi + 2)])
        for _ in range(36):
            m1 = a + 0.38196601125 * (b - a)
            m2 = a + 0.61803398875 * (b - a)
            if eval_om_sn(m1)[0] < eval_om_sn(m2)[0]:
                b = m2
            else:
                a = m1
        om_best = 0.5 * (a + b)
        c2_best, M_best = eval_om_sn(om_best)
        h = 1e-4
        d2 = (eval_om_sn(om_best + h)[0] - 2.0 * c2_best + eval_om_sn(om_best - h)[0]) / (h * h)
        om_err = math.sqrt(2.0 / d2)
        return {
            "n": n,
            "n_cal": 0,
            "n_unique_cid": len({r["CID"] for r in sub_rows}),
            "H0": None,
            "H0_err": None,
            "Om": round(om_best, 4),
            "Om_err": round(om_err, 4),
            "M": round(M_best, 4),
            "M_err": None,
            "chi2": round(c2_best, 2),
            "dof": n - 2,
            "chi2_dof": round(c2_best / (n - 2), 4),
            "planck_H0_tension_sigma": None,
            "planck_Om_diff_sigma": round((om_best - planck["Om"]) / math.hypot(om_err, planck["Om_err"]), 2),
        }

    hf_f = (~is_cal).astype(np.float64)
    X = np.column_stack([np.ones(n), -hf_f])  # parameters: [M, d=5*log10(H0/70)]
    if use_full_cov:
        Cinv_X = Cinv @ X
        Ginv = np.linalg.inv(X.T @ Cinv_X)
        P_beta = Ginv @ Cinv_X.T

        def eval_om(Om: float) -> tuple[float, float, float, float]:
            mu70 = mu_theory(z_cosmo, z_hel, 70.0, Om)
            y0 = np.where(is_cal, mb - ceph, mb - mu70)
            beta = P_beta @ y0
            r = y0 - X @ beta
            c2 = float(r @ (Cinv @ r))
            return c2, 70.0 * (10.0 ** (float(beta[1]) / 5.0)), float(beta[0]), float(beta[1])
    else:
        W_X = X * inv_var[:, None]
        Ginv = np.linalg.inv(X.T @ W_X)
        P_beta = Ginv @ W_X.T

        def eval_om(Om: float) -> tuple[float, float, float, float]:
            mu70 = mu_theory(z_cosmo, z_hel, 70.0, Om)
            y0 = np.where(is_cal, mb - ceph, mb - mu70)
            beta = P_beta @ y0
            r = y0 - X @ beta
            c2 = float(np.sum(inv_var * r * r))
            return c2, 70.0 * (10.0 ** (float(beta[1]) / 5.0)), float(beta[0]), float(beta[1])

    oms = np.linspace(0.08, 0.68, 61)
    bi = int(np.argmin([eval_om(om)[0] for om in oms]))
    a, b = float(oms[max(0, bi - 2)]), float(oms[min(len(oms) - 1, bi + 2)])
    for _ in range(36):
        m1 = a + 0.38196601125 * (b - a)
        m2 = a + 0.61803398875 * (b - a)
        if eval_om(m1)[0] < eval_om(m2)[0]:
            b = m2
        else:
            a = m1
    om_best = 0.5 * (a + b)
    c2_best, H0_best, M_best, _ = eval_om(om_best)

    # Gauss-Newton Fisher matrix for (M, d, Om)
    h_om = 1e-4
    mu_p = mu_theory(z_cosmo, z_hel, 70.0, om_best + h_om)
    mu_m = mu_theory(z_cosmo, z_hel, 70.0, om_best - h_om)
    dmu_dom = np.where(is_cal, 0.0, (mu_p - mu_m) / (2.0 * h_om))
    J = np.column_stack([-np.ones(n), hf_f, -dmu_dom])
    F = (J.T @ (Cinv @ J)) if use_full_cov else (J.T @ (J * inv_var[:, None]))
    Cov_p = np.linalg.inv(F)

    M_err = math.sqrt(float(Cov_p[0, 0]))
    d_err = math.sqrt(float(Cov_p[1, 1]))
    om_err = math.sqrt(float(Cov_p[2, 2]))
    H0_err = H0_best * (math.log(10.0) / 5.0) * d_err

    tension_H0 = (H0_best - planck["H0"]) / math.hypot(H0_err, planck["H0_err"])
    diff_Om = (om_best - planck["Om"]) / math.hypot(om_err, planck["Om_err"])

    return {
        "n": n,
        "n_cal": int(np.sum(is_cal)),
        "n_unique_cid": len({r["CID"] for r in sub_rows}),
        "H0": round(H0_best, 3),
        "H0_err": round(H0_err, 3),
        "Om": round(om_best, 4),
        "Om_err": round(om_err, 4),
        "M": round(M_best, 4),
        "M_err": round(M_err, 4),
        "chi2": round(c2_best, 2),
        "dof": n - 3,
        "chi2_dof": round(c2_best / (n - 3), 4),
        "planck_H0_tension_sigma": round(tension_H0, 2),
        "planck_Om_diff_sigma": round(diff_Om, 2),
    }


def build_hubble_plot_data(rows: list[dict[str, Any]], baseline_M: float, baseline_H0: float, baseline_Om: float) -> dict[str, Any]:
    """Build compact binned Hubble diagram & residual data for lightweight SVG rendering."""
    # Log-spaced redshift bins for Hubble Flow (zHD > 0.01) + Cepheid calibrators
    edges = np.geomspace(0.01, 2.30, 25)
    hf_bins = []
    z_all = np.array([r["zHD"] for r in rows])
    zh_all = np.array([r["zHEL"] for r in rows])
    mb_all = np.array([r["m_b_corr"] for r in rows])
    err_all = np.array([r["m_b_corr_err_DIAG"] for r in rows])
    cal_all = np.array([r["IS_CALIBRATOR"] == 1 for r in rows])
    mu_obs_base = mb_all - baseline_M
    mu_mod_base = mu_theory(z_all, zh_all, baseline_H0, baseline_Om)

    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (~cal_all) & (z_all >= lo) & (z_all < hi)
        if not np.any(m):
            continue
        w = 1.0 / (err_all[m] ** 2)
        z_mean = float(np.sum(w * z_all[m]) / np.sum(w))
        mu_mean = float(np.sum(w * mu_obs_base[m]) / np.sum(w))
        res_mean = float(np.sum(w * (mu_obs_base[m] - mu_mod_base[m])) / np.sum(w))
        sem = float(math.sqrt(1.0 / np.sum(w)))
        hf_bins.append({
            "z": round(z_mean, 5),
            "mu": round(mu_mean, 4),
            "res": round(res_mean, 4),
            "err": round(sem, 4),
            "count": int(np.sum(m)),
        })

    cal_points = []
    for r in rows:
        if r["IS_CALIBRATOR"] == 1:
            cal_points.append({
                "cid": r["CID"],
                "z": round(r["zHD"], 5),
                "mu_sn": round(r["m_b_corr"] - baseline_M, 4),
                "mu_ceph": round(r["CEPH_DIST"], 4),
                "err": round(r["m_b_corr_err_DIAG"], 4),
            })

    # Curve grid for smooth theory curves in JS
    z_grid = np.geomspace(0.0012, 2.30, 70)
    return {
        "z_grid": [round(float(z), 6) for z in z_grid],
        "hf_bins": hf_bins,
        "cal_points": cal_points,
    }


def render_html(results: dict[str, Any], template_path: Path, out_html: Path) -> None:
    tpl = template_path.read_text(encoding="utf-8")
    payload = json.dumps(results, ensure_ascii=False, separators=(",", ":"))
    # Escape </script> defensively
    payload = payload.replace("</", "<\\/")
    html = tpl.replace("__EMBEDDED_RESULTS_JSON__", payload)
    out_html.parent.mkdir(parents=True, exist_ok=True)
    out_html.write_text(html, encoding="utf-8", newline="\n")


def run_pipeline(spec_path: Path, data_dir: Path, out_dir: Path, allow_download: bool = True) -> dict[str, Any]:
    spec = json.loads(spec_path.read_text(encoding="utf-8"))
    checksums = ensure_data(spec, data_dir, allow_download=allow_download)
    rows = load_table(data_dir / "Pantheon+SH0ES.dat")
    cov_sys = load_cov(data_dir / "Pantheon+SH0ES_STAT+SYS.cov")
    cov_stat = load_cov(data_dir / "Pantheon+SH0ES_STATONLY.cov")
    planck = spec["external_reference"]

    audit_results = []
    for st in spec["ai_to_human_audit_trail"]:
        fit = fit_case(rows, cov_sys, cov_stat, st["params"], planck)
        audit_results.append({**st, "fit": fit})

    sens_results = []
    for sc in spec["sensitivity_cases"]:
        fit = fit_case(rows, cov_sys, cov_stat, sc["params"], planck)
        sens_results.append({**sc, "fit": fit})

    base_fit = next(x["fit"] for x in sens_results if x["id"] == "baseline")
    for item in (*audit_results, *sens_results):
        f = item["fit"]
        f["delta_H0_vs_base"] = round(f["H0"] - base_fit["H0"], 3) if f["H0"] is not None else None
        f["delta_Om_vs_base"] = round(f["Om"] - base_fit["Om"], 4) if f["Om"] is not None else None

    plot_data = build_hubble_plot_data(rows, base_fit["M"], base_fit["H0"], base_fit["Om"])

    results = {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "spec": spec,
        "data_checksums_sha256": checksums,
        "total_light_curves": len(rows),
        "total_unique_sne": len({r["CID"] for r in rows}),
        "audit_trail": audit_results,
        "sensitivity": sens_results,
        "plot_data": plot_data,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "results.json").write_text(
        json.dumps(results, ensure_ascii=False, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    tpl_path = spec_path.parent / "template_lab.html"
    render_html(results, tpl_path, out_dir / "docs" / "index.html")
    return results


def main() -> None:
    here = Path(__file__).resolve().parent
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--spec", type=Path, default=here / "spec.json")
    p.add_argument("--data-dir", type=Path, default=here / "data")
    p.add_argument("--out-dir", type=Path, default=here)
    p.add_argument("--offline", action="store_true", help="Fail instead of downloading missing data files")
    args = p.parse_args()
    res = run_pipeline(args.spec, args.data_dir, args.out_dir, allow_download=not args.offline)
    base = next(x["fit"] for x in res["sensitivity"] if x["id"] == "baseline")
    print(f"[ok] Baseline: H0={base['H0']}±{base['H0_err']}, Om={base['Om']}±{base['Om_err']}, chi2/dof={base['chi2_dof']}")
    print(f"[ok] Wrote {args.out_dir / 'results.json'} and {args.out_dir / 'docs' / 'index.html'}")


if __name__ == "__main__":
    main()
