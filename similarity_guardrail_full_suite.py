#!/usr/bin/env python3
"""
Unified guardrailed similarity + directionality suite for SN Ia residuals.

Observable
----------
Compression-based ordering complexity K and ΔK relative to stratified nulls,
plus diagnostic Fisher-direction projection of a similarity template Δμ(z).

Null hypothesis
---------------
Residual ordering is exchangeable within z-stratified bins; ΔK should vanish
up to noise under admissible preprocessing guardrails.

Interpretation
--------------
This is a diagnostic instrument, not a cosmological fit. Directionality is
reported as orientation only. No parameter magnitudes are inferred.
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# Utilities
# ============================================================

def sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            h.update(chunk)
    return h.hexdigest()


def require_columns(df: pd.DataFrame, cols: List[str]) -> None:
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")


def quantize(x: np.ndarray, q: int) -> np.ndarray:
    return np.round(x.astype(np.float64, copy=False), q)


# ============================================================
# Compression metric
# ============================================================

def compression_K(stream: np.ndarray) -> float:
    payload = stream.astype(np.float64, copy=False).tobytes()
    comp = zlib.compress(payload, level=6)
    return float(len(comp)) / float(len(stream))


# ============================================================
# Stratified permutation
# ============================================================

def make_strata(z: np.ndarray, bins: int) -> np.ndarray:
    edges = np.quantile(z, np.linspace(0, 1, bins + 1))
    edges = np.unique(edges)
    if len(edges) < 3:
        edges = np.linspace(z.min(), z.max(), bins + 1)
    return np.digitize(z, edges[1:-1], right=True)


def stratified_perm(
    z: np.ndarray, strata_bins: int, rng: np.random.Generator
) -> np.ndarray:
    strata = make_strata(z, strata_bins)
    out = np.arange(len(z))
    for s in np.unique(strata):
        m = strata == s
        idx = np.flatnonzero(m)
        if idx.size > 1:
            out[idx] = rng.permutation(idx)
    return out


# ============================================================
# ΔK kernel (shared by everything)
# ============================================================

def delta_K(
    resid: np.ndarray,
    z: np.ndarray,
    q: int,
    strata_bins: int,
    include_z: bool,
    n_null: int,
    seed: int,
) -> Tuple[float, float, np.ndarray]:

    rng = np.random.default_rng(seed)

    x = quantize(resid, q)
    if include_z:
        x = np.column_stack([x, quantize(z, q)]).ravel()

    K_obs = compression_K(x)

    Ks: List[float] = []
    for _ in range(n_null):
        p = stratified_perm(z, strata_bins, rng)
        xp = quantize(resid[p], q)
        if include_z:
            xp = np.column_stack([xp, quantize(z, q)]).ravel()
        Ks.append(compression_K(xp))

    Ks_arr = np.asarray(Ks, dtype=float)
    return K_obs - Ks_arr.mean(), Ks_arr.std(ddof=1), Ks_arr


# ============================================================
# Δμ(z) similarity template
# ============================================================

def build_delta_mu(
    z: np.ndarray,
    resid: np.ndarray,
    strata_bins: int,
    bins_z: int,
    n_null: int,
    seed: int,
) -> np.ndarray:

    rng = np.random.default_rng(seed)

    edges = np.quantile(z, np.linspace(0, 1, bins_z + 1))
    edges = np.unique(edges)
    if len(edges) < 3:
        edges = np.linspace(z.min(), z.max(), bins_z + 1)

    bin_id = np.digitize(z, edges[1:-1], right=True)
    n_bins = bin_id.max() + 1

    ord_mean = np.zeros(n_bins)
    cnt = np.zeros(n_bins)
    np.add.at(ord_mean, bin_id, resid)
    np.add.at(cnt, bin_id, 1)
    ord_mean /= np.maximum(cnt, 1)

    null_mean = np.zeros(n_bins)
    for _ in range(n_null):
        p = stratified_perm(z, strata_bins, rng)
        tmp = np.zeros(n_bins)
        c = np.zeros(n_bins)
        np.add.at(tmp, bin_id, resid[p])
        np.add.at(c, bin_id, 1)
        null_mean += tmp / np.maximum(c, 1)

    null_mean /= n_null
    delta_mu_bin = ord_mean - null_mean
    return delta_mu_bin[bin_id]


# ============================================================
# Fisher direction (orientation only)
# ============================================================

def fisher_direction(z: np.ndarray, delta_mu: np.ndarray) -> np.ndarray:
    # basis: [1, log(1+z), z/(1+z)]
    X = np.column_stack([
        np.ones_like(z),
        np.log1p(z),
        z / (1.0 + z),
    ])
    g = X.T @ delta_mu
    norm = np.linalg.norm(g)
    return g / norm if norm > 0 else g


# ============================================================
# Main
# ============================================================

def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--n-null", type=int, default=400)
    ap.add_argument("--col-z", default="z")
    ap.add_argument("--col-resid", default="Delta_post")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.input)
    require_columns(df, [args.col_z, args.col_resid])

    z = df[args.col_z].to_numpy(dtype=float)
    resid = df[args.col_resid].to_numpy(dtype=float)

    # --------------------------------------------------------
    # Base ΔK
    # --------------------------------------------------------

    dK, sd, K_null = delta_K(
        resid, z, q=3, strata_bins=12,
        include_z=True, n_null=args.n_null, seed=args.seed
    )
    z_score = dK / sd if sd > 0 else 0.0

    pd.DataFrame({"K_null": K_null}).to_csv(
        outdir / "null_distribution.csv", index=False
    )

    # --------------------------------------------------------
    # Δμ template + direction
    # --------------------------------------------------------

    delta_mu = build_delta_mu(
        z, resid, strata_bins=12, bins_z=30,
        n_null=args.n_null, seed=args.seed
    )
    direction = fisher_direction(z, delta_mu)

    pd.DataFrame({
        "z": z,
        "resid": resid,
        "delta_mu": delta_mu,
    }).to_csv(outdir / "diagnostics.csv", index=False)

    # --------------------------------------------------------
    # Guardrail scan
    # --------------------------------------------------------

    rows: List[Dict[str, float]] = []
    for q in [2, 3, 4]:
        for sb in [6, 12, 18]:
            for incz in [False, True]:
                dk, sdg, _ = delta_K(
                    resid, z, q, sb, incz, args.n_null, args.seed
                )
                rows.append({
                    "quantize": q,
                    "strata_bins": sb,
                    "include_z": incz,
                    "delta_K": dk,
                    "z_score": dk / sdg if sdg > 0 else 0.0,
                })

    scan_df = pd.DataFrame(rows)
    scan_df.to_csv(outdir / "guardrail_directionality_scan.csv", index=False)

    # --------------------------------------------------------
    # Plots
    # --------------------------------------------------------

    plt.figure()
    plt.hist(K_null, bins=40)
    plt.axvline(K_null.mean() + dK)
    plt.title("Null distribution of K")
    plt.savefig(outdir / "plot_K_null_hist.png", dpi=160)
    plt.close()

    plt.figure()
    plt.scatter(z, delta_mu, s=6)
    plt.xlabel("z")
    plt.ylabel("Δμ(z)")
    plt.savefig(outdir / "plot_delta_mu_vs_z.png", dpi=160)
    plt.close()

    plt.figure()
    plt.bar(["const", "log(1+z)", "z/(1+z)"], direction)
    plt.ylabel("unit component")
    plt.title("Bias direction")
    plt.savefig(outdir / "plot_bias_direction.png", dpi=160)
    plt.close()

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    summary = {
        "input_sha256": sha256_path(Path(args.input)),
        "base_metrics": {
            "delta_K": dK,
            "z_score": z_score,
        },
        "direction": direction.tolist(),
        "paths": {
            "outdir": str(outdir),
        },
    }

    with open(outdir / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print("Wrote all artifacts to:", outdir)


if __name__ == "__main__":
    main()