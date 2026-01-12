# Guardrailed Similarity and Directionality Diagnostic Suite for SN Ia Residuals

- This repository contains a single, self-contained analysis script used to evaluate ordered structure in guardrailed Type Ia supernova residuals.
- The code implements a compression-based similarity diagnostic and a suite of null-controlled guardrail tests.
- All outputs are diagnostic. No cosmological parameter fitting or inference is performed.

# Purpose

- Measure ordering structure in residuals using a compression-based complexity statistic K (bytes per sample).
- Compare observed ordering against z-stratified exchangeability nulls.
- Test robustness of the signal across admissible preprocessing guardrails.
- Project detected structure onto a linearized Fisher geometry to characterize direction only, not magnitude.

# What This Is

- A deterministic, reproducible diagnostic primitive for precision cosmology.
- A falsification-oriented guardrail suite.
- A fully auditable pipeline producing CSVs, plots, and a summary JSON from a single input CSV.

# What This Is Not

- Not a likelihood analysis.
- Not a Bayesian or frequentist parameter fit.
- Not a cosmological model comparison.
- Not evidence for new physics.

# Input Requirements

- A CSV file containing guardrailed SN Ia residuals.
- Minimum required columns (default names, configurable via CLI):
  - z : redshift
  - Delta_post : guardrailed distance residual
- Optional columns:
  - survey : survey label (for portability checks)
  - RA, DEC, CID : used only for deterministic ordering if present

# Outputs

- CSV artifacts
  - diagnostics.csv : per-SN diagnostics including delta-mu template
  - null_distribution.csv : null distribution of K values
  - guardrail_directionality_scan.csv : delta-K across guardrail grid
  - truncation_tracking.csv : delta-K versus z_max truncation
- Figures
  - plot_K_null_hist.png : null distribution of K with ordered value
  - plot_delta_mu_vs_z.png : similarity template delta-mu(z)
  - plot_bias_direction.png : unit bias direction in Fisher geometry
  - plot_truncation_tracking.png : |delta-K| versus truncation depth
- Summary
  - summary.json : inputs, hashes, configuration, metrics, test outcomes, and final status

# Reproducibility

- All randomness is explicitly seeded.
- No hidden state or environment dependence.
- Compression metric is fixed (zlib, bytes per sample).
- Null distributions are persisted to disk to allow figure regeneration without recomputation.
- Given the same input CSV and configuration, outputs are bitwise reproducible.

# Scientific Interpretation

- The primary observable is delta-K, the difference between ordered and null-average compression complexity.
- Significance reflects ordered structure relative to stratified exchangeability nulls.
- Fisher-direction results describe orientation only in parameter space and must not be interpreted as parameter estimates.
- All results are conditional on the tested guardrails and null constructions.

# Release Scope

- This README documents the public release of the exact code used to generate reported diagnostics and figures.
- No additional scripts, notebooks, or private utilities are required.
- The release is intended for replication, scrutiny, and adversarial testing.

# Usage

- Minimal invocation:
  - paython similarity_guardrail_full_suite.py --input similarity-complexity-scaling-law/guardrailed_residuals.csv --outdir out/
- Column names, seeds, and configuration parameters are configurable via CLI flags or an optional JSON config file.

# Limitations

- Compression-based complexity is encoding-dependent by design.
- Directionality is diagnostic, not inferential.
- Statistical thresholds are pre-registered but conventional.
- Passing all guardrails does not imply a physical interpretation.

# Citation Guidance

- Cite this code as a diagnostic suite, not as a cosmological inference pipeline.
- Any scientific claims must remain consistent with its diagnostic-only scope.

# Ethical and Scientific Use

- This release is intended to enable independent replication and falsification.
- Over-interpretation of diagnostic outputs is explicitly discouraged.
- Failure under independent testing should be treated as falsification of associated claims.

# Data, Code, and Citation

- This analysis suite and all associated artifacts are released for public use under the MIT License.
- Users are free to use, modify, redistribute, and adapt the code, provided that the original copyright notice and license are retained.

# Persistent Identifier

- A permanent, citable record of this release is available via Zenodo:
  - https://doi.org/10.5281/zenodo.18216590

# How to Cite

- When referencing this diagnostic suite in academic or technical work, please cite the Zenodo record above.
- Suggested citation form:

  - Shepheard, K. (2026).
    Guardrailed Similarity and Directionality Diagnostics for Type Ia Supernova Residuals.
    Zenodo. https://doi.org/10.5281/zenodo.18216590

- If the accompanying paper or medium article is cited separately, please cite it independently according to the venue’s guidelines.

# Scope of Citation

- Citations to this release should reflect its role as a diagnostic and falsification-oriented tool.
- The code does not perform cosmological parameter inference and should not be cited as such.

# License Notes

- Licensed under the MIT License.
- No warranty is provided; the software is supplied “as is”.
- The authors assume no liability for downstream interpretation or use.

# Reproducibility and Integrity

- All released artifacts are deterministic given the documented inputs and configuration.
- The Zenodo DOI anchors the exact version used for public release and review.
- Future updates, if any, will be versioned separately and must be cited independently.