# GTHI Revision & Observational Constraints Errata (v2.1.1)

<!-- SCOPE-BOX-START -->
> **Scope & Limitations (v2.1.1 — Archival Errata & Null-Result Observational Note):**
> - **Claim tested:** Whether static Euclidean tired-light and legacy GTHI claims survive direct likelihood tests against SHA-256-verified SPARC (175 galaxies), Blondin et al. (2008) SN Ia aging, Pantheon+ (1,701 SNe Ia full STAT+SYS covariance), and DESI 2024 7-bin BAO data.
> - **Not proven:** A new cosmological model or journal-submission cosmology manuscript (this is strictly an archival errata & falsification note separated from benchmark/code artifacts).
> - **What would falsify it:** Primary observational data showing static tired-light fitting Pantheon+ full covariance and 7-bin DESI BAO without $>40\sigma$ / $>8\sigma$ $\Delta\chi^2$ rejection or SN Ia time dilation absent.
<!-- SCOPE-BOX-END -->

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25610757.svg)](https://doi.org/10.5281/zenodo.25610757)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

**Empirically Audited Archival Errata & Observational-Constraints Note**

- **Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: [0009-0009-7084-6523](https://orcid.org/0009-0009-7084-6523))
- **Version:** `v2.1.1` (December 24, 2026 — Lead Investigator Pass 2)
- **Zenodo Version DOI:** [10.5281/zenodo.25610757](https://doi.org/10.5281/zenodo.25610757)
- **Zenodo Concept DOI (all versions):** [10.5281/zenodo.25610757](https://doi.org/10.5281/zenodo.25610757)
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0)

## Scope & Status

This document is an **empirically audited archival errata and observational-constraints note** accompanying the earlier draft `#1 GTHI_Definitive_Synthesis.pdf`. It is **not** a submission-ready cosmology manuscript and is not intended for journal submission on its own. Rather, it documents direct, reproducible quantitative tests of static tired-light and legacy GTHI claims against primary public cosmological datasets, openly reporting falsifications and circularity failures.

## Direct Empirical Tests Executed (`run_gthi_empirical_tests.py`)

Every number in `gthi_empirical_test_results.json` is computed directly from SHA-256-verified primary public datasets in `gthi_benchmark_data/` using only Python stdlib + NumPy:

1. **SPARC (Lelli et al. 2016, AJ 152, 157):** 175 disk galaxies distance-method and circularity audit (97 of 175 distances rely on Hubble flow at `H_0 = 73 km/s/Mpc`, including all 35 galaxies beyond `47.74 Mpc`; no redshift or sky-coordinate columns exist in the MRT).
2. **Blondin et al. (2008, ApJ 682, 724) Table 3:** 35 SNe Ia spectroscopic aging-rate time-dilation test.
3. **Pantheon+ (Scolnic et al. 2022; Brout et al. 2022):** 1,701 SN Ia light curves Hubble-diagram fit comparing flat ΛCDM vs. static tired-light `d_L(z)` scalings, including the **full 1,701 × 1,701 STAT+SYS covariance** exact GLS `chi^2` with analytic marginalization over `M` via Cholesky decomposition.
4. **DESI 2024 III & VI (Adame et al. 2025):** Complete **7-bin (12-point) BAO likelihood** including the DESI-only Lyα forest bin at `z_eff = 2.330`, comparing flat ΛCDM vs. static tired-light geometry.

## Repository Contents

- `GTHI_Revision_Errata_v2.1.pdf` — Finalized archival errata PDF
- `GTHI_Revision_Errata_v2.1.md` — Finalized archival errata Markdown source
- `run_gthi_empirical_tests.py` — Deterministic empirical likelihood and audit script (stdlib + NumPy)
- `gthi_empirical_test_results.json` — Machine-readable test outputs and dataset SHA-256 hashes
- `gthi_observational_benchmarks.json` — Reference DESI 2024, Tolman, and COBE/FIRAS benchmarks
- `gthi_benchmark_data/` — Primary public data files (`Pantheon+SH0ES.dat`, `Pantheon+SH0ES_STAT+SYS.cov`, `SPARC_Lelli2016c.mrt`, `blondin2008_table3_aging_rates.json`, `PROVENANCE.md`)
- `checksums.sha256` — SHA-256 verification manifest

## Reproducibility

```bash
# Verify file integrity
sha256sum -c checksums.sha256

# Re-run all SPARC, Blondin, Pantheon+ (1701x1701 STAT+SYS), and DESI 2024 BAO tests
python3 run_gthi_empirical_tests.py
```

## Version History

- **v2.1.0 (2026-12-24):** Lead Investigator Pass 2 — adds full Pantheon+ 1,701 × 1,701 STAT+SYS covariance Cholesky GLS likelihood and complete 7-bin DESI 2024 BAO likelihood (including Lyα at `z_eff = 2.330`); archived on Zenodo (`10.5281/zenodo.25610757`).

## Citation

```bibtex
@misc{rasmussen2026gthierrata,
  author       = {Rasmussen, Jacob James},
  title        = {GTHI Revision \& Observational Constraints Errata (v2.1)},
  year         = {2026},
  month        = dec,
  version      = {2.1.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.25610757},
  url          = {https://doi.org/10.5281/zenodo.25610757}
}
```
