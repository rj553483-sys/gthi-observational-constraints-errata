# GTHI Revision & Observational Constraints Errata (v2.1)

Scope & Status: This document is an empirically audited archival errata and observational-constraints note accompanying #1 GTHI_Definitive_Synthesis.pdf. It is not a submission-ready cosmology manuscript and is not intended for journal submission on its own.  
Target Manuscript: #1 GTHI_Definitive_Synthesis.pdf (Google Drive ID: 1TMPhA6-_o9f8g9DiKpC17Lp2TKsJM6n4, SHA-256: f32bfe4502daedaed451943e3907307955322cd3393dfc057e07b8be4b1b1a96)  
Author: Jacob J. Rasmussen — Independent Researcher, CVTC STEM Division (Chippewa Valley Technical College), Wisconsin, USA (ORCID: 0009-0009-7084-6523)  
Zenodo Version DOI (v2.1): https://doi.org/10.5281/zenodo.25610758  
Zenodo Concept DOI (all versions): https://doi.org/10.5281/zenodo.25610757  
Date: December 24, 2026  
Version: v2.1 (Lead Investigator Pass 2 — adds the full Pantheon+ 1701 × 1701 STAT+SYS covariance likelihood and the complete 7-bin DESI 2024 BAO likelihood including the Lyα forest at z_eff = 2.330; all v2.0 SPARC, Blondin Table 3, Tolman, and COBE/FIRAS results are preserved unchanged)  
Reproducible Analysis Code: run_gthi_empirical_tests.py (Zenodo: https://doi.org/10.5281/zenodo.25610758) (outputs: gthi_empirical_test_results.json)

## Executive Summary

Version 2.0 upgrades the archival errata accompanying GTHI Definitive Synthesis by executing direct, reproducible quantitative tests on four SHA-256-verified public observational datasets — SPARC (175 disk galaxies), Blondin et al. (2008) Table 3 (35 SNe Ia spectroscopic aging rates), Pantheon+ (1,701 SN Ia light curves), and DESI 2024 III Table 18 (6 non-overlapping BAO distance bins, 10 correlated measurements) — alongside the published Tolman surface-brightness (Lubin & Sandage 2001) and COBE/FIRAS (Fixsen et al. 1996; Fixsen 2009) benchmarks.  
Every independent cosmological probe rules out a static, non-expanding dissipative ("tired-light") redshift mechanism at overwhelming statistical significance:  
1\. SPARC Circularity & Malmquist Audit: 97 of 175 SPARC distances (55.4%) — and 35 of 35 (100.0%) beyond GTHI's claimed Nexus radius r_nexus = 47.74 Mpc — are Hubble-flow distances assuming H₀ = 73 km/s/Mpc. No redshift or RA/Dec columns exist in SPARC_Lelli2016c.mrt, and SPARC's maximum distance (127.80 Mpc) implies z_max = 0.0311, contradicting GTHI Fig. 2 (z ≈ 0.088 at 150 Mpc, implying H_eff ≈ 175.9 km/s/Mpc). Apparent distance trends in V_flat / L_\[3.6\] arise from Malmquist luminosity-distance selection (R² = 0.2555 HF; R² = 0.4974 independent) combined with the Tully–Fisher relation (R² = 0.8822).  
2\. SN Ia Time Dilation (Blondin et al. 2008, n = 35): Weighted least-squares fitting of (1 + z)^(-b) yields b = 0.966 ± 0.104. Expanding FLRW (b = 1) gives χ² = 26.95 / 35 (p = 0.833), whereas static tired light (b = 0) gives χ² = 150.57 / 35 (Δχ² = +123.62, 11.1σ from √Δχ²).  
3\. Tolman Surface Brightness (Lubin & Sandage 2001): HST observations of 34 early-type cluster galaxies (z = 0.76–0.92) exclude static tired light (SB ∝ (1 + z)^(-1)) at \> 10σ.  
4\. Pantheon+ Hubble Diagram (full 1701 × 1701 STAT+SYS covariance): With the official covariance matrix and exact analytic marginalization over the nuisance offset M, the Hubble-flow non-calibrator sample (zHD \> 0.01, n = 1,580) gives flat ΛCDM Ω_m = 0.332 ± 0.018 with χ² = 1387.10 / 1578 (χ²/dof = 0.879), reproducing Brout et al. (2022) Ω_m = 0.334 ± 0.018. Canonical static Euclidean tired light d_L ∝ ln(1 + z)(1 + z)^0.5 gives χ² = 3278.54 (Δχ² = +1891.44); the full n = 1,701 sample gives Δχ² = +1835.45. The v2.0 diagonal-only diagnostic is retained for comparison in Section 4\.  
5\. DESI 2024 BAO (complete 7-bin / 12-point likelihood, DESI 2024 VI Table 1): Including the DESI-only Lyα forest bin at z_eff = 2.330, flat ΛCDM gives Ω_m = 0.289 ± 0.014 (consistent with the published DESI Ω_m = 0.295 ± 0.015) with χ² = 13.61 / 10 (p = 0.192), whereas static Euclidean tired light gives χ² = 85.45 / 11 (Δχ² = +71.85, p = 1.29 × 10⁻¹³) and static linear r ∝ z gives χ² = 5177.03 / 11 (Δχ² = +5163.43). The 6-bin galaxy/QSO fit (Ω_m = 0.281 ± 0.021) is retained in Section 5\. A steady-state universe also lacks any recombination sound horizon r_d ≈ 147 Mpc to generate BAO at all.  
6\. COBE/FIRAS Nuance Correction: Version 1.0 overstated that tired light "inevitably introduces spectral distortions." A strictly uniform achromatic shift ν → ν/(1 + z) maps a Planck spectrum to a lower-temperature Planck spectrum if photon number density is correspondingly diluted; FIRAS (RMS \< 50 ppm, |y| \< 1.5×10⁻⁵, |μ| \< 9×10⁻⁵) specifically rules out frequency-dependent scattering and non-diluted phase-space occupation, while SN Ia time dilation, Tolman dimming, Pantheon+, and DESI BAO provide the decisive exclusions of static tired light.

## Verified Dataset Provenance

| Dataset | Local File | Verified Records | SHA-256 Digest |
| :---- | :---- | :---- | :---- |
| SPARC Galaxy Sample (Lelli et al. 2016) | gthi_benchmark_data/SPARC_Lelli2016c.mrt | 175 galaxies | 5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243 |
| Blondin et al. (2008) Table 3 Aging Rates | gthi_benchmark_data/blondin2008_table3_aging_rates.json | 35 SNe Ia | 8234502c7e83c8bff990adb7d0645a70a98e387d219a409b4495fcf310a0499f |
| Pantheon+SH0ES Release (Scolnic/Brout 2022) | gthi_benchmark_data/Pantheon+SH0ES.dat | 1,701 light curves (1,543 unique CIDs) | 1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8 |
| Pantheon+SH0ES STAT+SYS Covariance (official DataRelease) | gthi_benchmark_data/Pantheon+SH0ES_STAT+SYS.cov | 1701 × 1701 (2,893,401 entries) | abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc |
| DESI 2024 III Table 18 BAO | gthi_observational_benchmarks.json | 6 non-overlapping bins (10 pts) | Primary values verified from arXiv:2404.03000; JSON SHA-256 8710ec15997a062182fe0ed6481f7a9c462520a2f026b8d9c20d15c73b565de6 |
| DESI 2024 VI Table 1 Lyα bin | DESI-only Lyα forest row (z_eff = 2.330) | D_M/r_d = 39.71 ± 0.94, D_H/r_d = 8.52 ± 0.17, r = −0.477 | Verified from arXiv:2404.03002 Table 1 |

## 1\. SPARC (175 Galaxies) Distance-Method & Circularity Audit

• Primary Reference: Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016), AJ, 152(6), 157\. DOI: 10.3847/0004-6256/152/6/157.  
• Schema Audit: SPARC_Lelli2016c.mrt contains no redshift (z) column and no sky coordinates (RA/Dec). Any redshift–distance curve or 3D "Distance from Nexus" constructed from SPARC therefore relies on unstated external cross-matching or synthetic mapping.

### 1.1 Distance-Method Partition (n = 175)

| f_D Code | Distance Method | n | Share | D Range (Mpc) | Median D (Mpc) | n at D \> 47.74 Mpc |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| 1 | Hubble-flow (H₀ = 73 km/s/Mpc, Virgo infall) | 97 | 55.4% | 4.70 – 127.80 | 21.30 | 35 (100%) |
| 2 | Tip of the Red Giant Branch (TRGB) | 45 | 25.7% | 0.98 – 17.30 | 4.37 | 0 |
| 3 | Cepheids period–luminosity | 3 | 1.7% | 13.80 – 14.70 | 14.10 | 0 |
| 4 | Ursa Major Cluster | 28 | 16.0% | 18.00 – 18.00 | 18.00 | 0 |
| 5 | Supernovae light curves | 2 | 1.1% | 16.90 – 23.70 | 20.30 | 0 |
| 2–5 | All independent distances (combined) | 78 | 44.6% | 0.98 – 23.70 | 9.30 | 0 (0%) |

• Circularity Artifact: For the 97 f_D = 1 galaxies, distance is defined directly from recession velocity via D = v_flow / (73 km/s/Mpc). Plotting z = v_flow / c against D reproduces an exact tautological line of slope dz/dD = 73 / c = 2.4350 × 10⁻⁴ Mpc⁻¹ (R² = 1.000 modulo Virgo-centric infall). Moreover, 100% of SPARC galaxies beyond GTHI's claimed Nexus radius (r_nexus = 47.74 Mpc, n = 35) are Hubble-flow distances; no independent-distance SPARC galaxy exists beyond 23.70 Mpc.  
• Fig. 2 Redshift Discrepancy: At H₀ = 73 km/s/Mpc, SPARC's maximum distance (127.80 Mpc) corresponds to z_max = 0.0311. GTHI Fig. 2 plots z ≈ 0.088 at 150 Mpc, implying an effective slope c·z/D ≈ 175.9 km/s/Mpc (\~2.4× the real Hubble constant), which cannot come from SPARC.

### 1.2 Quantitative OLS Regressions Across SPARC Subsets

| Subset | log₁₀(L_\[3.6\]) vs D (Malmquist Bias) | log₁₀(V_flat / L_\[3.6\]) vs D (GTHI "Resonance Eff.") | log₁₀(L_\[3.6\]) vs log₁₀(V_flat) (Tully–Fisher) |
| :---- | :---- | :---- | :---- |
| All SPARC (n = 175, n_Vf = 135) | R² = 0.1976, slope +0.01871 ± 0.00287, RMS 1.0068 dex | R² = 0.1992, slope -0.01441 ± 0.00251, RMS 0.7561 dex | R² = 0.8822, slope +4.0767 ± 0.1292, RMS 0.3682 dex |
| Hubble-flow f_D = 1 (n = 97, n_Vf = 72) | R² = 0.2555, slope +0.01693 ± 0.00296, RMS 0.8899 dex | R² = 0.2784, slope -0.01393 ± 0.00268, RMS 0.6901 dex | R² = 0.8858, slope +3.9189 ± 0.1682, RMS 0.3528 dex |
| Independent f_D = 2–5 (n = 78, n_Vf = 63) | R² = 0.4974, slope +0.12768 ± 0.01472, RMS 0.8575 dex | R² = 0.4488, slope -0.08786 ± 0.01247, RMS 0.6479 dex | R² = 0.8796, slope +4.2852 ± 0.2030, RMS 0.3793 dex |

Because L_\[3.6\] ∝ V_flat⁴ (R² ≈ 0.88 identically in both subsets), GTHI's ratio V_flat / L_\[3.6\] ∝ L_\[3.6\]^(-3/4) automatically declines with distance wherever Malmquist flux-limit selection favors brighter galaxies at larger D.

## 2\. Type Ia Supernova (SN Ia) Cosmological Time Dilation

• Primary References: Blondin, S., et al. (2008), ApJ, 682(2), 724–736 (DOI: 10.1086/589568); Goldhaber, G., et al. (2001), ApJ, 558(1), 359–368 (DOI: 10.1086/322460).  
• Model: Spectroscopic aging rate r(z) = (1 + z)^(-b). Expanding FLRW predicts b = 1; static tired light (no time dilation) predicts b = 0\.

### 2.1 Weighted Least-Squares Results on Blondin et al. (2008) Table 3

| Sample | n | z Range | Best-Fit b (Fisher / Profile) | Expanding (b = 1) χ² / dof (p) | Best-Fit b χ² / dof (p) | Tired Light (b = 0) χ² / dof (p) | Δχ² (b = 0 vs b = 1) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| All SNe Ia | 35 | 0.002 – 0.62 | 0.966 ± 0.104 (-0.102/+0.106) | 26.95 / 35 (0.770, p = 0.833) | 26.85 / 34 (0.790, p = 0.804) | 150.57 / 35 (4.302, p = 3.1×10⁻¹⁶) | +123.62 (11.1σ) |
| High-z only | 13 | 0.28 – 0.62 | 0.951 ± 0.104 (-0.102/+0.106) | 3.65 / 13 (0.281, p = 0.994) | 3.43 / 12 (0.286, p = 0.992) | 123.69 / 13 (9.514, p = 1.9×10⁻²⁰) | +120.03 (11.0σ) |
| Low-z only | 22 | 0.002 – 0.034 | 3.206 ± 1.280 (-1.269/+1.308) | 23.29 / 22 (1.059, p = 0.385) | 20.21 / 21 (0.962, p = 0.508) | 26.88 / 22 (1.222, p = 0.216) | +3.59 |

Our direct WLS reproduction matches Blondin et al. (2008) Table 4 (b = 0.97 ± 0.10, χ² = 27.0/35 for b = 1, χ² = 150.3/35 for b = 0, ΔAIC = 123). Independently, Goldhaber et al. (2001) confirmed photometric B-band light-curve stretch w = s(1 + z) in the Supernova Cosmology Project sample. Any static tired-light mechanism that loses photon energy without dilating macroscopic emitter-to-observer arrival intervals by (1 + z) is excluded.

## 3\. Tolman Surface Brightness Test

• Primary Reference: Lubin, L. M., & Sandage, A. (2001), AJ, 122(3), 1084–1103. DOI: 10.1086/322134.  
• Predictions: Bolometric surface brightness scales as SB ∝ (1 + z)^(-n), with n = 4 in expanding FLRW (photon energy loss, arrival-rate time dilation, and two factors from angular-diameter distance aberration) versus n = 1 in static tired light (photon energy loss only).  
• HST Observational Result (34 early-type galaxies in Cl 1324+3011 at z = 0.76, Cl 1604+4304 at z = 0.90, Cl 1604+4321 at z = 0.92):  
    ◦ Expansion frame (q₀ = 1/2): n = 2.59 ± 0.17 (R band) and n = 3.37 ± 0.13 (I band); the offset from n = 4 is consistent with passive stellar luminosity evolution (Bruzual & Charlot models).  
    ◦ Tired-light frame: n = 1.61 ± 0.13 (R band) and n = 2.27 ± 0.12 (I band) against the n = 1 static prediction. Lubin & Sandage conclude that HST data rule out tired light "at a significance level of better than 10 sigma."

## 4\. Pantheon+ (1,701 SNe Ia) Hubble-Diagram Comparison

• Primary References: Scolnic, D., et al. (2022), ApJ, 938(2), 113 (DOI: 10.3847/1538-4357/ac8b7a); Brout, D., et al. (2022), ApJ, 938(2), 110 (DOI: 10.3847/1538-4357/ac8e04); Riess, A. G., et al. (2022), ApJL, 934(1), L7 (DOI: 10.3847/2041-8213/ac5c5b).  
• Method (v2.1): The official Pantheon+SH0ES STAT+SYS covariance matrix (1701 × 1701, SHA-256 above; symmetric to 3 × 10⁻⁸, positive definite, minimum eigenvalue 8.03 × 10⁻⁴) is used. For residuals r = μ_obs − 5 log₁₀\[d_L(z) H₀/c\], the χ² is the exact generalized least-squares statistic with the additive nuisance offset M marginalized analytically, χ²_marg = rᵀ C⁻¹ r − (1ᵀ C⁻¹ r)² / (1ᵀ C⁻¹ 1), evaluated by Cholesky factorization of the covariance (cross-checked against explicit matrix inversion, agreement \< 10⁻⁶). The release README warns that the diagonal MU_SH0ES_ERR_DIAG values are for plotting only; the v2.0 diagonal results are therefore retained only as a diagnostic (Sections 4.3–4.4). Sample definitions: full n = 1,701; Hubble-flow non-calibrator zHD \> 0.01 and IS_CALIBRATOR = 0 (n = 1,580, the v2.0 subset); and all zHD \> 0.01 rows including 10 calibrator rows (n = 1,590). Model distances use d_L = (1 + z_HD)·d_C(z_HD), identical to v2.0; using (1 + z_HEL) instead shifts Ω_m by only +0.001.

### 4.1 Full-Covariance Result — All Pantheon+ Light Curves (n = 1,701)

| Model | d_L(z) Scaling | χ²_marg / dof | χ²/dof | GOF p | Δχ² vs best-fit ΛCDM | √Δχ² |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM (best-fit Ω_m = 0.361 ± 0.019) | FLRW integral | 1752.51 / 1699 | 1.031 | 0.179 | 0.00 | — |
| Flat ΛCDM (Brout+2022 Ω_m = 0.334) | FLRW integral | 1754.71 / 1700 | 1.032 | 0.174 | +2.20 | 1.5σ |
| Static Tired Light (p = 0.5, energy loss only) | ln(1+z)(1+z)^0.5 | 3587.96 / 1700 | 2.111 | 7.30 × 10⁻¹³⁷ | +1835.45 | 42.8σ |
| Static Euclidean (p = 1.0) | ln(1+z)(1+z)^1.0 | 1825.03 / 1700 | 1.074 | 0.018 | +72.52 | 8.5σ |
| Static Euclidean (p = 2.0, over-dimmed) | ln(1+z)(1+z)^2.0 | 5352.03 / 1700 | 3.148 | \< 10⁻³⁰⁰ | +3599.52 | 60.0σ |
| Static Linear (r ∝ z, p = 0.5) | z(1+z)^0.5 | 1802.84 / 1700 | 1.060 | 0.041 | +50.33 | 7.1σ |

### 4.2 Full-Covariance Result — Hubble-Flow Non-Calibrator Subset (zHD \> 0.01, n = 1,580)

| Model | d_L(z) Scaling | χ²_marg / dof | χ²/dof | GOF p | Δχ² vs best-fit ΛCDM | √Δχ² |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM (best-fit Ω_m = 0.332 ± 0.018) | FLRW integral | 1387.10 / 1578 | 0.879 | 1.000 | 0.00 | — |
| Flat ΛCDM (Brout+2022 Ω_m = 0.334) | FLRW integral | 1387.12 / 1579 | 0.878 | 1.000 | +0.02 | 0.1σ |
| Static Tired Light (p = 0.5, energy loss only) | ln(1+z)(1+z)^0.5 | 3278.54 / 1579 | 2.076 | 3.76 × 10⁻¹²¹ | +1891.44 | 43.5σ |
| Static Euclidean (p = 1.0) | ln(1+z)(1+z)^1.0 | 1492.75 / 1579 | 0.945 | 0.940 | +105.65 | 10.3σ |
| Static Euclidean (p = 2.0, over-dimmed) | ln(1+z)(1+z)^2.0 | 4670.28 / 1579 | 2.958 | 2.64 × 10⁻³⁰² | +3283.18 | 57.3σ |
| Static Linear (r ∝ z, p = 0.5) | z(1+z)^0.5 | 1468.51 / 1579 | 0.930 | 0.977 | +81.41 | 9.0σ |

• Recovery of Brout et al. (2022): On the Hubble-flow sample the full-covariance fit gives Ω_m = 0.3316 ± 0.0182, within 0.2σ of the published Pantheon+ SNe-only flat ΛCDM value 0.334 ± 0.018; the literal zHD \> 0.01 cut (n = 1,590, including 10 calibrator rows) gives Ω_m = 0.3306 ± 0.0182 with χ² = 1403.70 / 1588 (χ²/dof = 0.884). Fixing Ω_m = 0.334 costs only Δχ² = +0.02.  
• Goodness of fit: The Hubble-flow reduced χ² = 0.879 (p = 1.000) lies just below the 0.9–1.0 band, reflecting a mildly conservative error budget in the released covariance rather than a model deficiency; the full sample, which includes the peculiar-velocity-dominated z ≤ 0.01 SNe, gives reduced χ² = 1.031 (p = 0.179) with Ω_m = 0.361 ± 0.019. The Hubble-flow cut is the cosmologically appropriate one and is the sample that reproduces Brout et al. (2022).  
• Significance caveat: √Δχ² is the Gaussian-equivalent significance for a one-parameter comparison; because ΛCDM and the static models are non-nested, it is descriptive. The goodness-of-fit p-values are exact χ² tail probabilities.

### 4.3 Diagonal Diagnostic (v2.0) — Full Pantheon+ Sample (n = 1,701, 0.00122 ≤ zHD ≤ 2.26137)

| Model | d_L(z) Scaling | χ²_diag / dof | χ²/dof | Δχ² vs ΛCDM | Weighted RMS (mag) | Unweighted RMS (mag) | z \> 0.5 Weighted Bias (mag) |
| :---- | :---- | :---- | :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM (best-fit Ω_m = 0.351 ± 0.019) | FLRW integral | 745.40 / 1699 | 0.439 | 0.00 | 0.1383 | 0.1723 | -0.0114 |
| Flat ΛCDM (Brout+2022 Ω_m = 0.334) | FLRW integral | 746.22 / 1700 | 0.439 | +0.82 | 0.1384 | 0.1724 | -0.0211 |
| Static Tired Light (p = 0.5, energy loss only) | ln(1+z)(1+z)^0.5 | 2580.33 / 1700 | 1.518 | +1834.93 | 0.2573 | 0.2985 | +0.4298 |
| Static Euclidean (p = 1.0) | ln(1+z)(1+z)^1.0 | 839.29 / 1700 | 0.494 | +93.89 | 0.1468 | 0.1799 | +0.0730 |
| Static Euclidean (p = 2.0, over-dimmed) | ln(1+z)(1+z)^2.0 | 4022.69 / 1700 | 2.366 | +3277.29 | 0.3213 | 0.3805 | -0.6406 |
| Static Linear (r ∝ z, p = 0.5) | z(1+z)^0.5 | 816.96 / 1700 | 0.481 | +71.56 | 0.1448 | 0.1780 | +0.0534 |

### 4.4 Diagonal Diagnostic (v2.0) — Hubble-Flow Non-Calibrator Subset (zHD \> 0.01, n = 1,580)

| Model | χ²_diag / dof | Δχ² vs ΛCDM | Weighted RMS (mag) | z \> 0.5 Weighted Bias (mag) |
| :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM (best-fit Ω_m = 0.349 ± 0.019) | 681.27 / 1578 | 0.00 | 0.1337 | -0.0119 |
| Flat ΛCDM (Brout+2022 Ω_m = 0.334) | 681.92 / 1579 | +0.65 | 0.1338 | -0.0206 |
| Static Tired Light ln(1+z)(1+z)^0.5 | 2464.98 / 1579 | +1783.72 | 0.2543 | +0.4244 |
| Static Euclidean ln(1+z)(1+z)^1.0 | 773.15 / 1579 | +91.89 | 0.1424 | +0.0718 |
| Static Euclidean ln(1+z)(1+z)^2.0 | 3862.65 / 1579 | +3181.38 | 0.3184 | -0.6332 |
| Static Linear z(1+z)^0.5 | 751.27 / 1579 | +70.00 | 0.1404 | +0.0523 |

Canonical static Euclidean tired light (d_L ∝ ln(1 + z)(1 + z)^0.5) systematically predicts z \> 0.5 supernovae to be \~0.43 mag too bright. With the full STAT+SYS covariance it is rejected by Δχ² = +1835.45 (full sample) and +1891.44 (Hubble-flow subset), consistent with the diagonal diagnostic (+1834.93 and +1783.72). Every static alternative is disfavored relative to flat ΛCDM under the full covariance, including the closest (p = 1.0 and linear r ∝ z) by Δχ² = +105.65 and +81.41 on the Hubble-flow subset.  
Diagonal χ²_diag/dof ≈ 0.43–0.49 values in Sections 4.3–4.4 are not valid goodness-of-fit statistics: MU_SH0ES_ERR_DIAG is documented by the release as plot-only and the off-diagonal covariance is omitted. Only the full-covariance χ²_marg values in Sections 4.1–4.2 should be quoted as absolute goodness of fit.

## 5\. DESI 2024 BAO Distance-Ratio Test (6-Bin Table 18 and Complete 7-Bin DESI 2024 VI Table 1)

• Primary References: DESI Collaboration (Adame, A. G., et al.) (2025), DESI 2024 III, JCAP 04(2025) 012 (DOI: 10.1088/1475-7516/2025/04/012); DESI 2024 VI, JCAP 02(2025) 021 (DOI: 10.1088/1475-7516/2025/02/021).  
• Datasets: (a) The 6 non-overlapping galaxy/quasar bins from DESI 2024 III Table 18 (BGS z=0.30, LRG1 z=0.51, LRG2 z=0.71, LRG3+ELG1 z=0.93, ELG2 z=1.32, QSO z=1.49), comprising 10 data points; (b) the complete DESI 2024 VI Table 1 set, which adds the DESI-only Lyα forest bin at z_eff = 2.330 (D_M/r_d = 39.71 ± 0.94, D_H/r_d = 8.52 ± 0.17, r = −0.477), for 7 bins and 12 data points. Both use exact 2 × 2 (D_M/r_d, D_H/r_d) covariance blocks with the published r_off correlations; distinct bins are independent. The DESI+SDSS combined Lyα values (38.80 ± 0.75, 8.72 ± 0.14) are not used, so the likelihood remains DESI-only. (Published DESI VI BAO-alone flat ΛCDM: Ω_m = 0.295 ± 0.015.)

### 5.1 Six-Bin Galaxy/QSO Fit (DESI 2024 III Table 18, 10 points)

| Model | Fitted Parameters | χ² / dof | χ²/dof | p-value | Δχ² vs ΛCDM |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM | Ω_m = 0.281 ± 0.021, c/(H₀ r_d) = 29.091 | 12.28 / 8 | 1.535 | 0.139 | 0.00 |
| Static Euclidean Tired Light (r ∝ ln(1+z), D_H ∝ (1+z)⁻¹) | c/(H_TL r_d) = 32.802 | 21.31 / 9 | 2.368 | 1.13 × 10⁻² | +9.03 |
| Static Linear (r ∝ z, D_H = const) | c/(H_eff r_d) = 20.876 | 847.58 / 9 | 94.176 | 1.21 × 10⁻¹⁷⁶ | +835.30 |

### 5.2 Complete Seven-Bin Fit Including Lyα (z_eff = 2.330; DESI 2024 VI Table 1, 12 points)

| Model | Fitted Parameters | χ² / dof | χ²/dof | p-value | Δχ² vs ΛCDM |
| :---- | :---- | :---- | :---- | :---- | :---- |
| Flat ΛCDM | Ω_m = 0.289 ± 0.014, c/(H₀ r_d) = 29.264 | 13.61 / 10 | 1.361 | 0.192 | 0.00 |
| Static Euclidean Tired Light (r ∝ ln(1+z), D_H ∝ (1+z)⁻¹) | c/(H_TL r_d) = 32.260 | 85.45 / 11 | 7.768 | 1.29 × 10⁻¹³ | +71.85 |
| Static Linear (r ∝ z, D_H = const) | c/(H_eff r_d) = 16.108 | 5177.03 / 11 | 470.639 | \< 10⁻³⁰⁰ | +5163.43 |

• Recovery of DESI 2024 VI: Ω_m = 0.2892 (+0.0146 / −0.0138) agrees with the published 0.295 ± 0.015 to within 0.4σ of the published uncertainty.  
• Lyα bin leverage: At z = 2.330, ΛCDM predicts D_M/r_d = 38.81, D_H/r_d = 8.67 (bin χ² = 1.17); static tired light predicts D_M/r_d = 38.81, D_H/r_d = 9.69 (bin χ² = 54.11). Adding Lyα raises the tired-light penalty from Δχ² = +9.03 to +71.85.  
Beyond the geometric χ² degradation, a steady-state tired-light cosmology has no hot Big Bang baryon–photon plasma and no recombination epoch, leaving no physical mechanism to imprint the r_d ≈ 147 Mpc acoustic standard ruler measured across 0.30 ≤ z ≤ 2.33.

## 6\. COBE/FIRAS CMB Blackbody Spectrum — Corrected Physics Nuance

• Primary References: Fixsen, D. J., et al. (1996), ApJ, 473(2), 576–587 (DOI: 10.1086/178173); Fixsen, D. J. (2009), ApJ, 707(2), 916–920 (DOI: 10.1088/0004-637X/707/2/916).  
• Observational Bounds: COBE/FIRAS measured T₀ = 2.728 ± 0.004 K (95% CL; recalibrated with WMAP to T₀ = 2.72548 ± 0.00057 K in Fixsen 2009), RMS deviations \< 50 ppm of peak intensity across 2–21 cm⁻¹, |y| \< 1.5 × 10⁻⁵, and |μ| \< 9 × 10⁻⁵ (95% CL).  
• Correction to v1.0 Wording: Version 1.0 stated that tired-light mechanisms "inevitably introduce spectral distortions." Strictly speaking, a uniform, achromatic fractional frequency shift ν → ν / (1 + z) maps a Planckian spectral shape B_ν(T) to a lower-temperature Planckian shape B_ν(T / (1 + z)). Where COBE/FIRAS bites is on:  
  1\. Frequency-dependent or scattering-based energy-loss mechanisms (which induce μ/y distortions and blur distant point sources), and  
  2\. Phase-space occupation / photon number density: preserving exact blackbody normalization I_ν = (2hν³/c²)(e^(hν/k_B T) - 1)⁻¹ requires photon number density to dilute as n_γ ∝ (1 + z)⁻³ alongside ν ∝ (1 + z)⁻¹. In a static metric without volume expansion, photon number is conserved unless photons are destroyed at the exact rate (1 + z)⁻³; without that dilution, an achromatic shift produces a graybody/chemical-potential excess rather than a true blackbody.  
• Takeaway: COBE/FIRAS constrains dispersive/scattering tired light and non-diluted photon-number conservation, while SN Ia time dilation (Blondin 2008; Goldhaber 2001), Tolman surface-brightness dimming (Lubin & Sandage 2001), Pantheon+, and DESI BAO are the decisive, model-independent exclusions of static tired-light interpretations.

## 7\. Constructive Path Forward (Reframing Inside Expanding FLRW)

To transform any surviving physical intuition from the archival GTHI drafts into a testable, journal-grade framework:  
1\. Adopt an Expanding FLRW Background: Reframe dissipative, entropic, or gravitational-inflow concepts strictly as linear/nonlinear metric perturbations (ds² = -(1 + 2Φ)dt² + a(t)²(1 - 2Ψ)d𝐱²) embedded inside an expanding FLRW spacetime. This automatically preserves (1 + z) SN Ia time dilation, (1 + z)⁻⁴ Tolman dimming, the T(z) = T₀(1 + z) CMB blackbody, and the r_d ≈ 147 Mpc BAO ruler.  
2\. Derive Explicit, Dimensionally Consistent Perturbation Equations: Replace undefined expressions (e.g., Φ = Φ₀·α·cos(ω₀t) with ω₀ ≈ 0.163 "Hz, normalized") with dimensionally explicit field or fluid equations (specifying Φ in km² s⁻², ω₀ in rad Gyr⁻¹ or wavenumber k in Mpc⁻¹, boundary conditions, and covariant conservation ∇_μ T^{μν} = 0).  
3\. Audit & Reproduce Any SPARC Analysis on Independent Distances Only: Restrict local-volume tests to the 78 independent-distance SPARC galaxies (f_D ∈ {2, 3, 4, 5}, D ≤ 23.70 Mpc), explicitly control for Malmquist selection, document sky-coordinate provenance (NED/HyperLeda), publish analysis code, and replace the Colab phone screenshot (Fig. 1) with a vector publication figure.  
4\. Confront Perturbation Predictions Against Pantheon+ (Full Covariance) & DESI BAO: Any environment-dependent redshift perturbation δz(r, δ) must be fitted against the full 1701 × 1701 Pantheon+ STAT+SYS covariance matrix (the likelihood implemented in v2.1, Sections 4.1–4.2) and the complete 7-bin DESI 2024 VI BAO set (Section 5.2) with explicit χ², Δχ², and 1σ parameter uncertainties.  
5\. Align Conventions Across Sibling Manuscripts: Standardize cosmological parameters (H₀, Ω_m, Ω_k, Λ) with Nested Black Hole Cosmology (v2.0) and Cosmic Void Phase-Drift (v1.6), and strip raw \[cite: ...\] placeholders from archival drafts (GTHI3.pdf).

## 8\. Verified Primary References

1\. Lubin, L. M., & Sandage, A. (2001). The Tolman Surface Brightness Test for the Reality of the Expansion. IV. A Measurement of the Tolman Signal and the Luminosity Evolution of Early-Type Galaxies. The Astronomical Journal, 122(3), 1084–1103. DOI: 10.1086/322134  
2\. Blondin, S., Davis, T. M., Krisciunas, K., et al. (2008). Time Dilation in Type Ia Supernova Spectra at High Redshift. The Astrophysical Journal, 682(2), 724–736. DOI: 10.1086/589568  
3\. Goldhaber, G., Groom, D. E., Kim, A., et al. (2001). Timescale Stretch Parameterization of Type Ia Supernova B-Band Light Curves. The Astrophysical Journal, 558(1), 359–368. DOI: 10.1086/322460  
4\. Fixsen, D. J., Cheng, E. S., Gales, J. M., Mather, J. C., Shafer, R. A., & Wright, E. L. (1996). The Cosmic Microwave Background Spectrum from the Full COBE/FIRAS Data Set. The Astrophysical Journal, 473(2), 576–587. DOI: 10.1086/178173  
5\. Fixsen, D. J. (2009). The Temperature of the Cosmic Microwave Background. The Astrophysical Journal, 707(2), 916–920. DOI: 10.1088/0004-637X/707/2/916  
6\. Scolnic, D., Brout, D., Carr, A., et al. (2022). The Pantheon+ Analysis: The Full Data Set and Light-curve Release. The Astrophysical Journal, 938(2), 113\. DOI: 10.3847/1538-4357/ac8b7a  
7\. Brout, D., Scolnic, D., Popovic, B., et al. (2022). The Pantheon+ Analysis: Cosmological Constraints. The Astrophysical Journal, 938(2), 110\. DOI: 10.3847/1538-4357/ac8e04  
8\. Riess, A. G., Yuan, W., Macri, L. M., et al. (2022). A Comprehensive Measurement of the Local Value of the Hubble Constant with 1 km s⁻¹ Mpc⁻¹ Uncertainty from the Hubble Space Telescope and the SH0ES Team. The Astrophysical Journal Letters, 934(1), L7. DOI: 10.3847/2041-8213/ac5c5b  
9\. DESI Collaboration (Adame, A. G., et al.) (2025). DESI 2024 III: Baryon Acoustic Oscillations from Galaxies and Quasars. Journal of Cosmology and Astroparticle Physics, 04(2025), 012\. DOI: 10.1088/1475-7516/2025/04/012  
10\. DESI Collaboration (Adame, A. G., et al.) (2025). DESI 2024 VI: Cosmological Constraints from the Measurements of Baryon Acoustic Oscillations. Journal of Cosmology and Astroparticle Physics, 02(2025), 021\. DOI: 10.1088/1475-7516/2025/02/021  
11\. Lelli, F., McGaugh, S. S., & Schombert, J. M. (2016). SPARC: Mass Models for 175 Disk Galaxies with Spitzer Photometry and Accurate Rotation Curves. The Astronomical Journal, 152(6), 157\. DOI: 10.3847/0004-6256/152/6/157