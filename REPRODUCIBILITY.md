# Reproducibility & Artifact Lineage — GTHI Revision & Observational Constraints Errata (v2.1.1)

**Author:** Jacob J. Rasmussen — Independent Researcher, Wisconsin, USA (ORCID: 0009-0009-7084-6523)
**Concept DOI:** 10.5281/zenodo.25610757
**Artifact Classification:** Archival Errata / Null-Result Audit Note (not a standalone journal manuscript).

## Environment
Install dependencies with `python3 -m pip install -r requirements.txt`.

## Script-to-Artifact Map
| Artifact | Generator Script | Primary Inputs | Deterministic / Seed | Runtime |
|---|---|---|---|---|
| `gthi_empirical_test_results.json` | `run_gthi_empirical_tests.py` | SHA-256-verified datasets in `gthi_benchmark_data/` | Deterministic (no RNG) | ~6 s |
| `figures/fig1_sparc_distance_malmquist_audit.*`, `fig2_cosmological_tests_snia_bao.*` | `scripts/generate_figures.py` | `gthi_empirical_test_results.json`, `gthi_observational_benchmarks.json` | Deterministic | ~2 s |
| `GTHI_Revision_Errata_v2.1.pdf` | WeasyPrint Markdown renderer | `GTHI_Revision_Errata_v2.1.md` + `figures/*.png` | Deterministic | ~3 s |

## Full Reproduction
Run `python3 run_gthi_empirical_tests.py && python3 scripts/generate_figures.py && sha256sum -c checksums.sha256`.
