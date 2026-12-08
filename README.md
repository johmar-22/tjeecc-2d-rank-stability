# Rank stability of two-dimensional transistor channel screening under first-principles uncertainty in the ballistic limit

Analysis code, derived data and results for the article of the same title by Johaimen M. Omar,
submitted to the *Journal of Computational Electronics*. Release `v1.1.0` holds the analysis of the
revised manuscript; release `v1.0.0` holds the version first submitted.

The study asks whether a ranking of two-dimensional channel materials, computed from first-principles
databases, survives the documented uncertainty of its inputs. Band gaps of 1085 parabolic-band monolayers
from the Computational 2D Materials Database (C2DB) are calibrated against 129 G<sub>0</sub>W<sub>0</sub>
reference gaps. Gap, effective-mass and permittivity uncertainties are propagated through a ballistic,
ambipolar, double-gate transistor model with per-material valley degeneracy for the 751 materials whose
masses pass a two-band plausibility test. The rankings are assessed with pairwise dominance probabilities,
Kendall's τ<sub>b</sub>, top-k retention, normalized rank entropy and total-order Sobol indices, and the
material-specific error of the device model is estimated against full-band quantum transport.

## Repository layout

```
run_all.py                 original pipeline, stages 1 to 18 (src/): C2DB snapshot -> data/processed/
run_revision.py            revision analysis, stages s00 to s16 (scripts/, rev/): data/processed/ -> results/
src/                       stages of the original pipeline
rev/                       device model, configuration and shared functions of the revision analysis
scripts/                   stages s00 to s16
data/processed/            derived tables, gap posterior and device parameters (inputs of the revision)
data_inputs/               literature reference tables read by the revision stages (see data_inputs/README.md)
results/
  outputs_DG_geff_nokp/    751-material primary set: tables/, figures_pub/, logs/, REVISION_RESULTS.md
  outputs_DG_geff/         754-material set of Online Resource 1: tables/, logs/, REVISION_RESULTS.md
logs/                      log of the original pipeline run
notebooks/                 exploratory notebook of the original pipeline
download_data.py           how to obtain the C2DB snapshot, and a checksum test for it
```

The folder names under `results/` record the device-model configuration of each run: `DG`, double-gate
electrostatics; `geff`, valley degeneracy from the C2DB HSE06 eigenvalues; `nokp`, without the three
materials whose conduction mass fails the two-band k·p test (Online Resource 1, Section S1).

## Reproducing the results

Python 3 is required. The revision analysis needs only the packages in `requirements-revision.txt`:

```bash
git clone https://github.com/johmar-22/tjeecc-2d-rank-stability.git
cd tjeecc-2d-rank-stability
pip install -r requirements-revision.txt
```

**Inspect.** Every table and figure of the revised manuscript and of Online Resource 1 is committed under
`results/` (see the map below). `results/outputs_DG_geff_nokp/REVISION_RESULTS.md` collects the main
numbers of the primary run in one report.

**Redraw the figures** from the committed tables (under a minute):

```bash
python run_revision.py --bandedge kp --only s14
```

**Recompute the revision analysis** from `data/processed/` (about 50 minutes on a Google Colab CPU;
stages s03 and s04 take most of the time):

```bash
python run_revision.py --bandedge kp --only s00 s15 s01 s02 s03 s04 s05 s06 s07 s08 s09 s10 s13 s14 s11
```

This overwrites `results/outputs_DG_geff_nokp/`. Without `--bandedge kp` the same command recomputes the
754-material set in `results/outputs_DG_geff/`. Stages s00v and s12 read per-material files from the raw
C2DB archive and are left out here; their outputs (`valley_table.csv`, `valley_pools.json`,
`band_edge_reliability.csv`) are committed and read by the other stages. Stage s00 first checks that the
code reproduces the numbers of the submitted manuscript and stops the run if it does not. Each stage
writes a log to `logs/` of its run folder, and every check in the logs is tagged `[PASS]`, `[WARN]` or
`[FAIL]`; a `[WARN]` marks a scientific caveat, not a code error.

**Start from the raw database.** C2DB is provided by its authors on request (see below). With `c2db.db`
and `c2db.tar.gz` in `data/raw/`:

```bash
python download_data.py --verify       # confirms the snapshot used here, by SHA-256
pip install -r requirements.txt        # pinned versions of the original pipeline; see the jax note in the file
python run_all.py                      # stages 1 to 18: regenerate data/processed/
python run_revision.py --bandedge kp   # stages s00 to s16 for the primary set
python run_revision.py                 # the same for the 754-material set
```

Run options and settings: `python run_revision.py --list` shows the stages; `--gate` (`DG` or
`as_submitted`), `--valley` (`g_eff` or `g2`) and `--bandedge` (`all` or `kp`) select the device-model
configuration, and the defaults are those of the paper. The random seed (20260815), the draw counts and
the uncertainty scales are fixed in `rev/config.py`. Paths can be changed with the environment variables
`TJEECC_ROOT` (project root, default: this directory) and `TJEECC_R1_OUT` (output folder).

## Where each result is

Paths are relative to `results/outputs_DG_geff_nokp/` unless they start with `data/`, `data_inputs/`,
`rev/` or `results/`.

| Item | Files |
|---|---|
| Fig. 1, analysis pipeline | `figures_pub/Fig1.pdf`; its input files with SHA-256 in `figures_pub/figure_provenance.csv` |
| Fig. 2, band-gap calibration | `figures_pub/Fig2.pdf`; `data/processed/step4_per_material_gap.csv`, `data/processed/step4_calibration_summary.csv` |
| Fig. 3, on-current against band gap | `tables/central_feasibility.csv`, `tables/band_edge_reliability.csv` |
| Fig. 4, Sobol indices | `tables/sobol_revised_summary.csv` (per material: `tables/sobol_revised.csv`) |
| Fig. 5, dominance and rank entropy | `tables/dominance_feasible.csv`, `tables/per_material_feasible.csv` |
| Fig. 6, transport regime | `tables/transport_regime_revised.csv` |
| Fig. 7, model discrepancy | `tables/model_discrepancy.csv` |
| Table 1, screening waterfall | `data/processed/table7_screening_waterfall.csv` |
| Table 2, technology corner | `TECH` in `rev/device_model.py` |
| Table 3, validation | `tables/table3_revised_draft.csv`; reference devices in `data_inputs/validation_references_r1.csv` |
| Table 4, ten highest-ranked candidates | `tables/table4_revised.csv` |
| Table 5, effective-mass dispersion sweep | `tables/sigma_sweep.csv` |
| Section 3.2, gap calibration and coverage | `data/processed/step4_posterior_summary.csv`, `data/processed/step4_coverage_check.csv` |
| Section 3.2, empirical mass dispersion | `tables/sigma_m_empirical.json` |
| Section 3.3, test of Eqs. (2) and (3) | `tables/flux_integral_check.csv` |
| Section 5.1, gap-sensitivity census | `tables/gap_sensitivity_census_r141.csv`, `tables/census_r141.json` |
| Section 5.2, rank statistics | `tables/s01_metrics.json` |
| Section 5.4, model-form error | `tables/sigma_delta.json`, `tables/fullband_comparison.csv` |
| Table S1, k·p test | `tables/band_edge_reliability.csv` |
| Table S2, rank statistics of both sets | `tables/s01_metrics.json`, `results/outputs_DG_geff/tables/s01_metrics.json` |
| Table S3, shortlist of the 754-material set | `results/outputs_DG_geff/tables/table4_revised.csv` |
| Table S4, model discrepancy of both sets | `tables/model_discrepancy.csv`, `results/outputs_DG_geff/tables/model_discrepancy.csv`, `tables/top_tier_spread.json` |
| Table S5, valley-count overrides | `data_inputs/valley_overrides.csv`, `tables/valley_table.csv` |
| Fig. S1, mass-dispersion sweep | `tables/sigma_sweep.csv`, `tables/mass_correlation_sweep.csv` |
| Fig. S2, valley-degeneracy variants | `tables/valley_ranking_impact.csv` |
| Fig. S3, validation | `tables/table3_revised_draft.csv` |

The figures are given as EPS, PDF and PNG; captions are in `figures_pub/figure_captions.txt` and the
graphics settings in `figures_pub/figure_manifest.txt`.

## Revision stages

| Stage | What it does | Needs |
|---|---|---|
| s00 | Reproduction gate: recomputes the submitted results and checks them | |
| s00v | Valley table: g<sub>eff</sub> from HSE06 eigenvalues, symmetry-class fallback, documented overrides | raw C2DB |
| s15 | Gap-sensitivity census with the device model of the run | |
| s01 | Feasibility rule, rank statistics of Section 5.2, Table 4 | |
| s02 | Empirical effective-mass dispersion | |
| s03 | Effective-mass dispersion sweep; common against material-specific mass error | |
| s04 | Transport regime with a material-specific scattering prefactor | |
| s05 | Sobol indices under the feasibility rule | |
| s06 | Validation against published quantum transport, with ablation | |
| s07 | Ranking impact of the valley degeneracy | |
| s08 | Full-band benchmark against Klinkert et al. (2020) | |
| s09 | Model-form sensitivity, model discrepancy term, permittivity check | |
| s10 | Figure 1 data and draft | |
| s12 | Band-edge reliability (k·p test) of the conduction masses | raw C2DB |
| s13 | Draft figures | |
| s14 | Publication figures | |
| s11 | Collects the results into `REVISION_RESULTS.md` | |
| s16 | Compares a rerun with release r1.4.0 of the code | earlier results |

The 754-material results were produced by r1.4.0 of the revision code. Version r1.4.1, released here,
changed only the gap-sensitivity census (s15, new) and the choice of representative materials of the
Sobol analysis (s05); for the 751-material set, stage s16 confirmed that every other table was unchanged.

## Original pipeline

`run_all.py` runs the original pipeline as an ordered sequence of stages that share one namespace, as the
notebook did. `python run_all.py --list` shows the stages and what each needs; stages 1 to 5 need the raw
C2DB snapshot (stages 3 to 5 read `c2db_enriched.parquet`, which stage 2 writes), stage 4 downloads the
JARVIS-DFT 2D data set once (about 8 MB) for stage 6, and stages 7 and 8 need `jax` and `numpyro`. Stage 7 fits a latent-variable gap model that is documented to fail, because the PBE
and HSE06 gaps are nearly collinear; stage 8 is the calibration used in the paper. The figures drawn by
stages 14, 15 and 18 are those of the submitted version and are superseded by the publication figures of
the revision. Stages 13 and 15 draw their Sobol samples without a fixed seed, so their indices differ between
runs by up to about 0.02; the Sobol results of the paper come from stage s05 of the revision.

The environment variables `TJEECC_ROOT` (project root), `TJEECC_SCRATCH` (fast local disk for the
extracted C2DB tree) and `TJEECC_AUTOINSTALL` (set to `1` to let `src/cell00_bootstrap.py` install missing
packages) control the paths and the setup.

## Data sources

C2DB is produced by CAMD at the Technical University of Denmark. Its distribution page states that the
full dataset is provided upon request (<https://www.2dhub.org/c2db/c2db.html>), so the raw files are not
redistributed here. `download_data.py` explains how to obtain them and checks a copy against the snapshot
used in this work:

```
c2db.db       74,481,664 bytes  sha256 a1a96ebc00c27dafecd7be8a1ebf7f2cbdedc8160626a674855d22ff466aef2d
c2db.tar.gz  449,561,496 bytes  sha256 e3b27bf0426ace94eb02e6ab31818c45cad5e619bbf3e1c3397fcdf2f35f9dc5
```

Of the C2DB data, the derived tables in `data/processed/` keep only the quantities that the code reads: the
identifiers, label and formula with the folder names of each material in the C2DB archive, the PBE, HSE06 and
G0W0 band gaps, the band edges and Fermi level, the conduction and valence effective masses, the in-plane
polarizabilities (electronic and total), the layer thickness, the dynamic-stability flag, the layer group and
the reference DOI. The other C2DB columns were removed from these tables, and `c2db_enriched.parquet` and
`c2db_screened.parquet` were deleted, also from the earlier commits of this repository. Stages 1 to 5 of the
original pipeline need the raw database; stages 7 to 18 and the revision analysis run from the committed
tables.

A newer C2DB release will not match these checksums and will give different numbers; the committed tables
remain the record of what was used. JARVIS-DFT is openly available at <https://jarvis.nist.gov>. The
literature values in `data_inputs/` are listed with their sources in `data_inputs/README.md`.

## Limitations

These are stated in Section 5.5 of the paper and bound what the code supports.

- The device model is an effective-mass, ideal-contact, ballistic description of n-type operation. Its
  absolute currents are not predictive, and its material-specific error, σ<sub>δ</sub> = 0.224 in
  ln I<sub>ON</sub>, is estimated from nine materials.
- The effective-mass dispersion is the principal assumption of the propagation. Its empirical value, 0.219,
  comes from matched sets dominated by transition-metal dichalcogenides and oxides.
- Scattering is treated parametrically; a material-dependent prefactor lowers rank stability away from the
  ballistic limit.
- The valley counts of 38 electron and 40 hole band edges are drawn from symmetry-class distributions
  rather than computed.
- The permittivity comes from an electronic polarizability through a slab approximation.
- The parabolicity filter removes 27 percent of the screened set, and the gap calibration is validated for
  interpolation only.

## Licence and citation

The code is released under the MIT licence (`LICENSE`). The derived data, results and logs are released
under CC BY 4.0 (`LICENSE-DATA`). C2DB and JARVIS-DFT carry their own terms. Citation metadata is in
`CITATION.cff`. If you use this work, please cite the article and the databases it builds on:

> Haastrup S, Strange M, Pandey M, Deilmann T, Schmidt PS, et al. The Computational 2D Materials Database:
> high-throughput modeling and discovery of atomically thin crystals. *2D Materials* 5, 042002 (2018).
> doi:10.1088/2053-1583/aacfc1
>
> Gjerding MN, Taghizadeh A, Rasmussen A, Ali S, Bertoldo F, et al. Recent progress of the Computational
> 2D Materials Database (C2DB). *2D Materials* 8, 044002 (2021). doi:10.1088/2053-1583/ac1059
>
> Choudhary K, Garrity KF, Reid ACE, DeCost B, Biacchi AJ, et al. The joint automated repository for
> various integrated simulations (JARVIS) for data-driven materials design. *npj Computational Materials*
> 6, 173 (2020). doi:10.1038/s41524-020-00440-1
