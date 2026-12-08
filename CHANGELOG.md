# Changelog

## v1.1.0

Code, data and results of the revised manuscript (Journal of Computational Electronics).

- Revision analysis, stages s00 to s16 (`run_revision.py`, `scripts/`, `rev/`): double-gate electrostatics,
  two-stream carrier statistics, per-material valley degeneracy, the k·p plausibility test of the conduction
  masses, the off-current feasibility rule, the empirical effective-mass dispersion, the transport-regime and
  Sobol analyses under the feasibility rule, validation with ablation, the full-band benchmark and model
  discrepancy, and the publication figures.
- Literature reference tables read by those stages (`data_inputs/`).
- Results for the 751-material primary set and the 754-material set of Online Resource 1 (`results/`).
- Literature electron masses of the checks in `src/cell06` and `src/cell07` now come from the lower
  spin-split conduction band at K of Kormányos et al. (2015), Table 3. These checks are printed only;
  no stage reads them.
- DOI of Sun et al. (2020) corrected to 10.1021/acsami.0c01750 in `src/cell16` and in
  `data/processed/table8_*.csv`; no number changed.
- `logs/step01_ingest_c2db.log` replaced by the complete log of the original pipeline.
- The figures of the submitted version (`figures/`) are removed from the tree; they remain at tag v1.0.0.
- C2DB is distributed by its authors on request. The derived tables in `data/processed/` now keep only the
  C2DB quantities that the code reads, and `c2db_enriched.parquet` and `c2db_screened.parquet`, which no
  revision stage reads, are removed. The earlier commits were rewritten in the same way, so their
  identifiers changed; tag v1.0.0 points to the rewritten commit. All other files of v1.0.0 are unchanged.
- `run_all.py` marks stages 3 to 5 of the original pipeline as needing the raw database, since they read
  `c2db_enriched.parquet`, which stage 2 writes.
- README, citation metadata, data licence and requirements updated.

## v1.0.0

Code and derived data of the manuscript as first submitted.
