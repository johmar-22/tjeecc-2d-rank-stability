# Results

Output folders of `run_revision.py`, as written by the runs that produced the numbers of the paper.

| Folder | Material set |
|---|---|
| `outputs_DG_geff_nokp/` | 751 materials, primary set of the paper (`--bandedge kp`) |
| `outputs_DG_geff/` | 754 materials, Online Resource 1 |

Both folders were written by stages s00, s01, s03 to s09, s12, s14 and s11 of release r1.4.0 of the revision
code. The tables that do not depend on the device model (`valley_table.csv` and `valley_pools.json` of s00v,
`sigma_m_empirical.json` of s02) were carried over from the preceding release r1.3.3. In the primary folder,
stages s15, s01, s05, s14, s11 and s16 were then rerun by r1.4.1, the code in this repository. On the release
date of v1.1.0, its stage s14 redrew all ten figures from the tables committed here: Figures 1 and 2 were
replaced, the other figures were kept as the run wrote them (the redraw gave the same text and numbers), and
`figure_provenance.csv` records the inputs of that redraw.

Each folder holds:

- `tables/`: every table written by the stages (CSV and JSON);
- `logs/`: one log for each stage of the run, with every check tagged `[PASS]`, `[WARN]` or `[FAIL]`;
- `REVISION_RESULTS.md`: the report written by stage s11 at the end of the run;
- `figures_pub/` (primary set only): Figures 1 to 7 and S1 to S3 as EPS, PDF and PNG, the captions, the
  graphics settings, greyscale previews (`qa/`) and the SHA-256 of every input file of each figure
  (`figure_provenance.csv`).

The logs and reports are kept as the runs wrote them. In them, "feasible rule" is the feasibility rule of
the paper, and the "submitted rule" ranks by on-current without it.
