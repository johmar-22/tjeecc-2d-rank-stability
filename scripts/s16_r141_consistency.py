"""
s16  r1.4.1 consistency report against the r1.4.0 results it was seeded from.

r1.4.1 changes three things and nothing else:
  1. the gap-sensitivity census (s15) uses the device model of the run (gate, valley model, Natori statistics);
  2. the Sobol stage (s05) draws its regimes from that census and spreads its representatives over the central I_ON
     of the same model;
  3. the publication figures (s14) say "feasibility rule" everywhere.

This stage checks that every table that does not depend on the census is unchanged (s01 is rerun only to refresh the
census column of central_feasibility.csv), prints the old and new Sobol indices that enter Section 5.1 and Fig. 4,
and checks the figure wording. Reference folder: env TJEECC_R140_REF (the r1.4.0 run folder of the same set).
"""
import sys
import os
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import numpy as np
import pandas as pd

from rev import config as C
from rev.common import get_logger, check, show, finish

KEY_ROWS = [("saturated", "submitted", "on_off", "m_cond_e"), ("saturated", "submitted", "on_off", "m_dos_e"),
            ("saturated", "consistent", "on_off", "mass (shared)"), ("saturated", "consistent", "on_off", "eps"),
            ("gap-sensitive", "submitted", "on_off", "Eg"), ("gap-sensitive", "consistent", "on_off", "Eg"),
            ("gap-sensitive", "consistent", "on_off", "mass (shared)"), ("gap-sensitive", "consistent", "feasible", "Eg")]


def same_table(a, b, skip=()):
    cols = [c for c in a.columns if c not in skip]
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        return False, float("inf")
    mx = 0.0
    for c in cols:
        if a[c].dtype.kind in "fi" and b[c].dtype.kind in "fi":
            x, y = a[c].to_numpy(float), b[c].to_numpy(float)
            both = np.isfinite(x) & np.isfinite(y)
            if not np.array_equal(np.isfinite(x), np.isfinite(y)):
                return False, float("inf")
            if both.any():
                mx = max(mx, float(np.max(np.abs(x[both] - y[both]) / np.maximum(np.abs(y[both]), 1e-300))))
        elif not a[c].astype(str).equals(b[c].astype(str)):
            return False, float("inf")
    return mx < 1e-9, mx


def main():
    log = get_logger("s16_r141_consistency")
    ref = Path(os.environ.get("TJEECC_R140_REF", "")).expanduser()
    RT = ref / "tables_r140_snapshot" if (ref / "tables_r140_snapshot").exists() else ref / "tables"
    log.info(f"reference (r1.4.0): {RT}")
    if not RT.exists():
        check(log, False, f"reference folder {RT} not found: set TJEECC_R140_REF to the r140 run folder")
        return finish(log, "s16_r141_consistency")
    T = C.OUT_TABLES

    # ---- 1. tables that must not change
    for f, skip in (("rank_stability_summary.csv", ()), ("per_material_feasible.csv", ()),
                    ("per_material_submitted.csv", ()), ("table4_revised.csv", ()),
                    ("dominance_feasible.csv", ()), ("central_feasibility.csv", ("gap_sensitive_census",))):
        if not (T / f).exists() or not (RT / f).exists():
            check(log, False, f"{f}: missing in r1.4.1 or in the reference")
            continue
        ok, mx = same_table(pd.read_csv(T / f), pd.read_csv(RT / f), skip)
        check(log, ok, f"{f} unchanged by r1.4.1 (max relative difference {mx:.1e}"
              + (", census column excluded)" if skip else ")"))

    # ---- 2. census
    cen = pd.read_csv(T / "gap_sensitivity_census_r141.csv")
    s = json.loads((T / "census_r141.json").read_text())
    cf = pd.read_csv(T / "central_feasibility.csv")
    m = cf.merge(cen[["uid", "gap_sensitive"]], on="uid")
    check(log, bool((m.gap_sensitive_census.astype(bool) == m.gap_sensitive.astype(bool)).all()),
          "central_feasibility.csv carries the s15 census (s01 read it through load_inputs)")
    p = s["primary"]
    log.info(f"CENSUS (manuscript Section 5.1): {p['n_sensitive']} of {s['n_materials']} gap sensitive; gaps "
             f"{p['gap_min']:.2f} to {p['gap_max']:.2f} eV, median {p['gap_median_sensitive']:.2f} eV; others median "
             f"{p['gap_median_insensitive']:.2f} eV")
    c = s["cell11_model"]
    log.info(f"   screening-stage census on the same materials: {c['n_sensitive']}; gaps {c['gap_min']:.2f} to "
             f"{c['gap_max']:.2f} eV, median {c['gap_median_sensitive']:.2f}; others median {c['gap_median_insensitive']:.2f}")

    # ---- 3. Sobol, old against new
    so, sn = pd.read_csv(RT / "sobol_revised_summary.csv"), pd.read_csv(T / "sobol_revised_summary.csv")
    rows = []
    for k in KEY_ROWS:
        q = lambda d: d[(d.regime == k[0]) & (d.design == k[1]) & (d.fom == k[2]) & (d.param == k[3])]
        a, b = q(so), q(sn)
        rows.append(dict(regime=k[0], design=k[1], fom=k[2], param=k[3],
                         ST_r140=float(a.ST_median.iloc[0]) if len(a) else np.nan,
                         ST_r141=float(b.ST_median.iloc[0]) if len(b) else np.nan,
                         conf_r141=float(b.ST_conf_median.iloc[0]) if len(b) else np.nan,
                         n_r141=int(b.n_materials.iloc[0]) if len(b) else 0,
                         influential_r141=bool(b.influential.iloc[0]) if len(b) else False))
    show(log, pd.DataFrame(rows), "Sobol total-order indices (median over the representatives), r1.4.0 vs r1.4.1",
         floatfmt="{:.3f}")
    g = sn[(sn.regime == "gap-sensitive") & (sn.fom == "on_off") & (sn.param == "Eg")]
    sm = sn[(sn.regime == "saturated") & (sn.design == "consistent") & (sn.fom == "on_off") & (sn.param == "mass (shared)")]
    check(log, len(g) == 2 and (g.ST_median > 0.9).all() and len(sm) == 1 and float(sm.ST_median.iloc[0]) > 0.9,
          "regime split holds with the r1.4.1 census: gap dominates on/off in the gap-sensitive regime (both designs), "
          "the shared mass in the saturated regime", warn_only=True)

    # ---- 4. figure wording
    capf = C.OUT / "figures_pub" / "figure_captions.txt"
    txt = capf.read_text(encoding="utf-8") if capf.exists() else ""
    check(log, bool(txt) and "feasible rule" not in txt and "feasibility rule" in txt,
          "figure_captions.txt uses 'feasibility rule' only")
    src = (Path(__file__).resolve().parent / "s14_publication_figures.py").read_text(encoding="utf-8")
    check(log, "feasible rule" not in src and 'label=f"top {C.TOPK_DOM}, feasibility rule"' in src,
          "s14 source: Fig. 3 legend reads 'top 30, feasibility rule'")
    for f in ("Fig3", "Fig4"):
        pth = C.OUT / "figures_pub" / f"{f}.png"
        check(log, pth.exists(), f"{f}.png regenerated in figures_pub")
    return finish(log, "s16_r141_consistency")


if __name__ == "__main__":
    sys.exit(main())
