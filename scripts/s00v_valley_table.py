"""
s00v  Per-material valley degeneracy table (runs after s00, before every analysis stage).

Addresses reviewer comment 2 (full-band effects): the uniform g_v = 2 of the submitted analysis is
replaced by a per-material valley count, with g_eff as the primary valley model.

1. Stream data/raw/c2db.tar.gz once (cached in SCRATCH) for hse.json, emass.json and structure.json.
2. g_eff from the HSE06 eigenvalues (707 of 754 materials) and the symmetry valley count of the
   band-edge k-point (all 754; spglib).
3. Validate the symmetry count against g_eff and build the fallback pools for the 47 materials
   without hse.json (draws from the g_eff of materials in the same symmetry bin).
4. Write OUT/tables/valley_table.csv and valley_pools.json; s01 to s11 read them when VALLEY = g_eff.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.common import get_logger, load_inputs, central, apply_rule, check, show, finish
from rev.valley_table import build, save, CAP


def main():
    log = get_logger("s00v_valley_table")
    try:
        import spglib  # noqa: F401
    except ImportError:
        check(log, False, "spglib is not installed: run  pip install spglib  (the Colab launcher does this)")
        return finish(log, "s00v")
    D0 = load_inputs(valley="g2", bandedge="all")
    par = D0["par"]
    V, pools = build(par, log)
    hse = V.has_hse.astype(bool)

    n_hse = int(hse.sum())
    gap_ok = int(((V.gap_mesh - V.gap_hse).abs()[hse] < 1e-3).sum())
    check(log, gap_ok == n_hse, f"HSE mesh gap reproduces stored gap_hse within 1e-3 eV for {gap_ok} of {n_hse} materials")
    check(log, n_hse >= len(V) - 47, f"hse.json parsed for {n_hse} of {len(V)} materials ({len(V) - n_hse} use the fallback)",
          warn_only=True)
    n_star = int(V.star_e.notna().sum())
    check(log, n_star == len(V), f"symmetry valley count computed for {n_star} of {len(V)} materials (emass.json + spglib)")

    expect = {"1MoS2-1": (1.6, 2.2, "MoS2: K/K' plus Q about 0.2 eV above"),
              "1HfS2-1": (2.7, 3.3, "1T-HfS2: three M valleys"),
              "1WSe2-1": (2.8, 4.0, "WSe2: K and Q nearly degenerate")}
    for u, (lo, hi, why) in expect.items():
        r = V[V.uid == u]
        if len(r):
            ge = float(r.g_eff_e.iloc[0])
            check(log, lo <= ge <= hi, f"{u}: g_eff,e = {ge:.2f} (expected {lo} to {hi}; {why}); symmetry count {int(r.star_e.iloc[0])}")

    # ---- how well does symmetry alone predict g_eff (707 materials with both)?
    rows = []
    for side in ("e", "h"):
        h = V[hse]
        d = h[f"g_eff_{side}"].clip(upper=CAP) - h[f"star_{side}"]
        med = h.groupby(f"bin_{side}")[f"g_eff_{side}"].transform(lambda x: np.median(np.minimum(x, CAP)))
        rows.append(dict(carrier=side, n=len(h), agree_within_0p5_pct=100 * (d.abs() <= 0.5).mean(),
                         g_eff_above_star_pct=100 * (d > 0.5).mean(), g_eff_below_star_pct=100 * (d < -0.5).mean(),
                         spearman=h[f"g_eff_{side}"].corr(h[f"star_{side}"], method="spearman"),
                         MAE_bin_median=(h[f"g_eff_{side}"].clip(upper=CAP) - med).abs().mean(),
                         MAE_constant_2=(h[f"g_eff_{side}"].clip(upper=CAP) - 2.0).abs().mean()))
    A = pd.DataFrame(rows)
    show(log, A, "symmetry valley count vs HSE g_eff (707 materials with both)")
    ae = A[A.carrier == "e"].iloc[0]
    log.info(f"symmetry count alone matches g_eff for {ae.agree_within_0p5_pct:.0f}% of materials (spin-orbit splitting "
             "and inequivalent near-degenerate valleys are invisible to symmetry): it selects the fallback pool only, "
             "it is never used as a point value")
    check(log, ae.MAE_bin_median < ae.MAE_constant_2, f"electrons: symmetry-bin median predicts g_eff with MAE "
          f"{ae.MAE_bin_median:.2f}, the submitted constant g_v = 2 with MAE {ae.MAE_constant_2:.2f}")
    P = pd.DataFrame([dict(carrier=s, symmetry_bin=b, n=len(v), p10=np.percentile(v, 10) if len(v) else np.nan,
                           median=np.median(v) if len(v) else np.nan, p90=np.percentile(v, 90) if len(v) else np.nan)
                      for s, d in pools.items() for b, v in d.items()])
    show(log, P, "fallback pools: HSE g_eff (capped at 6) of the materials in each symmetry bin")
    q = pd.DataFrame({"carrier": ["e", "h"],
                      **{f"p{k}": [np.percentile(V.g_v_e, k), np.percentile(V.g_v_h, k)] for k in (5, 25, 50, 75, 95)},
                      "n_eq_1": [int((V.g_v_e < 1.05).sum()), int((V.g_v_h < 1.05).sum())],
                      "n_override": [int(V.override_e.astype(bool).sum()), int(V.override_h.astype(bool).sum())],
                      "n_fallback": [int((~hse & ~V.override_e.astype(bool)).sum()),
                                     int((~hse & ~V.override_h.astype(bool)).sum())]})
    show(log, q, "primary g_v used by s01 to s11 (central values)")
    save(V, pools)
    log.info(f"written {C.OUT_TABLES / 'valley_table.csv'} and valley_pools.json")

    # ---- which shortlisted materials rest on the fallback (primary valley model, central ranking)
    D = load_inputs(valley="g_eff")                    # the material set of this run (754, or 751 with --bandedge kp)
    o = central(D)
    cur = apply_rule(o["I_ON"].ravel(), o["feasible"].ravel(), "feasible")
    top30 = np.argsort(-cur)[:30]
    Vi = V.set_index("uid")
    fbe = ~Vi.has_hse.astype(bool) & ~Vi.override_e.astype(bool)
    fb = [f"{D['par'].comp_key.iloc[i]} (rank {k + 1}, g_e {Vi.g_v_e[D['par'].uid.iloc[i]]:.2f})"
          for k, i in enumerate(top30) if fbe[D["par"].uid.iloc[i]]]
    nov = int((Vi.override_e | Vi.override_h).sum())
    if nov:
        log.info(f"{nov} materials use documented valley counts from valley_overrides.csv: "
                 + "; ".join(f"{u} (" + ", ".join(
                                 [f"g_e {Vi.g_v_e[u]:.2f}"] * bool(Vi.override_e[u])
                                 + [f"g_h {Vi.g_v_h[u]:.2f}"] * bool(Vi.override_h[u])
                                 + ["g_h sampled"] * (not bool(Vi.override_h[u]))
                                 + ["g_e sampled"] * (not bool(Vi.override_e[u]))) + ")"
                             for u in Vi.index[Vi.override_e | Vi.override_h]))
    check(log, len(fb) == 0, f"central top 30 with g_eff (gate {C.GATE}, {D['n']} materials): {len(fb)} use the "
          "electron fallback: " + "; ".join(fb), warn_only=True)
    return finish(log, "s00v")


if __name__ == "__main__":
    sys.exit(main())
