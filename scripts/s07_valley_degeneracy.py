"""
s07  Ranking impact of the valley degeneracy (reads the s00v valley table).

Addresses reviewer comment 2 (secondary valleys) and the uniform g_v = 2 of the submitted analysis;
g_eff is the primary valley model from r1.2.

Every variant is compared with the submitted g_v = 2 for all materials:
  primary        g_eff from HSE; the 47 materials without hse.json drawn per Monte Carlo draw
                 from their symmetry-bin pool (central value: pool median)  [what s01 to s11 use
                 when VALLEY = g_eff]
  missing = 1/2/3  same, but the 47 fixed at 1, 2 or 3 (deterministic brackets)
  capped at 4    g_eff capped at 4 instead of 6 (flat-band sensitivity)
Outputs: OUT/tables/valley_degeneracy.csv (copy of the table, for continuity), valley_ranking_impact.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from rev import config as C
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, check, show, finish)
from rev.valley_table import load as load_gv, draws as gv_draws


def main():
    log = get_logger("s07_valley_degeneracy")
    p = C.OUT_TABLES / "valley_table.csv"
    if not p.exists():
        check(log, False, f"{p} not found: run s00v first")
        return finish(log, "s07")
    D = load_inputs(valley="g2")                      # explicit arrays below decide the valley model
    par, n = D["par"], D["n"]
    V = pd.read_csv(p).set_index("uid").loc[par.uid].reset_index()
    V.to_csv(C.OUT_TABLES / "valley_degeneracy.csv", index=False)
    gv = load_gv(par)
    hse = ~gv["fallback"]
    show(log, V[V.g_eff_e.clip(upper=99) > 6][["uid", "comp_key", "g_eff_e", "g_eff_h"]].head(80),
         "materials with HSE g_eff > 6 (flat multi-band edges; capped at 6 in the primary model)")
    check(log, int(((V.g_eff_e > 6) | (V.g_eff_h > 6)).sum()) == 0,
          f"{int(((V.g_eff_e > 6) | (V.g_eff_h > 6)).sum())} materials have g_eff > 6 (a band count, not a valley count); "
          "capped at 6, and capped at 4 as a sensitivity", warn_only=True)

    two = np.full(n, 2.0)
    o0 = central(D, g_v_e=two, g_v_h=two)
    base = apply_rule(o0["I_ON"].ravel(), o0["feasible"].ravel(), "feasible")
    NS = C.NS_SMALL
    f = draw_factors(D, np.random.default_rng(C.SEED + 21), NS, C.SIG_LN_M)
    Ib, fb = propagate(D, f, g_v_e=two, g_v_h=two)
    mb, _ = all_metrics(apply_rule(Ib, fb, "feasible"), base, NS)
    out = [dict(variant="g_v = 2 for all (submitted)", tau_central_vs_g2=1.0, top10_overlap=10, top30_overlap=30,
                n_feasible=int(o0["feasible"].sum()), **mb)]
    de, dh = gv_draws(gv, NS)
    variants = {"primary: g_eff + sampled fallback": ((gv["ge"], gv["gh"]), (de, dh))}
    for fill in (1.0, 2.0, 3.0):
        ge = np.where(~gv.get("fallback_e", ~hse), gv["ge"], fill); gh = np.where(~gv.get("fallback_h", ~hse), gv["gh"], fill)
        variants[f"g_eff, fallback fixed at {fill:g}"] = ((ge, gh), (ge, gh))
    ge4, gh4 = np.minimum(gv["ge"], 4.0), np.minimum(gv["gh"], 4.0)
    variants["g_eff capped at 4"] = ((ge4, gh4), (np.minimum(de, 4.0), np.minimum(dh, 4.0)))
    cents = {}
    for lab, ((ce, ch), (pe, ph)) in variants.items():
        o = central(D, g_v_e=ce, g_v_h=ch)
        cur = apply_rule(o["I_ON"].ravel(), o["feasible"].ravel(), "feasible")
        cents[lab] = cur
        I, fz = propagate(D, f, g_v_e=pe, g_v_h=ph)
        m, _ = all_metrics(apply_rule(I, fz, "feasible"), cur, NS)
        rec = dict(variant=lab, tau_central_vs_g2=float(kendalltau(base, cur).statistic),
                   top10_overlap=len(set(np.argsort(-base)[:10]) & set(np.argsort(-cur)[:10])),
                   top30_overlap=len(set(np.argsort(-base)[:30]) & set(np.argsort(-cur)[:30])),
                   n_feasible=int(o["feasible"].sum()), **m)
        out.append(rec)
        log.info(f"  {lab:<36} tau(central vs g2)={rec['tau_central_vs_g2']:.3f} top10 {rec['top10_overlap']}/10 "
                 f"top30 {rec['top30_overlap']}/30 res95={m['resolved_0.95_pct']:.1f}% top10 ret {m['top10_retention_pct']:.1f}%")
    O = pd.DataFrame(out)
    O.to_csv(C.OUT_TABLES / "valley_ranking_impact.csv", index=False)
    show(log, O[["variant", "tau_central_vs_g2", "top10_overlap", "top30_overlap", "n_feasible", "kendall_tau",
                 "resolved_0.95_pct", "top10_retention_pct", "entropy_median_top30"]],
         f"ranking impact of the valley model (gate {C.GATE}, feasible rule)")
    pr = O[O.variant.str.startswith("primary")].iloc[0]
    check(log, pr.top10_overlap >= 7, f"primary valley model vs g_v = 2: top-10 overlap {pr.top10_overlap}/10, tau "
          f"{pr.tau_central_vs_g2:.3f}" + ("" if pr.top10_overlap >= 7 else "; a constant g_v = 2 is not neutral "
          "for the shortlist"), warn_only=True)
    # consistency with s01 (same model, independent draws)
    s01 = C.OUT_TABLES / "s01_metrics.json"
    if s01.exists():
        import json
        t01 = json.load(open(s01))["results"]["feasible"]["kendall_tau"]
        check(log, abs(pr.kendall_tau - t01) < 0.02,
              f"primary model, feasible tau: s07 {pr.kendall_tau:.3f} ({NS} draws) vs s01 {t01:.3f} (independent draws, "
              f"|diff| = {abs(pr.kendall_tau - t01):.3f} < 0.02)")
    # how much does the primary shortlist depend on the fallback choice for the materials without HSE data or override?
    top_p = set(np.argsort(-cents["primary: g_eff + sampled fallback"])[:10])
    ov = {fill: len(top_p & set(np.argsort(-cents[f"g_eff, fallback fixed at {fill:g}"])[:10])) for fill in (1.0, 2.0, 3.0)}
    nfb10 = int(gv["fallback_e"][list(top_p)].sum())
    check(log, min(ov.values()) >= 8,
          f"primary top 10 vs fallback fixed at 1 / 2 / 3: overlap {ov[1.0]} / {ov[2.0]} / {ov[3.0]} of 10; "
          f"{nfb10} of the primary top 10 use the electron fallback", warn_only=True)
    br = O[O.variant.str.contains("fallback fixed")]
    log.info(f"fallback brackets ({int(gv['fallback_e'].sum())} electron / {int(gv['fallback_h'].sum())} hole fallback values fixed at 1, 2, 3): top-10 overlap with g2 {br.top10_overlap.min()} to "
             f"{br.top10_overlap.max()}, resolved(0.95) {br['resolved_0.95_pct'].min():.1f} to {br['resolved_0.95_pct'].max():.1f}%")
    return finish(log, "s07")


if __name__ == "__main__":
    sys.exit(main())
