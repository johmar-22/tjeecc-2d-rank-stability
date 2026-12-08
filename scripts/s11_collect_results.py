"""
s11  Collect every revised number into OUT/REVISION_RESULTS.md (old vs new),
for the manuscript and the response letter. Missing inputs are reported, not
invented.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import pandas as pd

from rev import config as C
from rev.common import get_logger, check, finish

T = C.OUT_TABLES


def rd(name):
    p = T / name
    if not p.exists():
        return None
    return json.loads(p.read_text()) if p.suffix == ".json" else pd.read_csv(p)


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        out.append("| " + " | ".join("" if pd.isna(x) else str(x) for x in r) + " |")
    return "\n".join(out)


def f(x, nd=1):
    return "n/a" if x is None else (f"{x:.{nd}f}" if isinstance(x, float) else str(x))


def main():
    log = get_logger("s11_collect_results")
    L = ["# Revision results (JCE round 1)", "",
         f"Generated from {C.PROC} into {C.OUT}. All numbers below are produced by this package; "
         + ("the 'submitted' column reproduces the manuscript." if C.GATE_IS_SUBMITTED else
            "GATE = DG: every stage except s00 uses the double-gate electrostatics, so the 'submitted rule' column "
            "differs from the manuscript by design; the single-gate run lives in outputs/."), "",
         f"Device-model settings of this run: gate **{C.GATE}**, valley model **{C.VALLEY}**, material set "
         f"**{'all 754' if C.BANDEDGE == 'all' else '751 (three k.p-implausible conduction masses set aside, s12)'}**", ""]

    g = rd("s00_reproduction.json")
    L += ["## Reproduction gate (s00)", "", f"PASS = {g.get('PASS') if g else 'not run'}; details: `{g}`", ""]

    s1 = rd("s01_metrics.json")
    if s1:
        a, b = s1["results"]["submitted"], s1["results"]["feasible"]
        L += ["## Section 5.2 statistics (s01, sigma_ln_m = 0.20)", "",
              "| Quantity | Submitted rule | Feasible rule |", "|---|---|---|",
              f"| Materials failing the off-current spec (central) | not reported | {b['n_infeasible_central']} of {b.get('n_materials', 754)} |"]
        for k, lab, nd in (("resolved_0.95_pct", "Top-30 pairs with dominance probability > 0.95 (%)", 1),
                           ("resolved_0.90_pct", "... > 0.90 (%)", 1), ("resolved_0.99_pct", "... > 0.99 (%)", 1),
                           ("tied_pct", "Top-30 pairs tied, 0.4 to 0.6 (%)", 1),
                           ("entropy_median_all", "Median normalised rank entropy, all", 3),
                           ("entropy_median_top30", "Median normalised rank entropy, top 30", 3),
                           ("kendall_tau", "Kendall tau_b vs reference", 3),
                           ("top10_retention_pct", "Top-10 retention (%)", 1),
                           ("mean_vs_lcb_overlap", "Mean vs 10th-percentile top-10 overlap", 0),
                           ("neartie_sep_10_11_pct", "Rank 10 to 11 separation (%)", 2),
                           ("neartie_median_rel_sigma_pct", "Median per-material relative sigma (%)", 2)):
            L.append(f"| {lab} | {f(a[k], nd)} | {f(b[k], nd)} |")
        L += ["", f"Monte Carlo draws: {s1['NS']}; Mahalanobis threshold d = {s1['mahal_threshold']:.3f}", ""]
    t4 = rd("table4_revised.csv")
    if t4 is not None:
        L += ["## Table 4, feasible rule (s01)", "", "| Rank | By posterior mean | P(meets spec) | By 10th percentile | Entropy |",
              "|---|---|---|---|---|"]
        for r in t4[t4.rule == "feasible"].itertuples(index=False):
            L.append(f"| {r.rank} | {r.mean_comp} | {r.mean_P_meets_spec:.2f} | {r.lcb_comp} | {r.lcb_entropy:.3f} |")
        L.append("")
    ex = rd("extrapolation_in_shortlists.csv")
    if ex is not None:
        L += ["## Reviewer comment 7 (s01)", "", md(ex), ""]

    s2 = rd("sigma_m_empirical.json")
    ems = rd("empirical_mass_summary.csv")
    if s2:
        L += ["## Empirical effective-mass dispersion (s02)", ""]
        if ems is not None:
            L += [md(ems.round(3)), ""]
        L += ["Recommendation:", "", "```", json.dumps(s2.get("recommendation", {}), indent=1), "```", ""]
    sw = rd("sigma_sweep.csv")
    if sw is not None:
        cols = ["sigma_ln_m", "rule", "kendall_tau", "top10_retention_pct", "resolved_0.95_pct", "tied_pct",
                "mean_vs_lcb_overlap"]
        L += ["## Sigma sweep (s03, reviewer comment 8)", "", md(sw[cols].round(3)), ""]
    mc = rd("mass_correlation_sweep.csv")
    if mc is not None:
        L += ["### Common vs material-specific mass error (s03)", "",
              md(mc[["sigma_ln_m", "rho_common", "sigma_material_specific", "kendall_tau", "resolved_0.95_pct",
                     "top10_retention_pct"]].round(3)), ""]
    tr = rd("transport_regime_revised.csv")
    if tr is not None:
        L += ["## Transport regime with scattering prefactor (s04, reviewer comment 4)", "",
              md(tr[["sigma_A_known", "sigma_A_uncertain", "regime", "B_median", "spread_median_dec", "kendall_tau",
                     "resolved_0.95_pct"]].round(3)), ""]
    sa = rd("sigma_A_grounded.json")
    if sa:
        L += ["Grounded scattering prefactor (Ha and Giustino 2024, aiBTE mobilities):", "", "```",
              json.dumps(sa, indent=1), "```", ""]
    so = rd("sobol_revised_summary.csv")
    if so is not None:
        top = so.sort_values("ST_median", ascending=False).groupby(["regime", "design", "fom"]).head(2)
        L += ["## Sobol (s05)", "", md(top.round(3)), ""]
    v = rd("table3_revised_draft.csv")
    if v is not None:
        keep = [c for c in ("row_id", "transport_class", "contact", "I_ON_pub", "ratio_submitted", "ratio_gate_matched",
                            "ratio_primary", "g_v_primary", "SS_model", "SS_model_primary",
                            "SS_ref", "ratio_C_it0", "ratio_SS_matched", "ratio_ptype_EOT_min", "ratio_ptype_EOT_max",
                            "ratio_ptype_gate_matched_EOT_mid")
                if c in v.columns]
        L += ["## Validation (s06, reviewer comments 1 and 3)", "", md(v[keep].round(2)), ""]
    vr = rd("valley_ranking_impact.csv")
    if vr is not None:
        cols = [c for c in ("variant", "tau_central_vs_g2", "tau_central_vs_submitted", "top10_overlap", "top30_overlap",
                            "n_feasible", "kendall_tau", "resolved_0.95_pct", "top10_retention_pct") if c in vr.columns]
        L += ["## Valley degeneracy (s07, reviewer comment 2)", "", md(vr[cols].round(3)), ""]
    sd = rd("sigma_delta.json")
    fb = rd("fullband_comparison.csv")
    L += ["## Full-band benchmark against Klinkert et al. 2020 (s08)", ""]
    if fb is not None:
        L += [md(fb[fb["mass"] == "harmonic"][["formula", "carrier", "gate", "I_ON_ref", "I_ON_model", "ln_ratio",
                                                "residual"]].round(3)), ""]
    if sd:
        L += [md(pd.DataFrame(sd["by_corner"]).round(3)), "",
              f"sigma_delta (to s09) = {sd['sigma_delta']:.3f}; harmonic: {sd['harmonic']}; best-direction: {sd['best-dir']}", ""]
        if sd.get("dg_over_sg"):
            L += ["DG/SG ratio, model vs Klinkert:", "", md(pd.DataFrame(sd["dg_over_sg"]).round(3)), ""]
    else:
        L += ["Not run.", ""]
    for name, title in (("model_form_parameters.csv", "Model-form parameters (s09)"),
                        ("model_discrepancy.csv", "Model discrepancy term (s09)"),
                        ("permittivity_check.csv", "Permittivity check (s09)"),
                        ("band_edge_subset_metrics.csv", "Band-edge reliability: rank stability by subset (s12)"),
                        ("band_edge_top10.csv", "Band-edge reliability: top 10 per subset (s12)")):
        d = rd(name)
        if d is not None:
            L += [f"## {title}", "", md(d.round(3)), ""]
    tp = C.OUT_TABLES / "top_tier_spread.json"
    if tp.exists():
        tt = json.loads(tp.read_text())
        L += ["## Top-tier spread vs model discrepancy (s09, r1.3.2)", "",
              f"Top 30 by posterior mean I_ON (feasible rule, {tt['n_materials']} materials): ln range "
              f"{tt['top30_ln_range']:.3f}, SD {tt['top30_ln_sd']:.3f}, largest adjacent gap "
              f"{tt['top30_max_adjacent_gap']:.3f}; top 10 ln range {tt['top10_ln_range']:.3f}. "
              f"SD of ln I_ON over the {tt['n_feasible_P050']} materials with P(meets spec) >= 0.5: "
              f"{tt['feasible_ln_sd']:.3f}.", "",
              md(pd.DataFrame([dict(basis=b, sigma_delta=round(s, 3),
                                    adjacent_gaps_below=tt["adjacent_gaps_below_sigma_delta"][b])
                               for b, s in tt["sigma_delta"].items()])), ""]
    # ---- tag tally from the latest run of every stage log
    tally, flagged = [], []
    for lp in sorted(C.OUT_LOGS.glob("s[0-9][0-9]*_*.log")):
        if lp.stem.startswith("s11"):
            continue
        txt = lp.read_text(encoding="utf-8").split("=" * 78)[-1].splitlines()
        msgs = [x.split(" | ", 1)[-1].lstrip() for x in txt]
        n = {t: sum(m_.startswith(f"[{t}]") for m_ in msgs) for t in ("PASS", "WARN", "FAIL")}
        done = any(x.rstrip().endswith("DONE") for x in txt)
        tally.append(dict(stage=lp.stem, completed=done, **n))
        flagged += [f"- {lp.stem.split('_')[0]} {m_.strip()}" for m_ in msgs if m_.startswith(("[WARN]", "[FAIL]"))]
    T_ = pd.DataFrame(tally)
    L += ["## Verification tags (latest run of each stage)", "", md(T_) if len(T_) else "no logs", ""]
    if flagged:
        L += ["Every [WARN] and [FAIL]:", ""] + flagged + [""]
    (C.OUT / "REVISION_RESULTS.md").write_text("\n".join(L))
    log.info(f"written {C.OUT / 'REVISION_RESULTS.md'}")
    log.info("---- REVISION_RESULTS.md (full text follows) ----")
    for line in L:
        log.info("    " + line)
    if len(T_):
        missing = sorted(({f"s{i:02d}" for i in range(11)} | {"s00v"}) - {t.split("_")[0] for t in T_.stage})
        check(log, not missing, "logs found for every stage s00, s00v, s01 to s10" + (f" (missing: {missing})" if missing else ""),
              warn_only=True)
        nd = T_[~T_.completed].stage.tolist()
        check(log, not nd, "every stage's latest run completed" + (f" (not completed: {nd})" if nd else ""))
        check(log, int(T_.FAIL.sum()) == 0, f"no [FAIL] in any stage ({int(T_.FAIL.sum())} found)")
    return finish(log, "s11")


if __name__ == "__main__":
    sys.exit(main())
