"""
s01  Off-current feasibility and the Section 5.2 rank-stability statistics.

Addresses reviewer comments 6 and 7.

The submitted ranking uses I_ON even when the 100 nA/um off-current
specification is unreachable (the ambipolar floor is higher). Such a device is
not comparable at a common off-current, and its reported I_ON rises as its band
gap falls. Two ranking rules are evaluated on the SAME Monte Carlo draws:

  submitted : I_ON as published
  feasible  : a draw (or central value) that misses the specification has I_ON = 0

Everything is reported for both, so the response letter can state exactly
what changed and why. The random sequence is the one of cell13, so the
'submitted' column reproduces the published numbers.

Outputs (OUT/tables): central_feasibility.csv, rank_stability_summary.csv,
table4_revised.csv, dominance_<rule>.csv, per_material_<rule>.csv,
extrapolation_in_shortlists.csv, s01_metrics.json
Figures (OUT/figures): fig3_revised_ion_onoff, fig5_revised_dominance_entropy
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, near_tie, save_json, plot_setup, save_fig, Timer,
                        check, show, finish, WARN, PASS)

RULES = ("submitted", "feasible")


def main():
    log = get_logger("s01_feasibility_rank_stability")
    D = load_inputs()
    par, ext, n = D["par"], D["ext"], D["n"]

    # ---------------------------------------------------------------- central
    if D["excluded"]:
        log.info(f"material set: {n} materials; set aside (conduction mass too light for its gap, s12): {D['excluded']}")
    o = central(D)
    I0, feas0 = o["I_ON"].ravel(), o["feasible"].ravel()
    cen = pd.DataFrame({
        "uid": par["uid"], "comp_key": par["comp_key"], "E_mean_eV": par["E_mean"],
        "I_ON_uA_um": I0, "I_OFF_uA_um": o["I_OFF"].ravel(), "on_off": o["on_off"].ravel(),
        "feasible_central": feas0, "gap_sensitive_census": D["gap_sensitive"]})
    cen = cen.merge(ext, on="uid", how="left")
    cen["rank_central_submitted"] = (-I0).argsort().argsort() + 1
    cen["rank_central_feasible"] = (-apply_rule(I0, feas0, "feasible")).argsort().argsort() + 1
    n_inf = int((~feas0).sum())
    check(log, n_inf == 0, (f"all {n} materials reach I_OFF = 100 nA/um at central values" if n_inf == 0 else
          f"{n_inf} of {n} materials CANNOT reach I_OFF = 100 nA/um at central values (ambipolar leakage); "
          "the submitted ranking still scored them by I_ON"), warn_only=True)
    top10 = np.argsort(-I0)[:10]
    bad10 = par["comp_key"].to_numpy()[top10][~feas0[top10]]
    check(log, len(bad10) == 0, ("every material of the submitted central top 10 meets the off-current spec"
          if len(bad10) == 0 else f"{len(bad10)} of the submitted central top 10 do NOT meet the off-current spec: "
          f"{list(bad10)}"), warn_only=True)
    inf_tab = cen.loc[~feas0, ["comp_key", "uid", "E_mean_eV", "I_ON_uA_um", "I_OFF_uA_um", "on_off",
                               "rank_central_submitted"]].sort_values("rank_central_submitted")
    show(log, inf_tab, "materials that cannot meet the off-current specification (central values)")

    # ---------------------------------------------------------------- Monte Carlo (cell13 sequence)
    NS = C.NS_MAIN
    rng = np.random.default_rng(C.SEED)
    lm64 = rng.normal(0.0, C.SIG_LN_M, (n, 64)); le64 = rng.normal(0.0, C.SIG_LN_EPS, (n, 64))
    gs64 = rng.choice(D["Ep"].shape[1], 64, replace=False)
    with Timer(log, f"propagate {n} x {NS}"):
        f = draw_factors(D, rng, NS, C.SIG_LN_M)
        I, feas = propagate(D, f)
    I64, feas64 = propagate(D, dict(lm=lm64, le=le64, gs=gs64))
    P_feas = feas.mean(axis=1)
    cen["P_meets_spec"] = P_feas
    cen.to_csv(C.OUT_TABLES / "central_feasibility.csv", index=False)

    summary, table4, results = [], [], {}
    for rule in RULES:
        ref = apply_rule(I0, feas0, rule)
        F = apply_rule(I, feas, rule)
        m, x = all_metrics(F, ref, NS)
        m.update({f"neartie_{k}": v for k, v in near_tie(ref, apply_rule(I64, feas64, rule)).items()})
        m["n_infeasible_central"] = int((~feas0).sum())
        m["n_materials"] = int(n)
        results[rule] = m
        for k, v in m.items():
            summary.append({"rule": rule, "metric": k, "value": v})

        pd.DataFrame(x["dom"], index=par["uid"].iloc[x["sel"]], columns=par["uid"].iloc[x["sel"]]
                     ).to_csv(C.OUT_TABLES / f"dominance_{rule}.csv")
        pm = cen[["uid", "comp_key", "E_mean_eV", "P_meets_spec", "mahalanobis", "beyond_mahal95",
                  "in_anchor_box", "has_gw_anchor"]].copy()
        pm["mean_I_ON"], pm["p10_I_ON"] = x["mean"], x["lcb"]
        pm["rank_entropy"], pm["rank_mean"] = x["ent"], x["rank_mean"]
        pm.to_csv(C.OUT_TABLES / f"per_material_{rule}.csv", index=False)

        for r in range(10):
            a, b = x["top_mean"][r], x["top_lcb"][r]
            table4.append({"rule": rule, "rank": r + 1,
                           "mean_comp": par["comp_key"].iloc[a], "mean_I_ON": x["mean"][a],
                           "mean_P_meets_spec": P_feas[a], "mean_E_g": par["E_mean"].iloc[a],
                           "mean_mahalanobis": ext["mahalanobis"].iloc[a],
                           "mean_beyond95": bool(ext["beyond_mahal95"].iloc[a]),
                           "mean_in_box": bool(ext["in_anchor_box"].iloc[a]),
                           "lcb_comp": par["comp_key"].iloc[b], "lcb_I_ON_p10": x["lcb"][b],
                           "lcb_P_meets_spec": P_feas[b], "lcb_entropy": x["ent"][b],
                           "lcb_mahalanobis": ext["mahalanobis"].iloc[b],
                           "lcb_beyond95": bool(ext["beyond_mahal95"].iloc[b]),
                           "lcb_in_box": bool(ext["in_anchor_box"].iloc[b])})
        if rule == "feasible":
            F_fig, x_fig = F, x

    pd.DataFrame(summary).to_csv(C.OUT_TABLES / "rank_stability_summary.csv", index=False)
    cmp_ = pd.DataFrame({r: results[r] for r in RULES}).reset_index().rename(columns={"index": "metric"})
    show(log, cmp_, "Section 5.2 statistics: submitted vs feasible ranking rule")
    if NS == 2000 and not C.QUICK:
        a = results["submitted"]
        got = dict(resolved_095=round(a["resolved_0.95_pct"], 1), tied=round(a["tied_pct"], 1),
                   entropy_all=round(a["entropy_median_all"], 3), entropy_top30=round(a["entropy_median_top30"], 3),
                   lcb_overlap=a["mean_vs_lcb_overlap"])
        if C.GATE_IS_SUBMITTED:
            check(log, got == C.PUBLISHED, f"submitted rule reproduces the published Section 5.2 numbers {got}")
        else:
            show(log, pd.DataFrame([dict(source="published (single-gate form)", **C.PUBLISHED),
                                    dict(source=f"this run, submitted rule, gate = {C.GATE}", **got)]),
                 "Section 5.2 statistics: published vs this run (differences are expected: gate changed)")
    b = results["feasible"]
    check(log, b["neartie_sep_10_11_pct"] > 0.5 * b["neartie_median_rel_sigma_pct"],
          (f"feasible rule: rank-10/11 separation ({b['neartie_sep_10_11_pct']:.2f}%) exceeds half the median "
           f"per-material sigma ({b['neartie_median_rel_sigma_pct']:.2f}%)")
          if b["neartie_sep_10_11_pct"] > 0.5 * b["neartie_median_rel_sigma_pct"] else
          (f"feasible rule: ranks 10 and 11 are a NEAR-TIE (separation {b['neartie_sep_10_11_pct']:.2f}% vs median "
           f"per-material sigma {b['neartie_median_rel_sigma_pct']:.2f}%); top-10 retention partly measures this tie, "
           "report top-20 retention or the dominance probabilities alongside it"),
          warn_only=True)
    t4 = pd.DataFrame(table4)
    t4.to_csv(C.OUT_TABLES / "table4_revised.csv", index=False)
    for rule in RULES:
        show(log, t4[t4.rule == rule].drop(columns="rule"), f"Table 4 revised, rule = {rule}")

    # ---------------------------------------------------------------- comment 7
    rows = []
    for label, idx in (("Fig5 top30 central, submitted", np.argsort(-I0)[:30]),
                       ("Fig5 top30 central, feasible", np.argsort(-apply_rule(I0, feas0, "feasible"))[:30])):
        sub = cen.iloc[idx]
        rows.append({"set": label, "n_beyond_mahal95": int(sub["beyond_mahal95"].sum()),
                     "n_outside_box": int((~sub["in_anchor_box"].astype(bool)).sum()),
                     "n_anchored": int(sub["has_gw_anchor"].astype(bool).sum()),
                     "beyond95": ";".join(sub.loc[sub["beyond_mahal95"], "comp_key"]),
                     "outside_box": ";".join(sub.loc[~sub["in_anchor_box"].astype(bool), "comp_key"])})
    for rule in RULES:
        s = t4[t4.rule == rule]
        for col in ("mean", "lcb"):
            rows.append({"set": f"Table4 {col} column, {rule}",
                         "n_beyond_mahal95": int(s[f"{col}_beyond95"].sum()),
                         "n_outside_box": int((~s[f"{col}_in_box"]).sum()),
                         "beyond95": ";".join(s.loc[s[f"{col}_beyond95"], f"{col}_comp"]),
                         "outside_box": ";".join(s.loc[~s[f"{col}_in_box"], f"{col}_comp"])})
    ex = pd.DataFrame(rows)
    ex.to_csv(C.OUT_TABLES / "extrapolation_in_shortlists.csv", index=False)
    log.info(f"Mahalanobis 95th-percentile threshold d = {D['mahal_thr']:.3f}; non-anchored materials "
             f"beyond it: {100*D['frac_beyond_1085']:.1f}% of {D['n_nonanchor_1085']} (1085 set), "
             f"{int(cen['beyond_mahal95'].sum())} of the {n}")
    show(log, ex, "reviewer comment 7: extrapolated materials in the shortlists")
    fe = ex[ex.set.str.contains("feasible")]
    _ok = int(fe.n_beyond_mahal95.sum()) == 0 and int(fe.n_outside_box.sum()) == 0
    # r1.4.1: the message now names what was found instead of repeating the pass text when the check warns
    _found = "; ".join(f"{r.set}: beyond the contour [{r.beyond95 if isinstance(r.beyond95, str) else ''}], outside "
                       f"the box [{r.outside_box if isinstance(r.outside_box, str) else ''}]"
                       for r in fe.itertuples() if r.n_beyond_mahal95 or r.n_outside_box)
    check(log, _ok, "feasible-rule shortlists contain no extrapolated material (Mahalanobis or bounding box)" if _ok
          else f"feasible-rule shortlists contain extrapolated materials (report them): {_found}", warn_only=True)

    save_json(dict(results=results, NS=NS, mahal_threshold=D["mahal_thr"]), C.OUT_TABLES / "s01_metrics.json")

    # ---------------------------------------------------------------- figures
    plt = plot_setup()
    CM = 1 / 2.54
    # Figure 3 revised
    fig, ax = plt.subplots(figsize=(8.9 * CM, 7.0 * CM))
    oo = o["on_off"].ravel()
    ax.scatter(oo[feas0], I0[feas0], s=4, c="0.6", lw=0, label="meets $I_\\mathrm{OFF}$ spec")
    ax.scatter(oo[~feas0], I0[~feas0], s=9, marker="x", c="C3", lw=0.6,
               label=f"misses $I_\\mathrm{{OFF}}$ spec (n = {int((~feas0).sum())})")
    topf = np.argsort(-apply_rule(I0, feas0, "feasible"))[:30]
    ax.scatter(oo[topf], I0[topf], s=12, facecolors="none", edgecolors="C0", lw=0.7,
               label="top 30, feasible rule")
    bey = cen["beyond_mahal95"].to_numpy(bool)
    ax.scatter(oo[bey], I0[bey], s=22, facecolors="none", edgecolors="C2", lw=0.5,
               label="beyond 95% Mahalanobis contour")
    ax.set(xscale="log", yscale="log", xlabel="$I_\\mathrm{ON}/I_\\mathrm{OFF}$",
           ylabel="$I_\\mathrm{ON}$ ($\\mu$A $\\mu$m$^{-1}$)")
    ax.legend(loc="lower left", fontsize=6.5)
    fig.tight_layout(pad=0.4)
    save_fig(fig, "fig3_revised_ion_onoff", log)

    # Figure 5 revised (feasible rule)
    fig, axs = plt.subplots(1, 2, figsize=(16.0 * CM, 6.2 * CM), gridspec_kw=dict(width_ratios=[1.05, 1]))
    im = axs[0].imshow(x_fig["dom"], cmap="RdBu_r", vmin=0, vmax=1)
    axs[0].set(xlabel="material $B$ (rank)", ylabel="material $A$ (rank)")
    ticks = [0, 9, 19, 29]
    axs[0].set_xticks(ticks); axs[0].set_xticklabels([t + 1 for t in ticks])
    axs[0].set_yticks(ticks); axs[0].set_yticklabels([t + 1 for t in ticks])
    cb = fig.colorbar(im, ax=axs[0], fraction=0.046, pad=0.03)
    cb.set_label("$P(I_\\mathrm{ON}^A > I_\\mathrm{ON}^B)$")
    ent = x_fig["ent"]
    axs[1].hist(ent, bins=40, color="0.55", label="all materials")
    axs[1].hist(ent[x_fig["sel"]], bins=40, color="C0", label="top 30")
    axs[1].set(xlabel="Normalised rank entropy", ylabel="Number of materials")
    axs[1].legend(loc="upper left")
    for a, l in zip(axs, "ab"):
        a.text(-0.2, 1.04, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="top")
    fig.tight_layout(pad=0.4)
    save_fig(fig, "fig5_revised_dominance_entropy", log)
    PASS(log, "figures written: fig3_revised_ion_onoff, fig5_revised_dominance_entropy")
    return finish(log, "s01")


if __name__ == "__main__":
    sys.exit(main())
