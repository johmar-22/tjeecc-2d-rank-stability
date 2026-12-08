"""
s03  Effective-mass dispersion sweep on ALL Section 5.2 quantities.

Addresses reviewer comment 8 and the assumption that mass errors are independent across
materials.

For sigma_ln_m in (0, 0.05, 0.10, 0.20, 0.30, 0.40) plus the empirical value
from s02 (if present), and for both ranking rules, report Kendall tau_b,
top-10/20 retention, the fraction of top-30 pairs resolved at each dominance
threshold, the tied fraction, rank entropy and the mean-vs-lower-bound overlap.

Second part: at sigma_ln_m = 0.20 (and the empirical value) split the mass
error into a common part (identical shift for every material in a draw, which
cannot reorder) and a material-specific part, rho_common in (0, 0.5, 0.9).
rho = 0 is the submitted assumption and is the worst case for ranking.

Outputs: OUT/tables/sigma_sweep.csv, mass_correlation_sweep.csv
Figure : OUT/figures/fig_sigma_sweep_rank_metrics
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import numpy as np
import pandas as pd

from rev import config as C
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, plot_setup, save_fig, Timer, check, show, finish)


def main():
    log = get_logger("s03_sigma_sweep")
    D = load_inputs()
    o = central(D)
    I0, feas0 = o["I_ON"].ravel(), o["feasible"].ravel()
    NS = C.NS_SWEEP

    sigmas = list(C.SIGMA_GRID)
    emp_path = C.OUT_TABLES / "sigma_m_empirical.json"
    s_emp = None
    if emp_path.exists():
        s_emp = json.loads(emp_path.read_text())["recommendation"]["sigma_ln_m_empirical"]
        if all(abs(s_emp - s) > 1e-9 for s in sigmas):
            sigmas.append(s_emp)
        log.info(f"empirical sigma_ln_m from s02 = {s_emp} (added to the sweep)")
    sigmas = sorted(sigmas)

    rows = []
    for sig in sigmas:
        rng = np.random.default_rng(C.SEED + int(round(sig * 1000)))
        with Timer(log, f"sigma {sig:.3f}"):
            f = draw_factors(D, rng, NS, sig)
            I, feas = propagate(D, f)
        for rule in ("submitted", "feasible"):
            m, _ = all_metrics(apply_rule(I, feas, rule), apply_rule(I0, feas0, rule), NS)
            rows.append(dict(sigma_ln_m=sig, rule=rule, is_empirical=(s_emp is not None and sig == s_emp), **m))
            log.info(f"  sigma={sig:.3f} {rule:<9} tau={m['kendall_tau']:.3f} "
                     f"top10={m['top10_retention_pct']:.1f}% resolved95={m['resolved_0.95_pct']:.1f}% "
                     f"tied={m['tied_pct']:.1f}% overlap={m['mean_vs_lcb_overlap']}/10")
    sw = pd.DataFrame(rows)
    sw.to_csv(C.OUT_TABLES / "sigma_sweep.csv", index=False)
    cols = ["sigma_ln_m", "rule", "is_empirical", "kendall_tau", "top10_retention_pct", "resolved_0.95_pct",
            "tied_pct", "entropy_median_top30", "mean_vs_lcb_overlap"]
    show(log, sw[cols], "sigma_ln_m sweep: rank-stability metrics under both ranking rules")
    for rule in ("submitted", "feasible"):
        t = sw[sw.rule == rule].sort_values("sigma_ln_m").kendall_tau.to_numpy()
        check(log, np.all(np.diff(t) <= 0.01), f"{rule} rule: Kendall tau non-increasing in sigma_ln_m "
              f"({' > '.join(f'{v:.3f}' for v in t)})")
    s1p = C.OUT_TABLES / "s01_metrics.json"
    if s1p.exists():
        t01 = json.loads(s1p.read_text())["results"]["feasible"]["kendall_tau"]
        t03 = float(sw[(sw.rule == "feasible") & (np.isclose(sw.sigma_ln_m, 0.20))].kendall_tau.iloc[0])
        check(log, abs(t01 - t03) < 0.02, f"sigma 0.20 feasible tau: s03 {t03:.3f} vs s01 {t01:.3f} "
              f"(independent draws, |diff| = {abs(t01 - t03):.3f} < 0.02)")
    if s_emp is not None:
        r = sw[(sw.rule == "feasible") & sw.is_empirical].iloc[0]
        log.info(f"at the empirical sigma_ln_m = {s_emp}: tau = {r.kendall_tau:.3f}, top-10 retention = "
                 f"{r.top10_retention_pct:.1f}%, resolved(0.95) = {r['resolved_0.95_pct']:.1f}%")

    # ---------------------------------------------------------------- common vs specific
    rows = []
    for sig in sorted({0.20} | ({s_emp} if s_emp else set())):
        for rho in (0.0, 0.5, 0.9):
            rng = np.random.default_rng(C.SEED + 7 + int(round(sig * 1000)))
            f = draw_factors(D, rng, NS, sig, rho_common=rho)
            I, feas = propagate(D, f)
            m, _ = all_metrics(apply_rule(I, feas, "feasible"), apply_rule(I0, feas0, "feasible"), NS)
            rows.append(dict(sigma_ln_m=sig, rho_common=rho,
                             sigma_material_specific=sig * np.sqrt(1 - rho), **m))
            log.info(f"  sigma={sig:.3f} rho={rho:.1f} tau={m['kendall_tau']:.3f} "
                     f"resolved95={m['resolved_0.95_pct']:.1f}% top10={m['top10_retention_pct']:.1f}%")
    MC = pd.DataFrame(rows)
    MC.to_csv(C.OUT_TABLES / "mass_correlation_sweep.csv", index=False)
    show(log, MC[["sigma_ln_m", "rho_common", "sigma_material_specific", "kendall_tau", "top10_retention_pct",
                  "resolved_0.95_pct"]], "common vs material-specific mass error (feasible rule)")
    for sig, g in MC.groupby("sigma_ln_m"):
        t = g.sort_values("rho_common").kendall_tau.to_numpy()
        check(log, np.all(np.diff(t) >= -0.01), f"sigma {sig:.3f}: tau rises as more of the error is common "
              f"(rho 0/0.5/0.9: {' < '.join(f'{v:.3f}' for v in t)}): only the material-specific part reorders")

    # ---------------------------------------------------------------- figure
    plt = plot_setup()
    CM = 1 / 2.54
    fig, axs = plt.subplots(2, 2, figsize=(16.0 * CM, 10.5 * CM), sharex=True)
    panels = [("kendall_tau", "Kendall $\\tau_b$"), ("top10_retention_pct", "Top-10 retention (%)"),
              ("resolved_0.95_pct", "Top-30 pairs with $P>0.95$ (%)"), ("tied_pct", "Top-30 pairs tied (%)")]
    for ax, (col, lab), letter in zip(axs.ravel(), panels, "abcd"):
        for rule, sty in (("submitted", dict(color="0.5", marker="s", ls="--")),
                          ("feasible", dict(color="C0", marker="o", ls="-"))):
            s = sw[sw.rule == rule]
            ax.plot(s.sigma_ln_m, s[col], ms=3.2, label=rule, **sty)
        if s_emp is not None:
            ax.axvline(s_emp, color="C3", lw=0.7, ls=":")
        ax.set_ylabel(lab)
        ax.text(-0.2, 1.05, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    for ax in axs[1]:
        ax.set_xlabel("$\\sigma_{\\ln m}$")
    axs[0, 0].legend(loc="lower left")
    fig.tight_layout(pad=0.4, w_pad=2.5)
    save_fig(fig, "fig_sigma_sweep_rank_metrics", log)
    return finish(log, "s03")


if __name__ == "__main__":
    sys.exit(main())
