"""
s13  Manuscript versions of Figures 3, 5 and 6 (r1.3), redrawn from the tables of s01, s04 and s12.

Why
  Figure 3 (s01) plots I_ON against I_ON/I_OFF. With I_OFF fixed at 100 nA/um, every feasible material has
  I_ON/I_OFF = I_ON / (0.1 uA/um), so the feasible points form a line and the figure carries one dimension.
  Revised: I_ON against the calibrated band gap, which shows the ambipolar feasibility boundary, the
  shortlist and the conduction masses that fail the k.p test of s12.
  Figure 5b (s01): the top-30 histogram is drawn in counts next to 754 materials and is hard to see.
  Revised: both distributions as normalised step histograms.
  Figure 6b (s04): the legend covers the data. Revised: legend below the panels.
  Nothing is recomputed; the numbers are those of the stage tables.

Inputs (OUT/tables): central_feasibility.csv, per_material_feasible.csv, dominance_feasible.csv,
transport_regime_revised.csv, band_edge_reliability.csv (s12, optional)
Figures (OUT/figures): fig3_v2_ion_vs_gap, fig5_v2_dominance_entropy, fig6_v2_transport_regime
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.common import get_logger, plot_setup, save_fig, check, finish

CM = 1 / 2.54


def main():
    log = get_logger("s13_figure_revisions")
    T = C.OUT_TABLES
    need = ["central_feasibility.csv", "per_material_feasible.csv", "dominance_feasible.csv",
            "transport_regime_revised.csv"]
    miss = [f for f in need if not (T / f).exists()]
    if miss:
        check(log, False, f"missing stage tables {miss}: run s01 and s04 first")
        return finish(log, "s13")
    plt = plot_setup()
    cen = pd.read_csv(T / "central_feasibility.csv")
    be = T / "band_edge_reliability.csv"
    kp = set()
    if be.exists():
        B = pd.read_csv(be)
        kp = set(B.loc[B.flag_kp.astype(bool), "uid"])

    # ---------------------------------------------------------------- Figure 3 v2
    fig, ax = plt.subplots(figsize=(8.9 * CM, 7.0 * CM))
    f = cen.feasible_central.astype(bool).to_numpy()
    top = (cen.rank_central_feasible <= 30).to_numpy() & f
    flag = cen.uid.isin(kp).to_numpy()
    ax.scatter(cen.E_mean_eV[f], cen.I_ON_uA_um[f], s=4, c="0.6", lw=0, label="meets $I_\\mathrm{OFF}$ spec")
    ax.scatter(cen.E_mean_eV[~f], cen.I_ON_uA_um[~f], s=9, marker="x", c="C3", lw=0.6,
               label=f"misses $I_\\mathrm{{OFF}}$ spec (n = {int((~f).sum())})")
    ax.scatter(cen.E_mean_eV[top], cen.I_ON_uA_um[top], s=14, facecolors="none", edgecolors="C0", lw=0.7,
               label="top 30, feasible rule")
    if flag.any():
        ax.scatter(cen.E_mean_eV[flag], cen.I_ON_uA_um[flag], s=26, marker="D", facecolors="none",
                   edgecolors="k", lw=0.7, label="$m_c$ too light for $E_\\mathrm{g}$ (k$\\cdot$p test)")
        for r in cen[flag].itertuples():
            ax.annotate(r.comp_key.replace("1", ""), (r.E_mean_eV, r.I_ON_uA_um), xytext=(4, 2),
                        textcoords="offset points", fontsize=6)
    ax.set(yscale="log", xlabel="Calibrated band gap $E_\\mathrm{g}$ (eV)",
           ylabel="$I_\\mathrm{ON}$ ($\\mu$A $\\mu$m$^{-1}$)")
    ax.legend(loc="lower right", fontsize=6.3)
    fig.tight_layout(pad=0.4)
    save_fig(fig, "fig3_v2_ion_vs_gap", log)

    # ---------------------------------------------------------------- Figure 5 v2
    dom = pd.read_csv(T / "dominance_feasible.csv", index_col=0)
    pm = pd.read_csv(T / "per_material_feasible.csv")
    sel = set(dom.index)
    fig, axs = plt.subplots(1, 2, figsize=(16.0 * CM, 6.2 * CM), gridspec_kw=dict(width_ratios=[1.05, 1]))
    im = axs[0].imshow(dom.to_numpy(), cmap="RdBu_r", vmin=0, vmax=1)
    axs[0].set(xlabel="material $B$ (rank)", ylabel="material $A$ (rank)")
    ticks = [0, 9, 19, 29]
    axs[0].set_xticks(ticks); axs[0].set_xticklabels([t + 1 for t in ticks])
    axs[0].set_yticks(ticks); axs[0].set_yticklabels([t + 1 for t in ticks])
    cb = fig.colorbar(im, ax=axs[0], fraction=0.046, pad=0.03)
    cb.set_label("$P(I_\\mathrm{ON}^A > I_\\mathrm{ON}^B)$")
    bins = np.linspace(0, 1, 41)
    e_all, e_top = pm.rank_entropy.to_numpy(), pm.loc[pm.uid.isin(sel), "rank_entropy"].to_numpy()
    axs[1].hist(e_all, bins=bins, density=True, histtype="stepfilled", color="0.8", label=f"all ({len(e_all)})")
    axs[1].hist(e_top, bins=bins, density=True, histtype="step", color="C0", lw=1.1, label=f"top 30")
    axs[1].axvline(np.median(e_all), color="0.4", ls=":", lw=0.8)
    axs[1].axvline(np.median(e_top), color="C0", ls=":", lw=0.8)
    axs[1].set(xlabel="Normalised rank entropy", ylabel="Probability density", xlim=(0, 1))
    axs[1].legend(loc="upper left")
    for a, l in zip(axs, "ab"):
        a.text(-0.2, 1.04, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="top")
    fig.tight_layout(pad=0.4)
    save_fig(fig, "fig5_v2_dominance_entropy", log)

    # ---------------------------------------------------------------- Figure 6 v2
    res = pd.read_csv(T / "transport_regime_revised.csv")
    configs = list(dict.fromkeys(zip(res.sigma_A_known, res.sigma_A_uncertain)))
    styles = (dict(color="k", marker="o"), dict(color="0.5", marker="^", ls=":"), dict(color="C1", marker="s"),
              dict(color="C3", marker="D"), dict(color="C2", marker="v"), dict(color="C4", marker="P", ls="--"))
    fig, axs = plt.subplots(1, 2, figsize=(16.0 * CM, 6.4 * CM))
    base = res[(res.sigma_A_known == 0) & (res.sigma_A_uncertain == 0)].sort_values("B_median")
    axs[0].plot(base.B_median, base.spread_median_dec, "o-", ms=3, color="C0")
    axs[0].set(xlabel="Ballisticity $B$",
               ylabel="median $\\pm1\\sigma$ spread of $\\log_{10} I_\\mathrm{ON}$ (dec)")
    for (a, b), sty in zip(configs, styles):
        s = res[(res.sigma_A_known == a) & (res.sigma_A_uncertain == b)].sort_values("B_median")
        axs[1].plot(s.B_median, s.kendall_tau, ms=3, label=f"$\\sigma_A$: known {a:g}, uncertain {b:g}", **sty)
    axs[1].set(xlabel="Ballisticity $B$", ylabel="Kendall $\\tau_b$ vs reference ranking")
    for a, l in zip(axs, "ab"):
        a.text(-0.16, 1.06, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="top")
    h, lab = axs[1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=3, fontsize=6.5, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(pad=0.4, rect=(0, 0.12, 1, 1))
    save_fig(fig, "fig6_v2_transport_regime", log)

    ok = all((C.OUT_FIGS / f"{n}.pdf").exists() for n in ("fig3_v2_ion_vs_gap", "fig5_v2_dominance_entropy",
                                                           "fig6_v2_transport_regime"))
    check(log, ok, "revised Figures 3, 5 and 6 written (fig3_v2_ion_vs_gap, fig5_v2_dominance_entropy, "
          "fig6_v2_transport_regime)")
    check(log, be.exists(), f"band-edge flags from s12: {len(kp)} k.p-flagged materials, {int(flag.sum())} of them in this "
          f"material set and drawn in Figure 3" + ("" if flag.any() else " (set aside by --bandedge kp; the 754-material "
          "version of the figure shows them)"), warn_only=True)
    feas_on = cen.loc[cen.feasible_central.astype(bool), "on_off"] / cen.loc[cen.feasible_central.astype(bool), "I_ON_uA_um"]
    log.info(f"why Figure 3 changed: for feasible materials I_ON/I_OFF divided by I_ON is constant "
             f"({feas_on.min():.4g} to {feas_on.max():.4g} per uA/um), so the original axes carry one dimension")
    return finish(log, "s13")


if __name__ == "__main__":
    sys.exit(main())
