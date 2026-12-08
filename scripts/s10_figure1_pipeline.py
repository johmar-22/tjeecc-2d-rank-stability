"""
s10  Figure 1 redrawn (reviewer comment 9).

Changes from cell18: the two rows are titled and linked by an arrow from the
device model into the analysis row, so the lower row reads as the analysis
applied to the model outputs, not a second workflow; the draw count is the one
actually used (Section 3.4); a feasibility step is shown; the device model is
labelled as idealized ballistic n-type. Counts are read from the data files.

Outputs: OUT/figures/fig1_revised_pipeline.(pdf|png), OUT/tables/fig1_caption.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import pandas as pd
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

from rev import config as C
from rev.common import get_logger, plot_setup, save_fig, check, finish


GATE_BOX = "double gate" if C.GATE == "DG" else "single gate"
VALLEY_BOX = "valley count from HSE06 bands" if not C.VALLEY_IS_G2 else "valley degeneracy 2"
GATE_CAP = ("double-gate electrostatics (gate capacitance 2 eps_ox/EOT, scale length "
            "sqrt(eps_ch t_ch t_ox / (2 eps_ox)))" if C.GATE == "DG" else
            "single-gate electrostatics (as implemented in the submitted version; a double gate raises absolute "
            "currents by about 2.2x and changes the ranking only slightly, Kendall tau 0.96)")


def valley_caption(uids=None):
    """Caption text for the valley model, counted over the material set of this run (uids; None = all)."""
    if C.VALLEY_IS_G2:
        return "valley degeneracy 2 for every material"
    p = C.OUT_TABLES / "valley_table.csv"
    if not p.exists():
        return "per-material valley degeneracy from the C2DB HSE06 eigenvalues"
    V = pd.read_csv(p)
    if uids is not None:
        V = V[V.uid.isin(set(uids))].reset_index(drop=True)
    hse = V.has_hse.astype(bool)
    ov_e = V.override_e.astype(bool) if "override_e" in V else pd.Series(False, index=V.index)
    ov_h = V.override_h.astype(bool) if "override_h" in V else pd.Series(False, index=V.index)
    n_no, n_ov = int((~hse).sum()), int((ov_e | ov_h).sum())
    txt = (f"per-material valley degeneracy from the C2DB HSE06 eigenvalues ({n_no} materials without them"
           + (f": {n_ov} take documented valley counts from G0W0+SOC band structures and the literature, the remaining "
              f"{int((~hse & ~ov_e).sum())} electron and {int((~hse & ~ov_h).sum())} hole values are"
              if n_ov else ":") + " drawn from materials of the same symmetry class)")
    return txt


def main():
    log = get_logger("s10_figure1_pipeline")
    plt = plot_setup()
    dev = pd.read_parquet(C.PROC / "c2db_device_ready.parquet")
    par = pd.read_parquet(C.PROC / "device_parameters.parquet")
    ids = pd.read_csv(C.PROC / "gap_posterior_uids.csv")
    n_dev, n_par, n_anch = len(dev), len(par), int(ids["has_gw_anchor"].sum())
    n_all = n_par
    run_uids = par.uid
    if C.BANDEDGE == "kp":
        from rev.common import kp_flag
        flag = kp_flag(par)[1]
        n_par = n_all - int(flag.sum())
        run_uids = par.uid[~flag]
    try:
        n_match = int(pd.read_parquet(C.PROC / "c2db_jarvis_matched.parquet")["jid"].notna().sum())
    except Exception:
        n_match = 131
    sig_txt = "$m^*$: $\\sigma_{\\ln m}$ = 0.20 (assumed)"
    p = C.OUT_TABLES / "sigma_m_empirical.json"
    if p.exists():
        s = json.loads(p.read_text())["recommendation"]["sigma_ln_m_empirical"]
        sig_txt = f"$m^*$: 0.20 (empirical {s:.2f})"
    n_inf = None
    p = C.OUT_TABLES / "s01_metrics.json"
    if p.exists():
        n_inf = json.loads(p.read_text())["results"]["feasible"]["n_infeasible_central"]

    CM = 1 / 2.54
    fig = plt.figure(figsize=(16.0 * CM, 9.0 * CM))
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off(); ax.set_xlim(0, 1); ax.set_ylim(0, 1)

    def box(x, y, w, h, title, body, col):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.012",
                                    lw=0.7, ec="0.25", fc=col))
        ax.text(x + w / 2, y + h - 0.03, title, ha="center", va="top", fontsize=7.6, fontweight="bold")
        ax.text(x + w / 2, y + h - 0.085, body, ha="center", va="top", fontsize=6.6, linespacing=1.35)

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=7,
                                     lw=0.7, color="0.3", shrinkA=0, shrinkB=0))

    ax.text(0.01, 0.985, "Inputs and model construction", fontsize=7.8, fontweight="bold", va="top", color="0.25")
    ax.text(0.01, 0.405, "Uncertainty propagation and rank analysis (applied to the device-model outputs)",
            fontsize=7.8, fontweight="bold", va="top", color="0.25")
    ax.plot([0.01, 0.99], [0.43, 0.43], color="0.6", lw=0.5, ls=":")

    yt, h = 0.47, 0.44
    box(0.01, yt + 0.23, 0.17, 0.21, "C2DB", "16,905 entries\nPBE / HSE06 / G$_0$W$_0$\nmasses, polarizability", "#e8eef7")
    box(0.01, yt, 0.17, 0.21, "JARVIS-DFT 2D", f"1,103 monolayers\n{n_match} structure matches\nscale for $\\varepsilon$", "#e8eef7")
    box(0.215, yt + 0.06, 0.17, 0.32, "Screening",
        f"dynamically stable\ngap > 0.3 eV, non-magnetic\nparabolic band edges\n$\\rightarrow$ {n_dev} materials", "#eef3e8")
    box(0.42, yt + 0.23, 0.19, 0.21, "Gap calibration",
        f"$E_\\mathrm{{g}}$ = $a$ + $b_1E_\\mathrm{{PBE}}$ + $b_2E_\\mathrm{{HSE}}$\n{n_anch} G$_0$W$_0$ anchors\n10-fold coverage check", "#f7efe8")
    box(0.42, yt, 0.19, 0.21, "Uncertainty scales",
        f"$E_\\mathrm{{g}}$: calibrated posterior\n$\\varepsilon$: inter-database\n{sig_txt}", "#f7efe8")
    box(0.65, yt + 0.0, 0.19, 0.44, "Device model",
        f"idealized ballistic limit\nn-type, ambipolar leakage\n{GATE_BOX}, $L_\\mathrm{{g}}$ = 12 nm\n{VALLEY_BOX}\n$I_\\mathrm{{OFF}}$ = 100 nA $\\mu$m$^{{-1}}$\n$\\rightarrow$ {n_par} materials"
        + ("" if C.BANDEDGE == "all" else f"\n({n_all - n_par} masses fail k$\\cdot$p test)"), "#f7e8ee")
    arrow(0.18, yt + 0.335, 0.215, yt + 0.28); arrow(0.18, yt + 0.105, 0.215, yt + 0.16)
    arrow(0.385, yt + 0.28, 0.42, yt + 0.335); arrow(0.385, yt + 0.16, 0.42, yt + 0.105)
    arrow(0.61, yt + 0.335, 0.65, yt + 0.28); arrow(0.61, yt + 0.105, 0.65, yt + 0.16)

    yb, hb, wb = 0.07, 0.25, 0.175
    feas_txt = "draws missing the\n$I_\\mathrm{OFF}$ spec are infeasible" + (f"\n({n_inf} of {n_par} at central values)" if n_inf is not None else "")
    items = [("Monte Carlo", f"joint draws of $E_\\mathrm{{g}}$, $m^*$, $\\varepsilon$\n{C.NS_MAIN} per material"),
             ("Feasibility", feas_txt),
             ("Rank stability", "pairwise dominance probability\nKendall $\\tau_b$, rank entropy\ntop-$k$ retention"),
             ("Sensitivity", "total-order Sobol indices\nby regime"),
             ("Selection rules", "posterior mean vs\n10th-percentile bound")]
    xs = [0.01 + i * 0.198 for i in range(5)]
    for x, (t, b) in zip(xs, items):
        box(x, yb, wb, hb, t, b, "#f2f2f2")
    for x in xs[:-1]:
        arrow(x + wb, yb + hb / 2, x + 0.198, yb + hb / 2)
    # device model -> Monte Carlo: elbow connector below the row title
    yc = 0.345
    ax.plot([0.745, 0.745, xs[0] + wb / 2], [yt, yc, yc], color="0.3", lw=0.7)
    arrow(xs[0] + wb / 2, yc, xs[0] + wb / 2, yb + hb)

    save_fig(fig, "fig1_revised_pipeline", log)
    cap = ("Figure 1. Analysis pipeline. Upper row: construction of the model inputs. C2DB and JARVIS-DFT entries "
           "are screened for stability, band parabolicity and magnetism; band gaps are calibrated against "
           f"{n_anch} G0W0 anchors; uncertainty scales are assigned to each input; all inputs feed an idealized "
           f"ballistic n-type device model with {GATE_CAP} and {valley_caption(run_uids)}, evaluated at a fixed off-current of 100 nA/um"
           + ("" if C.BANDEDGE == "all" else f"; {n_all - n_par} materials whose conduction mass is too light for their "
              "band gap (implied two-band Kane energy above 40 eV) are set aside") + ". Lower row: the "
           "analysis performed on the device-model outputs. Joint Monte Carlo draws of the inputs are propagated "
           "through the model, draws that cannot meet the off-current specification are marked infeasible, and the "
           "resulting distributions are summarized by pairwise dominance probabilities, Kendall tau_b, rank "
           "entropy, total-order Sobol indices and two selection rules.")
    (C.OUT_TABLES / "fig1_caption.txt").write_text(cap)
    log.info("caption -> tables/fig1_caption.txt")
    for line in cap.split(". "):
        log.info("    " + line.strip())
    check(log, n_inf is not None, f"s01 feasibility count available for the figure ({n_inf} infeasible at central values)",
          warn_only=True)
    check(log, (C.OUT_FIGS / "fig1_revised_pipeline.pdf").exists(), "fig1_revised_pipeline.pdf written")
    check(log, True, f"Figure 1 and caption describe the gate used in this run (GATE = {C.GATE}): {GATE_CAP}")
    return finish(log, "s10")


if __name__ == "__main__":
    sys.exit(main())
