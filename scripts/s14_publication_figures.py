"""s14 publication figures in the JCE house style (r1.3.3).

Every figure is drawn from the stage tables in OUT/tables (and, for Figures 1 and 2, the read-only project tables
in data/processed): no plotted number is typed in. Each figure is drawn at its final printed size (84 or 174 mm
wide) with rev/figstyle.py (figures4papers conventions adapted to the Journal of Computational Electronics
artwork rules) and must pass two gates before it is written:
  * check_artwork: width, height, 8 to 12 pt lettering with little variation, lines >= 0.3 pt, no titles;
  * check_overlaps: no text, legend box, label or panel letter touches another text, a data mark, a line, a bar,
    an error bar, a spine, another legend or the canvas edge (0.75 pt clearance).
Legends inside a plotting area are boxed (thin black border, opaque white fill) and placed automatically where they
touch no data. Files: OUT/figures_pub/Fig1.eps ... Fig7.eps and FigS1 ... FigS3 (EPS, PDF, 1200-dpi PNG),
greyscale and colour previews in OUT/figures_pub/qa/, captions in OUT/figures_pub/figure_captions.txt and the
graphics-program statement in OUT/figures_pub/figure_manifest.txt.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import json
import numpy as np
import pandas as pd

from rev import config as C
from rev.common import get_logger, check, finish
from rev import figstyle as F

PUB = C.OUT / "figures_pub"
QA = PUB / "qa"
CAPTIONS = {}

FIGURE_PLAN = [
    # (file stem, width, source tables, content)
    ("Fig1", "double", "data/processed parquets, s01_metrics.json, sigma_m_empirical.json, valley_table.csv, model_discrepancy.csv",
     "analysis pipeline"),
    ("Fig2", "double", "data/processed/step4_per_material_gap.csv, step4_calibration_summary.csv",
     "a: HSE06 and G0W0 gaps vs PBE; b: predictive SD of the calibrated gap"),
    ("Fig3", "single", "central_feasibility.csv, band_edge_reliability.csv", "I_ON vs calibrated gap"),
    ("Fig4", "double", "sobol_revised_summary.csv", "total-order Sobol indices of I_ON/I_OFF, both designs"),
    ("Fig5", "double", "dominance_feasible.csv, per_material_feasible.csv", "a: dominance matrix; b: rank entropy"),
    ("Fig6", "double", "transport_regime_revised.csv", "spread and Kendall tau vs ballisticity per sigma_A"),
    ("Fig7", "single", "model_discrepancy.csv", "rank metrics vs model discrepancy sigma_delta"),
    ("FigS1", "double", "sigma_sweep.csv, mass_correlation_sweep.csv, sigma_m_empirical.json",
     "rank metrics vs sigma_ln m; common vs material-specific mass error"),
    ("FigS2", "double", "valley_ranking_impact.csv", "rank metrics under the valley-model variants"),
    ("FigS3", "double", "table3_revised_draft.csv", "validation: I_ON ratio and SS against published devices"),
]


def _t(name):
    return C.OUT_TABLES / name


def _have(log, *paths):
    miss = [p.name for p in paths if not p.exists()]
    if miss:
        check(log, False, f"missing inputs {miss}: run the earlier stages first", warn_only=True)
    return not miss


def _caption(key, text):
    """JCE caption format: 'Fig. N' in bold, no punctuation after the number or at the end of the caption."""
    CAPTIONS[key] = text.rstrip(". ")


def _finish(fig, stem, log):
    try:
        paths, issues = F.finalize_figure(fig, PUB / stem, log=log, qa_dir=QA)
        check(log, not issues, f"{stem}: artwork rules and overlap gate passed (0 issues)")
        return True
    except ValueError as e:
        check(log, False, str(e))
        import matplotlib.pyplot as plt
        plt.close(fig)
        return False


def _nice(lo, hi, step, floor0=False):
    """Axis limits from the data: outward to the next multiple of step (never cuts a data point)."""
    a = 0.0 if floor0 else float(np.floor(lo / step) * step)
    b = float(np.ceil(hi / step) * step)
    if np.isclose(b, hi):
        b += 0.0
    return a, b


def _ticks(lo, hi, step):
    return [float(round(v, 10)) for v in np.arange(lo, hi + step / 2, step)]


def _formula_labels(uids):
    """Conventional reduced formulas (C2DB 'formula_reduced', e.g. TlBr, BiPO4) with mathtext subscripts."""
    import re
    par = pd.read_parquet(C.PROC / "device_parameters.parquet", columns=["uid", "formula_reduced"])
    f = dict(zip(par.uid, par.formula_reduced))
    return {u: re.sub(r"(\d+)", r"$_{\1}$", str(f.get(u, u))) for u in uids}


# ============================================================================================== Figure 1
def pipeline_counts():
    """The counts printed in Figure 1, from the same files as s10 (never typed in)."""
    from rev.common import kp_flag
    from rev.device_model import TECH
    dev = pd.read_parquet(C.PROC / "c2db_device_ready.parquet")
    par = pd.read_parquet(C.PROC / "device_parameters.parquet")
    ids = pd.read_csv(C.PROC / "gap_posterior_uids.csv")
    out = dict(n_dev=len(dev), n_all=len(par), n_anch=int(ids["has_gw_anchor"].sum()), n_kp=0,
               L_g_nm=TECH["L_g"] * 1e9,
               I_OFF_nA_um=TECH["I_OFF"] * 1e3)     # A/m -> nA/um: 1 A/m = 1e9 nA per 1e6 um = 1e3 nA/um
    run_uids = par.uid
    if C.BANDEDGE == "kp":
        flag = kp_flag(par)[1]
        out["n_kp"] = int(flag.sum())
        run_uids = par.uid[~flag]
    out["n_run"] = len(run_uids)
    try:
        out["n_match"] = int(pd.read_parquet(C.PROC / "c2db_jarvis_matched.parquet")["jid"].notna().sum())
    except Exception:
        out["n_match"] = None
    p = _t("sigma_m_empirical.json")
    out["sig_emp"] = json.loads(p.read_text())["recommendation"]["sigma_ln_m_empirical"] if p.exists() else None
    p = _t("s01_metrics.json")
    out["n_inf"] = json.loads(p.read_text())["results"]["feasible"]["n_infeasible_central"] if p.exists() else None
    wf = pd.read_csv(C.PROC / "table7_screening_waterfall.csv")      # stage, n (cell02 screening waterfall)
    out["n_c2db"] = int(wf.loc[wf.stage == "all rows", "n"].iloc[0])
    import re
    st = " | ".join(wf.stage)
    g = re.search(r"gap > ([0-9.]+) eV", st)
    e = re.search(r"ehull < ([0-9.]+) eV/atom", st)
    out["gap_min"] = g.group(1) if g else None
    out["ehull_max"] = e.group(1) if e else None
    out["dyn_stab"] = "dyn_stab" in st
    out["non_magnetic"] = "is_magnetic == 0" in st
    cov = C.PROC / "step4_coverage_check.csv"
    out["n_cov"] = int(pd.read_csv(cov)["n"].iloc[0]) if cov.exists() else None
    out["valley_overrides"] = False
    p = _t("valley_table.csv")
    if p.exists() and not C.VALLEY_IS_G2:
        V = pd.read_csv(p)
        V = V[V.uid.isin(set(run_uids))]
        out["valley_overrides"] = bool(("override_e" in V and V.override_e.astype(bool).any())
                                       or ("override_h" in V and V.override_h.astype(bool).any()))
    return out


def fig1_pipeline(log):
    from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
    need = [C.PROC / "c2db_device_ready.parquet", C.PROC / "device_parameters.parquet",
            C.PROC / "gap_posterior_uids.csv", C.PROC / "table7_screening_waterfall.csv"]
    if not _have(log, *need):
        return
    k = pipeline_counts()
    W, H = 174.0, 96.0
    fig = F.new_figure("double", H)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off(); ax.set_xlim(0, W); ax.set_ylim(0, H)
    LINE = 8 * 1.25 / 72 * 25.4           # one 8-pt line at 1.25 spacing, in mm

    def box(name, x, y, w, h, title, lines, fc):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", lw=0.6,
                                    ec="#272727", fc=fc, gid=f"container:{name}"))
        top = y + h - 1.4
        ax.text(x + w / 2, top, title, ha="center", va="top", fontsize=8, fontweight="bold", gid=f"in:{name}")
        ax.text(x + w / 2, top - LINE - 0.5, "\n".join(lines), ha="center", va="top", fontsize=8,
                linespacing=1.25, gid=f"in:{name}")
        return (x, y, w, h)

    def arrow(p0, p1):
        ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=7, lw=0.8, color="#272727",
                                     shrinkA=0, shrinkB=0))

    gate_txt = "double gate" if C.GATE == "DG" else "single gate"
    if C.VALLEY_IS_G2:
        valley = ["valley degeneracy 2"]
    else:
        valley = ["valley count from", "HSE06 bands" + (" and" if k["valley_overrides"] else "")]
        if k["valley_overrides"]:
            valley += ["documented overrides"]
    sig = "$m^*$: $\\sigma_{\\ln m}$ = %.2f" % C.SIG_LN_M
    sig_lines = [sig] + ([f"(empirical {k['sig_emp']:.2f})"] if k["sig_emp"] is not None else [])
    # ---- upper row: model construction (y from 42.5 to 88.5 mm)
    y1, h1 = 42.5, 46.0
    hs = (h1 - 4.0) / 2
    M_ = 1.5                                   # outer margin (mm); every box ends at least M_ inside the canvas
    cw = [34.0, 34.0, 41.0, 40.0]
    gap_u = (W - 2 * M_ - sum(cw)) / 3
    cx = [M_ + sum(cw[:i]) + i * gap_u for i in range(4)]
    ax.text(1.5, y1 + h1 + 1.6, "Inputs and model construction", fontsize=8, fontweight="bold", va="bottom")
    b_c2 = box("c2db", cx[0], y1 + hs + 4.0, cw[0], hs, "C2DB",
               [f"{k['n_c2db']} entries", "PBE, HSE06, G$_0$W$_0$", "masses, polarizability"], "#E8EEF7")
    b_ja = box("jarvis", cx[0], y1, cw[0], hs, "JARVIS-DFT 2D",
               ([f"{k['n_match']} structure matches"] if k["n_match"] else []) + ["scale for $\\varepsilon$"],
               "#E8EEF7")
    screen = (["dynamically stable"] if k["dyn_stab"] else []) + \
             ([f"gap > {k['gap_min']} eV"] if k["gap_min"] else []) + \
             ([f"$E_\\mathrm{{hull}}$ < {k['ehull_max']} eV/atom"] if k["ehull_max"] else []) + \
             (["non-magnetic"] if k["non_magnetic"] else []) + \
             ["parabolic band edges", f"$\\rightarrow$ {k['n_dev']} materials"]
    b_sc = box("screen", cx[1], y1 + 4.0, cw[1], h1 - 8.0, "Screening", screen, "#EEF3E8")
    b_ca = box("calib", cx[2], y1 + hs + 4.0, cw[2], hs, "Gap calibration",
               ["$E_\\mathrm{g}$ = $a$ + $b_1E_\\mathrm{PBE}$ + $b_2E_\\mathrm{HSE}$",
                f"{k['n_anch']} G$_0$W$_0$ anchors", "cross-validated coverage"], "#F7EFE8")
    b_un = box("unc", cx[2], y1, cw[2], hs, "Uncertainty scales",
               ["$E_\\mathrm{g}$: calibrated posterior", "$\\varepsilon$: inter-database"] + sig_lines, "#F7EFE8")
    dev_lines = ["idealized ballistic limit", "n-type, ambipolar leakage",
                 f"{gate_txt}, $L_\\mathrm{{g}}$ = {k['L_g_nm']:.0f} nm"] + valley + \
                [f"$I_\\mathrm{{OFF}}$ = {k['I_OFF_nA_um']:.0f} nA $\\mu$m$^{{-1}}$",
                 f"$\\rightarrow$ {k['n_run']} materials"]
    if k["n_kp"]:
        dev_lines += [f"({k['n_kp']} masses fail the k·p test)"]
    b_dm = box("device", cx[3], y1, cw[3], h1, "Device model", dev_lines, "#F7E8EE")
    for src in (b_c2, b_ja):
        arrow((src[0] + src[2], src[1] + src[3] / 2), (b_sc[0], b_sc[1] + b_sc[3] / 2 + (4 if src is b_c2 else -4)))
    for dst in (b_ca, b_un):
        arrow((b_sc[0] + b_sc[2], b_sc[1] + b_sc[3] / 2 + (4 if dst is b_ca else -4)), (dst[0], dst[1] + dst[3] / 2))
    for src in (b_ca, b_un):
        arrow((src[0] + src[2], src[1] + src[3] / 2), (b_dm[0], b_dm[1] + b_dm[3] / 2 + (6 if src is b_ca else -6)))
    # ---- lower row: analysis of the device-model outputs (y from 1.5 to 28.5 mm)
    y2, h2, gap_l = 1.5, 27.0, 4.75
    w2 = (W - 2 * M_ - 4 * gap_l) / 5
    xs = [M_ + i * (w2 + gap_l) for i in range(5)]
    ax.text(1.5, y2 + h2 + 6.2, "Uncertainty propagation and rank analysis (applied to the device-model outputs)",
            fontsize=8, fontweight="bold", va="bottom")
    feas = ["draws missing the", "$I_\\mathrm{OFF}$ specification", "are infeasible"]
    if k["n_inf"] is not None:
        feas += [f"({k['n_inf']} of {k['n_run']} at", "central values)"]
    mc_lines = ["joint draws of", "$E_\\mathrm{g}$, $m^*$, $\\varepsilon$", f"{C.NS_MAIN} per material"]
    pmd = C.OUT_TABLES / "model_discrepancy.csv"          # s09: net sigma_delta of the full-band benchmark
    if pmd.exists():
        md = pd.read_csv(pmd)
        row = md[md.basis.astype(str).str.startswith("net of code-to-code")]
        if len(row) == 1:
            mc_lines += ["model error $\\delta$:", f"$\\sigma_\\delta$ = {float(row.sigma_delta.iloc[0]):.3f}"]
    items = [("mc", "Monte Carlo", mc_lines),
             ("feas", "Feasibility", feas),
             ("rank", "Rank stability", ["pairwise dominance", "Kendall $\\tau_b$", "rank entropy", "top-$k$ retention"]),
             ("sens", "Sensitivity", ["total-order Sobol", "indices by regime"]),
             ("sel", "Selection rules", ["posterior mean vs", "10th-percentile", "bound"])]
    for x, (nm, t, b) in zip(xs, items):
        box(nm, x, y2, w2, h2, t, b, "#F2F2F2")
    for x in xs[:-1]:
        arrow((x + w2, y2 + h2 / 2), (x + w2 + gap_l, y2 + h2 / 2))
    # device model -> Monte Carlo: elbow below the lower-row title
    yc = y2 + h2 + 4.3
    xm = b_dm[0] + b_dm[2] / 2
    ax.plot([xm, xm, xs[0] + w2 / 2], [y1, yc, yc], color="#272727", lw=0.8, solid_capstyle="butt")
    arrow((xs[0] + w2 / 2, yc), (xs[0] + w2 / 2, y2 + h2))
    if _finish(fig, "Fig1", log):
        _caption("Fig1", "Analysis pipeline. Upper row: construction of the model inputs. C2DB and JARVIS-DFT "
                 "entries are screened for stability, band gap, energy above hull, magnetism and band parabolicity; band gaps are calibrated "
                 f"against {k['n_anch']} G0W0 anchors; uncertainty scales are assigned to each input; all inputs feed "
                 f"an idealized ballistic n-type {gate_txt.replace(' ', '-')} device model evaluated at a fixed off-current of "
                 f"{k['I_OFF_nA_um']:.0f} nA/µm" + (f", after {k['n_kp']} materials whose conduction mass is too light "
                 "for their band gap are set aside" if k["n_kp"] else "") + ". Lower row: the analysis applied to the "
                 "device-model outputs, including the material-specific model error of Section 5.4 "
                 "(full caption text: tables/fig1_caption.txt, written by s10)")


# ============================================================================================== Figure 2
def fig2_gap_dispersion(log):
    pg, pc = C.PROC / "step4_per_material_gap.csv", C.PROC / "step4_calibration_summary.csv"
    if not _have(log, pg, pc):
        return
    g = pd.read_csv(pg)
    cal = pd.read_csv(pc, index_col=0)
    sigma = float(cal.loc["sigma", "mean"])
    gw = g.dropna(subset=["gap_gw"])
    fig = F.new_figure("double", 72)
    a = F.add_axes_mm(fig, 13.5, 10.5, 66, 56)
    b = F.add_axes_mm(fig, 103.5, 10.5, 64, 56)
    a.scatter(g.gap, g.gap_hse, s=4, marker="o", c=F.PALETTE["grey_mid"], lw=0, zorder=2,
              label=f"HSE06 (n = {len(g)})")
    a.scatter(gw.gap, gw.gap_gw, s=12, marker="s", facecolors="none", edgecolors=F.ROLE["contrast"], lw=0.6,
              zorder=3, label=f"G$_0$W$_0$ (n = {len(gw)})")
    hi = float(np.ceil(max(g.gap_hse.max(), gw.gap_gw.max(), g.gap.max())))
    a.plot([0, hi], [0, hi], color=F.ROLE["reference"], ls="--", lw=0.8, zorder=1, label="1:1")
    a.set_xlim(0, hi); a.set_ylim(0, hi); a.set_aspect("auto")
    a.set_xlabel("PBE band gap (eV)"); a.set_ylabel("Higher-level band gap (eV)")
    F.place_legend(a, log=log)
    bins = np.linspace(g.E_sd.min(), g.E_sd.max(), 36)
    b.hist(g.E_sd, bins=bins, color=F.ROLE["background"], edgecolor=F.PALETTE["grey_dark"], lw=0.4, zorder=2)
    b.axvline(sigma, color=F.ROLE["contrast"], ls="--", lw=1.0, zorder=3,
              label=f"calibration $\\sigma$ = {sigma:.3f} eV")
    b.set_xlim(np.floor(g.E_sd.min() * 100) / 100, np.ceil(g.E_sd.max() * 100) / 100)
    b.set_xlabel("Predictive SD of the calibrated gap $E_\\mathrm{g}$ (eV)")
    b.set_ylabel("Number of materials")
    F.place_legend(b, log=log)
    F.panel_labels_mm(fig, [a, b])
    if _finish(fig, "Fig2", log):
        _caption("Fig2", f"Band-gap calibration inputs for the {len(g)} screened materials. a Higher-level band gaps "
                 f"against the PBE gap: HSE06 for every material, G0W0 for the {len(gw)} anchors; the dashed line is "
                 "1:1. b Distribution of the per-material predictive standard deviation of the calibrated gap; the "
                 f"dashed line marks the calibration residual sigma = {sigma:.3f} eV")


# ============================================================================================== Figure 3
def fig3_ion_vs_gap(log):
    pc = _t("central_feasibility.csv")
    if not _have(log, pc):
        return
    cen = pd.read_csv(pc)
    be = _t("band_edge_reliability.csv")
    kp = pd.DataFrame()
    if be.exists():
        B = pd.read_csv(be)
        kp = B[B.flag_kp.astype(bool) & ~B.uid.isin(set(cen.uid))]   # set aside in this run: drawn separately
        if C.BANDEDGE == "all":
            kp = B[B.flag_kp.astype(bool)]
    f = cen.feasible_central.astype(bool).to_numpy()
    top = (cen.rank_central_feasible <= C.TOPK_DOM).to_numpy() & f
    fig = F.new_figure("single", 88)
    ax = F.add_axes_mm(fig, 14.5, 21.5, 67.5, 64.0)
    rest = f & ~top
    ax.scatter(cen.E_mean_eV[rest], cen.I_ON_uA_um[rest], s=4, c=F.ROLE["background"], edgecolors="none",
               zorder=2, label=f"meets $I_\\mathrm{{OFF}}$ spec (n = {int(f.sum())})")   # top 30 included
    ax.scatter(cen.E_mean_eV[top], cen.I_ON_uA_um[top], s=12, facecolors="none", edgecolors=F.ROLE["primary"],
               lw=0.6, zorder=3, label=f"top {C.TOPK_DOM}, feasibility rule")
    ax.scatter(cen.E_mean_eV[~f], cen.I_ON_uA_um[~f], s=12, marker="x", c=F.ROLE["contrast"], lw=0.6, zorder=3,
               label=f"misses $I_\\mathrm{{OFF}}$ spec (n = {int((~f).sum())})")
    if len(kp):
        ax.scatter(kp.E_mean, kp.I_ON_central, s=16, marker="D", facecolors="none", edgecolors="#000000", lw=0.6,
                   zorder=4, label=f"set aside, k·p test (n = {len(kp)})")
    ax.set_yscale("log")
    ax.set_xlabel("Calibrated band gap $E_\\mathrm{g}$ (eV)")
    ax.set_ylabel("$I_\\mathrm{ON}$ ($\\mu$A $\\mu$m$^{-1}$)")
    ax.set_xlim(0, float(np.ceil(max(cen.E_mean_eV.max(), kp.E_mean.max() if len(kp) else 0))))
    lo = 10 ** np.floor(np.log10(min(cen.I_ON_uA_um.min(), kp.I_ON_central.min() if len(kp) else np.inf)))
    hi = 10 ** np.ceil(np.log10(max(cen.I_ON_uA_um.max(), kp.I_ON_central.max() if len(kp) else 0)))
    ax.set_ylim(lo, hi)
    h, l = ax.get_legend_handles_labels()
    F.figure_legend(fig, h, l, loc="lower center", bbox_to_anchor=(0.5, 0.5 / 88), ncol=2, markerscale=1.2,
                    columnspacing=0.8, handletextpad=0.3)
    if len(kp):
        names = _formula_labels(kp.uid)
        F.place_labels(ax, [(r.E_mean, r.I_ON_central, names[r.uid]) for r in kp.itertuples()], fontsize=8)
    if _finish(fig, "Fig3", log):
        _caption("Fig3", f"Central on-current at I_OFF = 100 nA/µm against the calibrated band gap for the {len(cen)} "
                 f"materials of the primary set. Crosses: {int((~f).sum())} materials whose ambipolar leakage keeps "
                 f"them above the off-current specification; open circles: the top {C.TOPK_DOM} under the feasibility "
                 "rule" + (f"; open diamonds: the {len(kp)} materials set aside because their conduction mass is too "
                           "light for their band gap (implied Kane energy above 40 eV), drawn for reference"
                           if len(kp) else ""))


# ============================================================================================== Figure 4
def fig4_sobol(log):
    p = _t("sobol_revised_summary.csv")
    if not _have(log, p):
        return
    s = pd.read_csv(p)
    s = s[s.fom == "on_off"]
    rows = [("Eg", "Eg", "$E_\\mathrm{g}$"), ("eps", "eps", "$\\varepsilon_\\mathrm{ch}$"),
            ("m_cond_e", None, "$m_\\mathrm{c,e}$"), ("m_dos_e", None, "$m_\\mathrm{d,e}$"),
            ("m_cond_h", None, "$m_\\mathrm{c,h}$"), ("m_dos_h", None, "$m_\\mathrm{d,h}$"),
            (None, "mass (shared)", "$m^*$ (shared)")]
    fig = F.new_figure("double", 66)
    axs = [F.add_axes_mm(fig, 19.0, 10.5, 63, 51), F.add_axes_mm(fig, 107.0, 10.5, 63, 51)]
    hb = 0.36
    ns = {}
    for ax, regime in zip(axs, ("saturated", "gap-sensitive")):
        g = s[s.regime == regime]
        sub = g[g.design == "submitted"].set_index("param")
        con = g[g.design == "consistent"].set_index("param")
        ns[regime] = (int(sub.n_materials.max()), int(con.n_materials.max()))
        y = np.arange(len(rows))
        for i, (ps, pcn, _) in enumerate(rows):
            both = ps is not None and pcn is not None
            if ps is not None:
                yy = i - hb / 2 if both else i
                ax.barh(yy, sub.ST_median[ps], height=hb, color=F.ROLE["primary"], edgecolor=F.ROLE["primary"],
                        lw=0.5, zorder=2, label="four independent masses" if i == 0 else None)
                if sub.ST_conf_median[ps] > 1e-3:      # zero-width intervals would leave bare caps on the axis
                    ax.errorbar(sub.ST_median[ps], yy, xerr=sub.ST_conf_median[ps], fmt="none", ecolor="#000000",
                                elinewidth=0.6, capsize=1.6, capthick=0.6, zorder=3)
            if pcn is not None:
                yy = i + hb / 2 if both else i
                ax.barh(yy, con.ST_median[pcn], height=hb, color="white", edgecolor=F.ROLE["alternative"],
                        hatch="//////", lw=0.6, zorder=2,
                        label="one shared mass factor" if pcn == "Eg" else None)
                if con.ST_conf_median[pcn] > 1e-3:
                    ax.errorbar(con.ST_median[pcn], yy, xerr=con.ST_conf_median[pcn], fmt="none", ecolor="#000000",
                                elinewidth=0.6, capsize=1.6, capthick=0.6, zorder=3)
        ax.set_yticks(y); ax.set_yticklabels([r[2] for r in rows])
        ax.set_ylim(len(rows) - 0.4, -0.6)
        top = float((g.ST_median + g.ST_conf_median).max())
        ax.set_xlim(*_nice(0, top, 0.1, floor0=True))
        ax.set_xticks(_ticks(0, min(1.0, ax.get_xlim()[1]), 0.2))
        ax.set_xlabel("Total-order Sobol index $S_T$ of $I_\\mathrm{ON}/I_\\mathrm{OFF}$")
        ax.tick_params(axis="y", length=0, pad=3.5)
    F.place_legend(axs[0], log=log)
    F.panel_labels_mm(fig, axs)
    if _finish(fig, "Fig4", log):
        _caption("Fig4", "Total-order Sobol indices of the on-to-off ratio, median over the sampled materials, with "
                 "the median bootstrap 95% confidence half-width as error bar. a Saturated regime (n = "
                 f"{ns['saturated'][0]}). b Gap-sensitive regime (n = {ns['gap-sensitive'][0]}). Solid bars: six "
                 "independent inputs with uniform bounds; hatched bars: three inputs matching the Monte "
                 "Carlo propagation, with one mass factor shared by the four masses")


# ============================================================================================== Figure 5
def fig5_dominance_entropy(log):
    pd_, pm_ = _t("dominance_feasible.csv"), _t("per_material_feasible.csv")
    if not _have(log, pd_, pm_):
        return
    dom = pd.read_csv(pd_, index_col=0)
    pm = pd.read_csv(pm_)
    n = len(dom)
    fig = F.new_figure("double", 74)
    a = F.add_axes_mm(fig, 14.0, 11.0, 58, 58)
    cax = F.add_axes_mm(fig, 75.0, 11.0, 2.6, 58)
    b = F.add_axes_mm(fig, 107.0, 11.0, 64, 58)
    M = dom.to_numpy(float).copy()
    np.fill_diagonal(M, np.nan)          # P(A > A) is undefined: the diagonal is left blank
    edges = np.arange(n + 1) + 0.5
    qm = a.pcolormesh(edges, edges, M, cmap="cividis", vmin=0, vmax=1, shading="flat", rasterized=False)
    qm.set_edgecolor("face"); qm.set_linewidth(0)
    a.set_xlim(0.5, n + 0.5); a.set_ylim(n + 0.5, 0.5)
    ticks = [1, 10, 20, n]
    a.set_xticks(ticks); a.set_yticks(ticks)
    a.set_xlabel("Material $B$ (central rank)"); a.set_ylabel("Material $A$ (central rank)")
    for sp in ("top", "right"):
        a.spines[sp].set_visible(True)
    cb = fig.colorbar(qm, cax=cax)
    cb.set_label("$P(I_\\mathrm{ON}^{A} > I_\\mathrm{ON}^{B})$")
    cb.outline.set_linewidth(0.6)
    cb.solids.set_edgecolor("face")
    sel = set(dom.index)
    e_all = pm.rank_entropy.to_numpy(float)
    e_top = pm.loc[pm.uid.isin(sel), "rank_entropy"].to_numpy(float)
    bins = np.linspace(0, 1, 41)
    b.hist(e_all, bins=bins, density=True, histtype="stepfilled", color=F.ROLE["background"],
           edgecolor=F.PALETTE["grey_dark"], lw=0.5, zorder=2, label=f"all {len(e_all)} materials")
    b.hist(e_top, bins=bins, density=True, histtype="step", color=F.ROLE["primary"], lw=1.2, zorder=3,
           label=f"top {len(e_top)}")
    def _height(e, x):                       # density of the bin that holds x
        h, _ = np.histogram(e, bins=bins, density=True)
        return float(h[min(np.searchsorted(bins, x, side="right") - 1, len(h) - 1)])
    m_all, m_top = float(np.median(e_all)), float(np.median(e_top))
    b.vlines(m_all, 0, max(_height(e_all, m_all), _height(e_top, m_all)), color="#000000", ls=":", lw=1.0,
             zorder=4, label=f"median, all ({m_all:.3f})")
    b.vlines(m_top, 0, max(_height(e_all, m_top), _height(e_top, m_top)), color=F.ROLE["primary"], ls="--",
             lw=1.0, zorder=4, label=f"median, top {len(e_top)} ({m_top:.3f})")
    b.set_xlim(0, 1)
    b.set_xlabel("Normalized rank entropy"); b.set_ylabel("Probability density")
    F.place_legend(b, log=log)
    F.panel_labels_mm(fig, [a, b])
    if _finish(fig, "Fig5", log):
        _caption("Fig5", f"a Pairwise dominance probability among the top {n} candidates under the feasibility rule, "
                 "ordered by central rank (diagonal blank). b Normalized rank entropy of all materials of the primary set and of the "
                 f"top {n}; the vertical lines mark the medians")


# ============================================================================================== Figure 6
SIGA_STYLE = [  # (known, uncertain) -> colour, marker, line style, open marker
    ((0.0, 0.0), F.ROLE["primary"], "o", "-", False),
    ((0.5, 0.0), F.PALETTE["grey_mid"], "^", ":", True),
    ((0.5, 0.5), F.ROLE["alternative"], "s", "-.", False),
    ((1.0, 1.0), F.ROLE["second_alternative"], "v", (0, (5, 1.5)), True),
    ((1.25, 1.25), F.ROLE["contrast"], "D", "--", False),
    ((1.9, 1.9), F.PALETTE["black"], "P", (0, (1, 1)), True),
]


def fig6_transport_regime(log):
    p = _t("transport_regime_revised.csv")
    if not _have(log, p):
        return
    res = pd.read_csv(p)
    fig = F.new_figure("double", 84)
    a = F.add_axes_mm(fig, 16.5, 24.0, 64, 55)
    b = F.add_axes_mm(fig, 106.5, 24.0, 64, 55)
    handles = []
    for (ka, ua), col, mk, ls, hollow in SIGA_STYLE:
        s = res[np.isclose(res.sigma_A_known, ka) & np.isclose(res.sigma_A_uncertain, ua)].sort_values("B_median")
        if not len(s):
            continue
        kw = dict(color=col, marker=mk, ls=ls, lw=1.0, ms=3.6, mfc="white" if hollow else col, mew=0.8,
                  clip_on=False, zorder=3)
        lab = f"$\\sigma_A$ known {ka:g}, uncertain {ua:g}"
        h, = a.plot(s.B_median, s.spread_median_dec, label=lab, **kw)
        b.plot(s.B_median, s.kendall_tau, label=lab, **kw)
        handles.append(h)
    for ax in (a, b):
        ax.set_xscale("log")
        bmin, bmax = float(res.B_median.min()), float(res.B_median.max())
        ax.set_xlim(bmin / 1.2, bmax)
        tk = [t for t in (0.01, 0.03, 0.1, 0.3, 1.0) if bmin / 1.2 <= t <= bmax]
        ax.set_xticks(tk); ax.set_xticklabels([f"{t:g}" for t in tk])
        ax.minorticks_off()
        ax.set_xlabel("Ballisticity $B$ (median)")
    a.set_ylim(0, float(np.ceil(res.spread_median_dec.max() * 10) / 10))
    a.set_ylabel("Median $\\pm1\\sigma$ spread of $\\log_{10} I_\\mathrm{ON}$ (dec)")
    b.set_ylim(float(np.floor(res.kendall_tau.min() * 20) / 20), float(np.ceil(res.kendall_tau.max() * 20) / 20))
    b.set_ylabel("Kendall $\\tau_b$ vs reference ranking")
    F.figure_legend(fig, handles, [h.get_label() for h in handles], loc="lower center", ncol=3,
                    bbox_to_anchor=(0.5, 1.0 / 84))
    F.panel_labels_mm(fig, [a, b])
    if _finish(fig, "Fig6", log):
        _caption("Fig6", "Propagated uncertainty against ballisticity B for six assumptions on the scattering "
                 "prefactor A (log-normal SD, known common part and uncertain material-specific part); all assumptions coincide in the "
                 "ballistic limit B = 1. a Median "
                 "±1σ spread of log10 I_ON. b Kendall τb against the reference ranking")


# ============================================================================================== Figure 7
def fig7_model_discrepancy(log):
    p = _t("model_discrepancy.csv")
    if not _have(log, p):
        return
    d = pd.read_csv(p).sort_values("sigma_delta")
    basis = d.set_index("basis").sigma_delta
    lo, hi = basis.get("s08 bootstrap 90% CI, low"), basis.get("s08 bootstrap 90% CI, high")
    prim = basis.get("net of code-to-code mass spread (primary)")
    fig = F.new_figure("single", 86)
    ax = F.add_axes_mm(fig, 13.5, 23.5, 65.5, 56.0)
    if lo is not None and hi is not None:
        ax.axvspan(lo, hi, color="#E6E6E6", lw=0, zorder=0, gid="bg_ci")
        ax.annotate("90% CI", ((lo + hi) / 2, 1.0), xycoords=ax.get_xaxis_transform(), xytext=(0, 2.0),
                    textcoords="offset points", ha="center", va="bottom")
    series = [("kendall_tau", 1.0, "Kendall $\\tau_b$", "primary"),
              ("top10_retention_pct", 0.01, "top-10 retention", "alternative"),
              ("resolved_0.95_pct", 0.01, "pairs resolved at 0.95", "contrast")]
    for col, kf, lab, role in series:
        ax.plot(d.sigma_delta, kf * d[col], color=F.ROLE[role], ls=F.LINESTYLES[role], marker=F.MARKERS[role],
                ms=3.6, mfc="white" if role != "contrast" else F.ROLE[role], mew=0.8, lw=1.0, label=lab,
                clip_on=False, zorder=3)
    if prim is not None:
        tau_at = float(np.interp(prim, d.sigma_delta, d.kendall_tau))
        ax.axvline(prim, ymax=tau_at, color=F.ROLE["reference"], ls=F.LINESTYLES["reference"], lw=0.8, zorder=1,
                   label=f"net $\\sigma_\\delta$ = {prim:.3f}")      # drawn up to the tau curve
    ax.set_xlim(*_nice(0, float(max(d.sigma_delta.max(), hi if hi is not None else 0)) + 0.005, 0.05, floor0=True))
    ax.set_ylim(0, 1)
    ax.set_xlabel("Model discrepancy $\\sigma_\\delta$ (ln $I_\\mathrm{ON}$)")
    ax.set_ylabel("Rank-stability metric (fraction)")
    # no inside position is free on a 0-to-1 fraction axis without hiding data: boxed legend below the panel
    h, l = ax.get_legend_handles_labels()
    F.figure_legend(fig, h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0 / 86), ncol=2)
    if _finish(fig, "Fig7", log):
        _caption("Fig7", "Rank-stability metrics of the top 30 under the feasibility rule against the material-specific "
                 "model discrepancy σδ added to ln I_ON. The shaded band is the bootstrap 90% confidence interval "
                 f"of σδ from the full-band benchmark; the dotted line marks the net value {prim:.3f} used in the text")


# ============================================================================================== SI figures
def figS1_sigma_sweep(log):
    p, q = _t("sigma_sweep.csv"), _t("mass_correlation_sweep.csv")
    if not _have(log, p, q):
        return
    s = pd.read_csv(p)
    m = pd.read_csv(q)
    emp = s.loc[s.is_empirical.astype(bool), "sigma_ln_m"]
    emp = float(emp.iloc[0]) if len(emp) else None
    fig = F.new_figure("double", 74)
    axs = [F.add_axes_mm(fig, 13.0, 11.0, 44, 48), F.add_axes_mm(fig, 71.0, 11.0, 44, 48),
           F.add_axes_mm(fig, 128.5, 11.0, 42, 48)]
    sty = {"submitted": (F.ROLE["contrast"], "x", "--", "no feasibility rule"),
           "feasible": (F.ROLE["primary"], "o", "-", "feasibility rule")}
    for col, ax, lab in (("kendall_tau", axs[0], "Kendall $\\tau_b$"),
                         ("top10_retention_pct", axs[1], "Top-10 retention (%)")):
        for rule, (c, mk, ls, name) in sty.items():
            g = s[(s.rule == rule) & ~s.is_empirical.astype(bool)].sort_values("sigma_ln_m")
            ax.plot(g.sigma_ln_m, g[col], color=c, marker=mk, ls=ls, lw=1.0, ms=3.6,
                    mfc="white" if mk == "o" else c, mew=0.8, label=name, clip_on=False, zorder=3)
        if emp is not None:
            ax.axvline(emp, color=F.ROLE["reference"], ls=(0, (1, 1)), lw=0.8, zorder=1,
                       label=f"empirical $\\sigma_{{\\ln m}}$ = {emp:.3f}")
        ax.set_xlabel("Mass dispersion $\\sigma_{\\ln m}$")
        ax.set_ylabel(lab)
        ax.set_xlim(0, float(s.sigma_ln_m.max()) + 0.02)
    tau = s.loc[~s.is_empirical.astype(bool), "kendall_tau"]
    ret = s.loc[~s.is_empirical.astype(bool), "top10_retention_pct"]
    axs[0].set_ylim(*_nice(float(tau.min()), float(tau.max()), 0.05))
    axs[1].set_ylim(*_nice(float(ret.min()), float(ret.max()), 10))
    h, l = axs[0].get_legend_handles_labels()
    F.figure_legend(fig, h, l, loc="upper left", bbox_to_anchor=(1.0 / 174, 1 - 1.0 / 74), ncol=3)
    ax = axs[2]
    for sg, (c, mk, ls) in zip(sorted(m.sigma_ln_m.unique()), ((F.ROLE["primary"], "o", "-"),
                                                               (F.ROLE["alternative"], "s", "-."))):
        g = m[np.isclose(m.sigma_ln_m, sg)].sort_values("rho_common")
        ax.plot(g.rho_common, g.kendall_tau, color=c, marker=mk, ls=ls, lw=1.0, ms=3.6, mfc="white", mew=0.8,
                label=f"$\\sigma_{{\\ln m}}$ = {sg:.3f}", clip_on=False, zorder=3)
    ax.set_xlabel("Common share $\\rho$ of the mass error")
    ax.set_ylabel("Kendall $\\tau_b$")
    ax.set_xlim(*_nice(float(m.rho_common.min()), float(m.rho_common.max()), 0.25))
    ax.set_ylim(*_nice(float(m.kendall_tau.min()), float(m.kendall_tau.max()), 0.05))
    F.place_legend(ax, log=log)
    F.panel_labels_mm(fig, axs)
    if _finish(fig, "FigS1", log):
        _caption("FigS1", "Rank stability of the top 30 against the effective-mass dispersion. a Kendall τb and b "
                 "top-10 retention without and with the feasibility rule; the dotted line marks the "
                 "empirical value. c Kendall τb when a fraction ρ of the mass error is common to all materials "
                 "(order preserving) and the rest is material specific")


def figS2_valley(log):
    p = _t("valley_ranking_impact.csv")
    if not _have(log, p):
        return
    v = pd.read_csv(p)
    names = {"g_v = 2 for all (submitted)": "$g_v$ = 2 for all",
             "primary: g_eff + sampled fallback": "$g_\\mathrm{eff}$, sampled fallback (primary)",
             "g_eff, fallback fixed at 1": "$g_\\mathrm{eff}$, fallback fixed at 1",
             "g_eff, fallback fixed at 2": "$g_\\mathrm{eff}$, fallback fixed at 2",
             "g_eff, fallback fixed at 3": "$g_\\mathrm{eff}$, fallback fixed at 3",
             "g_eff capped at 4": "$g_\\mathrm{eff}$ capped at 4"}
    fig = F.new_figure("double", 62)
    axs = [F.add_axes_mm(fig, 62.0, 11.0, 30, 45), F.add_axes_mm(fig, 101.0, 11.0, 30, 45),
           F.add_axes_mm(fig, 140.0, 11.0, 30, 45)]
    y = np.arange(len(v))
    cols = [("kendall_tau", 1.0, "Kendall $\\tau_b$", 0.05),
            ("top10_retention_pct", 1.0, "Top-10 retention (%)", 10),
            ("resolved_0.95_pct", 1.0, "Resolved at 0.95 (%)", 10)]
    for ax, (c, kf, lab, step) in zip(axs, cols):
        lim = _nice(float(v[c].min() * kf), float(v[c].max() * kf), step, floor0=(c == "resolved_0.95_pct"))
        prim = v.variant.str.startswith("primary").to_numpy()
        ax.hlines(y, lim[0], lim[1], color=F.ROLE["background"], lw=0.5, zorder=1, gid="bg_guides")
        ax.plot(v[c][~prim] * kf, y[~prim], "o", ms=4, mfc="white", mec=F.ROLE["reference"], mew=0.8, zorder=3)
        ax.plot(v[c][prim] * kf, y[prim], "s", ms=4.4, color=F.ROLE["primary"], zorder=3)
        ax.set_xlim(*lim)
        ax.set_ylim(len(v) - 0.5, -0.5)
        ax.set_xlabel(lab)
        ax.set_yticks(y)
        ax.set_yticklabels([names.get(s, s) for s in v.variant] if ax is axs[0] else [])
        ax.tick_params(axis="y", length=0 if ax is not axs[0] else 3)
        ax.set_xticks(_ticks(lim[0], lim[1], step))
    F.panel_labels_mm(fig, axs)
    if _finish(fig, "FigS2", log):
        _caption("FigS2", "Rank stability of the top 30 under the valley-degeneracy variants: a Kendall τb, b top-10 "
                 "retention, c pairs resolved at a dominance probability of 0.95. Filled square: the primary model")


def figS3_validation(log):
    p = _t("table3_revised_draft.csv")
    if not _have(log, p):
        return
    from scipy import constants as sc
    t = pd.read_csv(p)
    ss_lim = sc.Boltzmann * 300.0 * np.log(10) / sc.elementary_charge * 1e3   # thermionic limit, mV/dec at 300 K

    src = {}
    try:      # gate length checked against the primary source (used by the primary case, s06)
        ref = pd.read_csv(C.input_file("validation_references_r1.csv"))
        if "L_g_nm_src" in ref:
            src = dict(zip(ref.row_id, ref.L_g_nm_src.fillna(ref.L_g_nm)))
    except Exception:
        pass

    def label(r):
        mat = r.row_id.split("_")[0].replace("2", "$_2$")
        kind = "EMA" if "EMA" in r.row_id else "DFT"
        return f"{mat} {kind} {r.carrier}, {float(src.get(r.row_id, r.L_g_nm)):g} nm"
    n_src = sum(1 for r in t.itertuples() if abs(float(src.get(r.row_id, r.L_g_nm)) - r.L_g_nm) > 1e-9)
    fig = F.new_figure("double", 88)
    a = F.add_axes_mm(fig, 41.0, 25.0, 46, 58)
    b = F.add_axes_mm(fig, 108.0, 25.0, 62, 58)
    y = np.arange(len(t))
    a.axvline(1.0, color=F.ROLE["reference"], ls="--", lw=0.8, zorder=1)
    a.plot(t.ratio_submitted, y, "x", ms=4.4, mew=0.9, color=F.ROLE["contrast"], label="single gate, $g_v$ = 2", zorder=3)
    a.plot(t.ratio_primary, y, "o", ms=4.0, mfc="white", mec=F.ROLE["primary"], mew=0.9,
           label="primary model", zorder=3)
    rr = pd.concat([t.ratio_submitted, t.ratio_primary])
    a.set_xscale("log"); a.set_xlim(float(rr.min()) / 1.5, float(rr.max()) * 1.5)
    tk = [x for x in (0.1, 0.3, 1, 3, 10, 30) if a.get_xlim()[0] <= x <= a.get_xlim()[1]]
    a.set_xticks(tk); a.set_xticklabels([f"{x:g}" for x in tk]); a.minorticks_off()
    a.set_yticks(y); a.set_yticklabels([label(r) for r in t.itertuples()])
    a.set_ylim(len(t) - 0.5, -0.5)
    a.set_xlabel("$I_\\mathrm{ON}$ model / published")
    ok = t.SS_ref >= ss_lim
    ss = pd.concat([t.SS_model_primary, t.SS_ref])
    lim = _nice(float(ss.min()) - 5, float(ss.max()) + 5, 10)
    b.plot(lim, lim, color=F.ROLE["reference"], ls="--", lw=0.8, zorder=1, label="1:1")
    b.axvline(ss_lim, color=F.ROLE["reference"], ls=(0, (1, 1)), lw=0.8, zorder=1,
              label=f"thermionic limit ({ss_lim:.1f} mV dec$^{{-1}}$)")
    b.plot(t.SS_ref[ok], t.SS_model_primary[ok], "o", ms=4.0, mfc="white", mec=F.ROLE["primary"], mew=0.9,
           label="primary model", zorder=3)
    b.plot(t.SS_ref[~ok], t.SS_model_primary[~ok], "^", ms=4.4, mfc=F.ROLE["contrast"], mec=F.ROLE["contrast"],
           label="sub-thermionic reference (excluded)", zorder=3)
    b.set_xlim(*lim); b.set_ylim(*lim)
    b.set_xlabel("Published SS (mV dec$^{-1}$)"); b.set_ylabel("Model SS (mV dec$^{-1}$)")
    ha, la = a.get_legend_handles_labels()
    hb_, lb_ = b.get_legend_handles_labels()
    keep = [(h, l) for h, l in zip(ha + hb_, la + lb_)]
    seen, H, L = set(), [], []
    for h, l in keep:
        if l not in seen:
            seen.add(l); H.append(h); L.append(l)
    F.figure_legend(fig, H, L, loc="lower center", bbox_to_anchor=(0.5, 1.0 / 88), ncol=3)
    F.panel_labels_mm(fig, [a, b])
    if _finish(fig, "FigS3", log):
        _caption("FigS3", "Validation against published device simulations. a Ratio of model to published on-current "
                 "for each reference device (gate length as in the primary source), with single-gate equations and g_v = 2 and with the "
                 "primary model" + (f"; the single-gate points of the {n_src} EMA rows use the rounded device conditions "
                 "tabulated by Ni et al." if n_src else "") + ". b Model "
                 "against published subthreshold swing; references below the thermionic limit at 300 K "
                 f"({ss_lim:.1f} mV/dec) are excluded from the comparison")


# ============================================================================================== main
FIG_INPUTS = {   # every file each figure reads (OUT/tables = tables of the run folder; PROC = data/processed)
    "Fig1": [("PROC", "c2db_device_ready.parquet"), ("PROC", "device_parameters.parquet"),
             ("PROC", "gap_posterior_uids.csv"), ("PROC", "c2db_jarvis_matched.parquet"),
             ("PROC", "table7_screening_waterfall.csv"), ("PROC", "step4_coverage_check.csv"),
             ("OUT", "sigma_m_empirical.json"), ("OUT", "s01_metrics.json"), ("OUT", "valley_table.csv"), ("OUT", "model_discrepancy.csv")],
    "Fig2": [("PROC", "step4_per_material_gap.csv"), ("PROC", "step4_calibration_summary.csv")],
    "Fig3": [("OUT", "central_feasibility.csv"), ("OUT", "band_edge_reliability.csv"),
             ("PROC", "device_parameters.parquet")],
    "Fig4": [("OUT", "sobol_revised_summary.csv")],
    "Fig5": [("OUT", "dominance_feasible.csv"), ("OUT", "per_material_feasible.csv")],
    "Fig6": [("OUT", "transport_regime_revised.csv")],
    "Fig7": [("OUT", "model_discrepancy.csv")],
    "FigS1": [("OUT", "sigma_sweep.csv"), ("OUT", "mass_correlation_sweep.csv")],
    "FigS2": [("OUT", "valley_ranking_impact.csv")],
    "FigS3": [("OUT", "table3_revised_draft.csv"), ("INPUT", "validation_references_r1.csv")],
}


def write_provenance(log):
    """figure_provenance.csv: figure, file, location, SHA-256, bytes, rows. Lets anyone confirm that each figure was
    drawn from the very files in the run folder (compare the hashes)."""
    import hashlib
    rows = []
    for fig_, items in FIG_INPUTS.items():
        if fig_ not in CAPTIONS:
            continue
        for loc, name in items:
            path = {"PROC": C.PROC / name, "OUT": C.OUT_TABLES / name}.get(loc)
            if loc == "INPUT":
                try:
                    path = Path(C.input_file(name))
                except Exception:
                    path = None
            if path is None or not Path(path).exists():
                rows.append(dict(figure=fig_, file=name, location=loc, sha256="MISSING", bytes=0, rows=None))
                continue
            data = Path(path).read_bytes()
            n = None
            if name.endswith(".csv"):
                n = len(pd.read_csv(path))
            elif name.endswith(".parquet"):
                n = len(pd.read_parquet(path))
            rows.append(dict(figure=fig_, file=name, location=loc, sha256=hashlib.sha256(data).hexdigest(),
                             bytes=len(data), rows=n))
    df = pd.DataFrame(rows)
    df.to_csv(PUB / "figure_provenance.csv", index=False)
    miss = df[df.sha256 == "MISSING"]
    check(log, miss.empty, f"figure provenance: {len(df)} input files hashed -> figures_pub/figure_provenance.csv"
          + ("" if miss.empty else f"; MISSING: {miss.file.tolist()}"))


def write_side_files(log):
    from matplotlib import font_manager
    font = Path(font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))).stem
    order = ["Fig1", "Fig2", "Fig3", "Fig4", "Fig5", "Fig6", "Fig7", "FigS1", "FigS2", "FigS3"]
    lines = []
    for k in order:
        if k in CAPTIONS:
            num = k.replace("Fig", "")
            lines.append(f"**Fig. {num}** {CAPTIONS[k]}")
    (PUB / "figure_captions.txt").write_text("\n\n".join(lines) + "\n", encoding="utf-8")
    import matplotlib
    man = [f"Graphics program: Python {sys.version.split()[0]}, Matplotlib {matplotlib.__version__} "
           "(rev/figstyle.py r1.3.3, scripts/s14_publication_figures.py)",
           f"Font: {font} (sans-serif; Liberation Sans is metrically identical to Arial), embedded as TrueType "
           "(Type 42) in EPS and PDF; 8 pt lettering, 9 pt bold panel letters",
           "Widths: 84 mm (Fig3, Fig7) or 174 mm (others), drawn at final size; heights below 234 mm",
           "Formats: EPS (vector, for submission), PDF (vector, for LaTeX), PNG 1200 dpi (bitmap fallback)",
           "All lines, marker edges, hatching and frames >= 0.4 pt (JCE minimum 0.3 pt); no transparency",
           "Black-and-white test: greyscale previews in figures_pub/qa/*_greyscale.png",
           "Every figure passed check_artwork and check_overlaps (rev/figstyle.py) before it was written"]
    (PUB / "figure_manifest.txt").write_text("\n".join(man) + "\n", encoding="utf-8")
    log.info(f"captions -> figures_pub/figure_captions.txt ({len(lines)} figures); manifest -> figure_manifest.txt")


def main():
    log = get_logger("s14_publication_figures")
    PUB.mkdir(parents=True, exist_ok=True)
    cvd = F.cvd_check(F.ROLE)
    log.info("colour roles under simulated colour-vision deficiency, pairs with delta E < 10: "
             + (", ".join(f"{k} {a}/{b} ({d})" for k, a, b, d in cvd) or "none")
             + " (such pairs always also differ in line style and marker)")
    F.apply_publication_style()
    from matplotlib import font_manager
    used = Path(font_manager.findfont(font_manager.FontProperties(family=["sans-serif"]))).stem
    check(log, any(k in used.lower() for k in ("arial", "helvetica", "liberationsans")),
          f"figure font resolves to '{used}' (JCE asks for Helvetica or Arial; Liberation Sans is metrically identical "
          "to Arial; on Colab: !apt-get -qq install fonts-liberation, then restart the runtime)", warn_only=True)
    import os
    only = [x.strip() for x in os.environ.get("TJEECC_FIGS", "").split(",") if x.strip()]   # e.g. "Fig2,FigS1"
    figs = dict(Fig1=fig1_pipeline, Fig2=fig2_gap_dispersion, Fig3=fig3_ion_vs_gap, Fig4=fig4_sobol,
                Fig5=fig5_dominance_entropy, Fig6=fig6_transport_regime, Fig7=fig7_model_discrepancy,
                FigS1=figS1_sigma_sweep, FigS2=figS2_valley, FigS3=figS3_validation)
    for key, fn in figs.items():
        if only and key not in only:
            continue
        try:
            fn(log)
        except Exception as e:          # a failed figure must not stop the others; it is reported as FAIL
            check(log, False, f"{fn.__name__} failed: {type(e).__name__}: {e}")
    write_side_files(log)
    write_provenance(log)
    log.info("figure plan (file, width, source tables, content):")
    for row in FIGURE_PLAN:
        log.info("  " + " | ".join(row))
    return finish(log, "s14")


if __name__ == "__main__":
    sys.exit(main())
