"""Shared loading, sampling and rank-stability metrics for the revision scripts."""
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, rankdata

from . import config as C
from .device_model import compute_fom, make_tech

_LOGGER = None


def get_logger(name):
    """Log to stdout and to OUT/logs/<name>.log (appended, timestamped)."""
    global _LOGGER
    C.ensure_dirs()
    lg = logging.getLogger("tjeecc_r1." + name)
    lg.setLevel(logging.INFO)
    lg.handlers.clear()
    lg.propagate = False
    fmt = logging.Formatter("%(asctime)s | %(message)s", datefmt="%Y-%m-%d %H:%M:%S")
    fh = logging.FileHandler(C.OUT_LOGS / f"{name}.log", mode="a", encoding="utf-8")
    fh.setFormatter(fmt)
    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    lg.addHandler(fh)
    lg.addHandler(sh)
    lg.info("=" * 78)
    lg.info(f"{name}  started  ROOT={C.ROOT}  OUT={C.OUT}  QUICK={C.QUICK}  GATE={C.GATE}  VALLEY={C.VALLEY}  BANDEDGE={C.BANDEDGE}")
    _LOGGER = lg
    return lg


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=2, default=float))


# =============================================================================
# Inputs
# =============================================================================
def kp_flag(par):
    """Implied two-band Kane energy E_P = E_g,dir(PBE) (1/m_c,e - 1) and the flag E_P > EP_MAX_EV (s12)."""
    ep = par["gap_dir"].to_numpy(float) * (1.0 / par["cbm_m_cond"].to_numpy(float) - 1.0)
    return ep, ep > C.EP_MAX_EV


def load_inputs(valley=None, bandedge=None):
    """Return a dict with the 754-material parameter table, gap posterior rows
    aligned to it, column arrays and the extrapolation flags of cell09.
    valley: None -> config.VALLEY; 'g2' -> g_v = 2 for every material (as submitted);
    'g_eff' -> per-material valley degeneracy from the s00v valley table."""
    C.check_inputs()
    par = pd.read_parquet(C.PROC / "device_parameters.parquet").reset_index(drop=True)
    bandedge = C.BANDEDGE if bandedge is None else bandedge
    excluded = []
    if bandedge == "kp":                      # set aside conduction masses too light for their gap (s12)
        _, bad = kp_flag(par)
        excluded = par.loc[bad, "comp_key"].tolist()
        par = par[~bad].reset_index(drop=True)
    ids = pd.read_csv(C.PROC / "gap_posterior_uids.csv")
    Ep = np.load(C.PROC / "gap_posterior.npy")
    row_of = {u: i for i, u in enumerate(ids["uid"])}
    gi = np.array([row_of[u] for u in par["uid"]])

    # native dtypes kept on purpose: E_mean is stored as float32, and the submitted
    # pipeline evaluated it as such; casting would change I_ON at the 1e-7 level.
    cols = dict(md_e=par["cbm_m_dos_file"].to_numpy(), md_h=par["vbm_m_dos_file"].to_numpy(),
                mc_e=par["cbm_m_cond"].to_numpy(), mc_h=par["vbm_m_cond"].to_numpy(),
                eps=par["eps_ch"].to_numpy(), t=par["t_ch_m"].to_numpy(),
                Eg=par["E_mean"].to_numpy())

    # extrapolation flags, recomputed exactly as in cell09
    g = pd.read_csv(C.PROC / "step4_per_material_gap.csv").merge(ids[["uid", "has_gw_anchor"]], on="uid")
    anc = g["has_gw_anchor"].astype(bool).to_numpy()
    thr = float(np.quantile(g.loc[anc, "mahalanobis"], 0.95))
    g["beyond_mahal95"] = (g["mahalanobis"] > thr) & ~anc
    ext = par[["uid"]].merge(g[["uid", "mahalanobis", "beyond_mahal95", "in_anchor_box", "has_gw_anchor"]],
                             on="uid", how="left")

    # Gap-sensitivity census. r1.4.1: the census of stage s15, computed with the device model of this run
    # (OUT/tables/gap_sensitivity_census_r141.csv), is used whenever it exists; the screening-stage census
    # (data/processed, cell11: single gate, g_v = 2, equilibrium density) is the fallback and is labelled as such.
    _c141 = C.OUT_TABLES / "gap_sensitivity_census_r141.csv"
    if _c141.exists():
        cen = pd.read_csv(_c141)
        gap_sens = set(cen.loc[cen["gap_sensitive"].astype(bool), "uid"])
        census_source = f"s15 ({_c141.name}, model of this run)"
    else:
        cen = pd.read_csv(C.PROC / "gap_sensitivity_census.csv")
        gap_sens = set(cen.loc[cen["spr_gap_on_off"] > 0.30, "uid"]) if "spr_gap_on_off" in cen else set()
        census_source = "cell11 (data/processed/gap_sensitivity_census.csv, screening-stage model)"

    valley = C.VALLEY if valley is None else valley
    gv = None
    if valley == "g_eff":
        from .valley_table import load as _load_gv
        gv = _load_gv(par)
    return dict(par=par, Ep=Ep, gi=gi, cols=cols, n=len(par), ext=ext, mahal_thr=thr, valley=valley, gv=gv,
                bandedge=bandedge, excluded=excluded,
                gap_sensitive=par["uid"].isin(gap_sens).to_numpy(),
                census_source=census_source,
                n_nonanchor_1085=int((~anc).sum()),
                frac_beyond_1085=float(g.loc[~anc, "beyond_mahal95"].mean()))


def run_tech(**kw):
    """Device-model settings of the analysis stages: the global gate (config.GATE) plus overrides."""
    kw.setdefault("gate", C.GATE)
    return make_tech(**kw)


def central(D, tech=None, lambda0_over_l=None, g_v_e=None, g_v_h=None):
    c = D["cols"]
    kw = {"tech": run_tech() if tech is None else tech}
    if g_v_e is None and D.get("gv") is not None:
        g_v_e = D["gv"]["ge"]
    if g_v_h is None and D.get("gv") is not None:
        g_v_h = D["gv"]["gh"]
    ge = None if g_v_e is None else np.asarray(g_v_e, float)[:, None]
    gh = None if g_v_h is None else np.asarray(g_v_h, float)[:, None]
    lam = lambda0_over_l
    if lam is not None and np.ndim(lam) == 1:
        lam = np.asarray(lam, float)[:, None]
    return compute_fom(Eg=c["Eg"][:, None], m_dos_e=c["md_e"][:, None], m_dos_h=c["md_h"][:, None],
                       m_cond_e=c["mc_e"][:, None], m_cond_h=c["mc_h"][:, None],
                       eps_ch=c["eps"][:, None], t_ch=c["t"][:, None],
                       lambda0_over_l=lam, g_v_e=ge, g_v_h=gh, **kw)


def draw_factors(D, rng, NS, sig_m, sig_eps=C.SIG_LN_EPS, rho_common=0.0, gap_replace=True):
    """Joint Monte Carlo draws, in the SAME order of RNG calls as cell13, so that
    rho_common = 0 reproduces the submitted draws for the same generator state.

    lm : log mass factor, shared by the four masses of a material in a draw
         (as in the submitted code). With rho_common > 0 a fraction rho of the
         variance is common to ALL materials in a draw (order preserving).
    """
    n = D["n"]
    lm = rng.normal(0.0, sig_m, (n, NS))
    le = rng.normal(0.0, sig_eps, (n, NS))
    gs = rng.choice(D["Ep"].shape[1], NS, replace=gap_replace)
    if rho_common > 0:
        z = rng.normal(0.0, sig_m, NS)[None, :]
        lm = np.sqrt(1.0 - rho_common) * lm + np.sqrt(rho_common) * z
    return dict(lm=lm, le=le, gs=gs)


def propagate(D, f, tech=None, lambda0_over_l=None, g_v_e=None, g_v_h=None, mult=None):
    """Evaluate the device model on the draws f. Returns (I_ON, feasible)."""
    c, NS = D["cols"], f["lm"].shape[1]
    tile = lambda a: np.asarray(a) if np.ndim(a) == 2 else np.repeat(np.asarray(a)[:, None], NS, axis=1)
    kw = {"tech": run_tech() if tech is None else tech}
    if (g_v_e is None or g_v_h is None) and D.get("gv") is not None:
        from .valley_table import draws as _gv_draws
        de, dh = _gv_draws(D["gv"], NS)
        g_v_e = de if g_v_e is None else g_v_e
        g_v_h = dh if g_v_h is None else g_v_h
    ge = None if g_v_e is None else tile(g_v_e)
    gh = None if g_v_h is None else tile(g_v_h)
    em = np.exp(f["lm"])
    o = compute_fom(Eg=np.clip(D["Ep"][D["gi"]][:, f["gs"]], 0.05, None),
                    m_dos_e=tile(c["md_e"]) * em, m_dos_h=tile(c["md_h"]) * em,
                    m_cond_e=tile(c["mc_e"]) * em, m_cond_h=tile(c["mc_h"]) * em,
                    eps_ch=tile(c["eps"]) * np.exp(f["le"]), t_ch=tile(c["t"]),
                    lambda0_over_l=lambda0_over_l, g_v_e=ge, g_v_h=gh, **kw)
    I = o["I_ON"] if mult is None else o["I_ON"] * mult
    return I, o["feasible"]


def apply_rule(I, feasible, rule):
    """'submitted': rank on I_ON as published. 'feasible': a draw (or central
    value) that misses the off-current specification contributes I_ON = 0."""
    if rule == "submitted":
        return I
    if rule == "feasible":
        return np.where(feasible, I, 0.0)
    raise ValueError(rule)


# =============================================================================
# Rank-stability metrics (single definitions used everywhere)
# =============================================================================
def dominance_matrix(F, sel):
    Fs = F[sel]
    return (Fs[:, None, :] > Fs[None, :, :]).mean(axis=2)


def pair_stats(dom, thresholds=C.DOM_THRESHOLDS, NS=None):
    """Statistics over the K(K-1)/2 UNORDERED pairs of a dominance matrix.
    'resolved at t' means max(P_AB, 1 - P_AB) > t, i.e. P_AB > t or P_AB < 1 - t."""
    iu = np.triu_indices(dom.shape[0], 1)
    p = dom[iu]
    out = {"n_pairs": int(p.size), "tied_pct": float(100 * (np.abs(p - 0.5) < 0.1).mean())}
    for t in thresholds:
        out[f"resolved_{t:.2f}_pct"] = float(100 * ((p > t) | (p < 1 - t)).mean())
    if NS:
        out["mc_se_at_0.95"] = float(np.sqrt(0.95 * 0.05 / NS))
    return out


def rank_entropy(F):
    """Shannon entropy of each material's rank distribution, normalised by ln N.

    Ties (in practice: infeasible draws, all set to I_ON = 0 by the feasible rule) all receive the
    WORST rank of the tied group (rankdata method='max'). argsort would break the tie by the sort
    algorithm, which made the entropy depend on the numpy build (r1.1 Colab vs local: 0.5585 vs
    0.5612). Without ties the result is identical to the submitted argsort definition."""
    n, NS = F.shape
    ranks = (rankdata(-F, method="max", axis=0) - 1).astype(np.int64)
    ent = np.zeros(n)
    for i in range(n):
        cnt = np.bincount(ranks[i], minlength=n)
        p = cnt[cnt > 0] / NS
        ent[i] = max(0.0, float(-(p * np.log(p)).sum() / np.log(n)))
    return ent, ranks.mean(axis=1)


def kendall_mean(F, ref, n_eval=200):
    """Mean Kendall tau_b between the reference ranking and each draw's ranking."""
    NS = F.shape[1]
    step = max(1, NS // n_eval)
    return float(np.mean([kendalltau(ref, F[:, j]).statistic for j in range(0, NS, step)]))


def topk_retention(F, ref, k=10):
    """Mean over ALL draws of |top-k(draw) & top-k(reference)| / k.
    This is the single definition used in every revision stage."""
    ref_mask = np.zeros(F.shape[0], bool)
    ref_mask[np.argsort(-ref)[:k]] = True
    top = np.argsort(-F, axis=0)[:k, :]
    return float(ref_mask[top].sum(axis=0).mean() / k)


def shortlist_overlap(F, k=10, q=10):
    mean = F.mean(axis=1)
    lcb = np.percentile(F, q, axis=1)
    tm, tl = np.argsort(-mean)[:k], np.argsort(-lcb)[:k]
    return len(set(tm) & set(tl)), tm, tl, mean, lcb


def near_tie(ref, F_small):
    o = np.argsort(-ref)
    sep = (ref[o[9]] - ref[o[10]]) / ref[o[9]] if ref[o[9]] > 0 else np.nan
    spread = (ref[o[0]] - ref[o[9]]) / ref[o[0]]
    with np.errstate(invalid="ignore", divide="ignore"):
        rel = F_small.std(axis=1) / F_small.mean(axis=1)
    return dict(sep_10_11_pct=100 * sep, spread_1_10_pct=100 * spread,
                median_rel_sigma_pct=100 * float(np.nanmedian(rel)))


def all_metrics(F, ref, NS, k_dom=C.TOPK_DOM):
    sel = np.argsort(-ref)[:k_dom]
    dom = dominance_matrix(F, sel)
    ps = pair_stats(dom, NS=NS)
    ent, rmean = rank_entropy(F)
    ov, tm, tl, mean, lcb = shortlist_overlap(F)
    m = dict(kendall_tau=kendall_mean(F, ref),
             top10_retention_pct=100 * topk_retention(F, ref, 10),
             top20_retention_pct=100 * topk_retention(F, ref, 20),
             entropy_median_all=float(np.median(ent)),
             entropy_median_top30=float(np.median(ent[sel])),
             mean_vs_lcb_overlap=int(ov), **ps)
    extra = dict(sel=sel, dom=dom, ent=ent, rank_mean=rmean, top_mean=tm, top_lcb=tl, mean=mean, lcb=lcb)
    return m, extra


# =============================================================================
# Plot style (journal-neutral, serif, 600 dpi; PDF + PNG)
# =============================================================================
def plot_setup():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib as mpl
    import matplotlib.font_manager  # noqa: F401
    avail = {f.name for f in mpl.font_manager.fontManager.ttflist}
    serif = next((c for c in ("Times New Roman", "Liberation Serif", "Nimbus Roman", "DejaVu Serif")
                  if c in avail), "serif")
    mpl.rcParams.update({
        "font.family": "serif", "font.serif": [serif], "mathtext.fontset": "stix",
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
        "legend.fontsize": 7.5, "axes.linewidth": 0.7, "lines.linewidth": 0.9,
        "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
    import matplotlib.pyplot as plt
    return plt


def save_fig(fig, name, log=None):
    import matplotlib.pyplot as plt
    for ext in ("pdf", "png"):
        fig.savefig(C.OUT_FIGS / f"{name}.{ext}", dpi=600)
    plt.close(fig)
    if log:
        log.info(f"  figure -> {C.OUT_FIGS / name}.pdf / .png")


class Timer:
    def __init__(self, log, label):
        self.log, self.label = log, label

    def __enter__(self):
        self.t = time.time()
        return self

    def __exit__(self, *a):
        self.log.info(f"  [{self.label}] {time.time() - self.t:.1f} s")

# =============================================================================
# Console reporting: status tags and tables (everything is also in the log file)
# =============================================================================
COUNTS = {"PASS": 0, "WARN": 0, "FAIL": 0}


def PASS(log, msg):
    COUNTS["PASS"] += 1
    log.info(f"[PASS] {msg}")


def WARN(log, msg):
    COUNTS["WARN"] += 1
    log.info(f"[WARN] {msg}")


def FAIL(log, msg):
    COUNTS["FAIL"] += 1
    log.info(f"[FAIL] {msg}")


def check(log, ok, msg, warn_only=False):
    """[PASS] if ok, else [WARN] (warn_only) or [FAIL]. Returns ok."""
    if ok:
        PASS(log, msg)
    elif warn_only:
        WARN(log, msg)
    else:
        FAIL(log, msg)
    return bool(ok)


def show(log, df, title, max_rows=80, floatfmt="{:.4g}"):
    """Print a table to the console and the log, line by line."""
    import pandas as _pd
    log.info(f"---- {title} ({len(df)} rows) ----")
    with _pd.option_context("display.width", 250, "display.max_columns", 40,
                            "display.max_colwidth", 60, "display.float_format", floatfmt.format):
        txt = df.to_string(max_rows=max_rows, index=False)
    for line in txt.splitlines():
        log.info("    " + line)


def finish(log, name):
    log.info(f"{name} status summary: [PASS] {COUNTS['PASS']}  [WARN] {COUNTS['WARN']}  [FAIL] {COUNTS['FAIL']}")
    log.info(f"{name} DONE")
    return 1 if COUNTS["FAIL"] else 0

