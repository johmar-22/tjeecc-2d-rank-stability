"""
s04  Transport-regime sweep with a material-specific scattering prefactor.

Addresses reviewer comment 4 (and comment 5 for the near-ballistic end).

The submitted mean free path depends on the masses only,
    lambda_i = lambda0 * (m_ref/m_d) * sqrt(m_ref/m_c),
so the mass exponent scales signal and noise together and rank stability is
invariant to the regime. Real 2D materials differ in electron-phonon coupling
and valley structure, so lambda_i carries a factor A_i that is
  known    : spread across materials, included in the reference ranking
  uncertain: carries its own per-draw uncertainty
Configurations (sigma_A_known, sigma_A_uncertain): (0,0) reproduces the
submitted model; (0.5,0), (0.5,0.5), (1.0,1.0) test the claim. If
data_inputs/mobility_reference.csv (Ha & Giustino 2024, 14 aiBTE mobilities incl. h-Bi) is
present, sigma_A is grounded as the spread of ln(mu_e * m_d * m_c) computed with
the source's own SOC masses: the material-specific factor beyond the mass-only
scaling mu ~ 1/(m_d m_c). Plain SD is primary (the sample is bimodal, so the
MAD-based robust SD overstates it); the robust SD is run as a secondary case.

Feasible ranking rule throughout (s01). sigma_ln_m = 0.20.
Outputs: OUT/tables/transport_regime_revised.csv, sigma_A_grounded.json (if data)
Figure : OUT/figures/fig6_revised_transport_regime
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.chem import ckey
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, plot_setup, save_fig, save_json, Timer, check, show, finish)

LAMBDAS = (0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 20.0, 100.0, None)   # cell12 grid, None = ballistic



def grounded_sigma_A(D, log):
    """sigma_A from Ha & Giustino (2024) aiBTE electron mobilities with THEIR OWN SOC masses.

    A_i = mu_e * m_d * m_c (m_d = sqrt(m_x m_y), m_c = 2/(1/m_x + 1/m_y)) is the part of the
    mobility not explained by the mass-only scaling mu ~ 1/(m_d m_c) of the submitted model.
    Using the source masses (not C2DB) keeps mobility and mass from one calculation, so mass
    disagreement between codes does not leak into sigma_A.
    """
    p = C.input_file("mobility_reference.csv")
    if not p.exists():
        check(log, False, "data_inputs/mobility_reference.csv missing: sigma_A cannot be grounded", warn_only=True)
        return None
    mob = pd.read_csv(p)
    use = mob["use"].astype(str).str.lower().isin(["true", "1", "yes"])
    m = mob[use].copy()
    log.info(f"mobility_reference.csv: {len(mob)} rows, {len(m)} with use=True "
             f"(excluded: {', '.join(mob.loc[~use, 'formula'])})")
    for car, mu, a, b in (("e", "mu_e_cm2Vs", "me_x", "me_y"), ("h", "mu_h_cm2Vs", "mh_x", "mh_y")):
        m[f"m_d_{car}"] = np.sqrt(m[a] * m[b])
        m[f"m_c_{car}"] = 2.0 / (1.0 / m[a] + 1.0 / m[b])
        m[f"lnA_{car}"] = np.log(m[mu] * m[f"m_d_{car}"] * m[f"m_c_{car}"])
    show(log, m[["formula", "c2db_uid", "mu_e_cm2Vs", "m_d_e", "m_c_e", "lnA_e", "mu_h_cm2Vs", "lnA_h"]],
         "Ha-Giustino aiBTE mobilities and the scattering prefactor ln A = ln(mu m_d m_c)")
    out = {}
    for car in ("e", "h"):
        v = m[f"lnA_{car}"].to_numpy()
        v = v[np.isfinite(v)]
        out[car] = dict(n=int(len(v)), plain_sd=float(v.std(ddof=1)),
                        robust_sd=float(1.4826 * np.median(np.abs(v - np.median(v)))),
                        min=float(v.min()), max=float(v.max()))
    e = out["e"]
    check(log, e["n"] >= 10, f"electrons: {e['n']} usable materials for sigma_A (need >= 10): "
          f"{', '.join(m['formula'])}", warn_only=True)
    log.info(f"sigma_A (electrons): plain SD = {e['plain_sd']:.3f}, robust SD = {e['robust_sd']:.3f}, "
             f"range of ln A = {e['max'] - e['min']:.2f} ({np.exp(e['max'] - e['min']):.0f}x)")
    log.info(f"sigma_A (holes, information only): plain SD = {out['h']['plain_sd']:.3f}, "
             f"robust SD = {out['h']['robust_sd']:.3f}")
    if e["robust_sd"] > 1.3 * e["plain_sd"]:
        check(log, False, "robust SD exceeds plain SD: the ln A distribution is bimodal, the MAD is not a "
              "good scale estimate here; the plain SD is used as primary", warn_only=True)
    save_json(dict(source="Ha & Giustino, npj Comput Mater 10, 229 (2024), aiBTE, SOC, 300 K",
                   definition="ln A = ln(mu_e * m_d * m_c), source masses (Suppl. Table 2)",
                   electrons=out["e"], holes=out["h"], primary="plain_sd",
                   materials=list(m["formula"]),
                   caveat=f"{e['n']} materials selected by the source (Emin pre-screen for high mobility, plus "
                          "closely related compounds); not a random sample of C2DB. h-Bi hole mobility is read "
                          "from Fig. 18 (not tabulated) and its ring-shaped valence band makes A_h ill-defined"),
              C.OUT_TABLES / "sigma_A_grounded.json")
    return round(e["plain_sd"], 2), round(e["robust_sd"], 2)


def main():
    log = get_logger("s04_transport_scattering")
    D = load_inputs()
    n, NS = D["n"], C.NS_REGIME
    configs = [(0.0, 0.0), (0.5, 0.0), (0.5, 0.5), (1.0, 1.0)]
    sg = grounded_sigma_A(D, log)
    if sg:
        configs.append((sg[0], sg[0]))          # primary: plain SD
        if abs(sg[1] - sg[0]) > 0.05:
            configs.append((sg[1], sg[1]))      # secondary: robust SD

    A_known_z = np.random.default_rng(C.SEED + 99).normal(0.0, 1.0, n)   # fixed pattern across configs
    rows = []
    for sA_known, sA_unc in configs:
        A = np.exp(sA_known * A_known_z)
        for lam in LAMBDAS:
            rng = np.random.default_rng(C.SEED + 11)          # same draws in every cell of the grid
            f = draw_factors(D, rng, NS, C.SIG_LN_M)
            lA = rng.normal(0.0, sA_unc, (n, NS)) if sA_unc > 0 else np.zeros((n, NS))
            if lam is None:
                ref_o = central(D)
                lam_draw = None
            else:
                ref_o = central(D, lambda0_over_l=lam * A)
                lam_draw = lam * A[:, None] * np.exp(lA)
            I0, feas0 = ref_o["I_ON"].ravel(), ref_o["feasible"].ravel()
            with Timer(log, f"A=({sA_known},{sA_unc}) lambda0/l={lam}"):
                I, feas = propagate(D, f, lambda0_over_l=lam_draw)
            m, _ = all_metrics(apply_rule(I, feas, "feasible"), apply_rule(I0, feas0, "feasible"), NS)
            lg = np.log10(np.maximum(I, 1e-300))
            spread = np.percentile(lg, 84, axis=1) - np.percentile(lg, 16, axis=1)
            rows.append(dict(sigma_A_known=sA_known, sigma_A_uncertain=sA_unc,
                             regime="ballistic" if lam is None else lam,
                             B_median=float(np.median(ref_o["B"])),
                             spread_median_dec=float(np.median(spread)), **m))
            log.info(f"  B={rows[-1]['B_median']:.3f} tau={m['kendall_tau']:.3f} "
                     f"res95={m['resolved_0.95_pct']:.1f}% top10={m['top10_retention_pct']:.1f}%")
    res = pd.DataFrame(rows)
    res.to_csv(C.OUT_TABLES / "transport_regime_revised.csv", index=False)
    show(log, res[["sigma_A_known", "sigma_A_uncertain", "regime", "B_median", "spread_median_dec",
                   "kendall_tau", "resolved_0.95_pct", "top10_retention_pct"]],
         "transport regime x scattering prefactor (feasible rule, sigma_ln_m = 0.20)", max_rows=120)
    summ = res.groupby(["sigma_A_known", "sigma_A_uncertain"]).kendall_tau.agg(["min", "max"]).reset_index()
    summ["range"] = summ["max"] - summ["min"]
    show(log, summ, "Kendall tau range across the regime grid, per prefactor configuration")
    base = summ[(summ.sigma_A_known == 0) & (summ.sigma_A_uncertain == 0)].iloc[0]
    check(log, base["range"] < 0.01, f"mass-only scattering (submitted model): tau invariant across regimes "
          f"(range {base['range']:.4f} < 0.01), reproduces the submitted claim")
    tau_b = base["max"]
    for r in summ.itertuples(index=False):
        if r.sigma_A_known == 0 and r.sigma_A_uncertain == 0:
            continue
        drop = tau_b - r.min
        check(log, drop <= 0.05, f"sigma_A = ({r.sigma_A_known:g}, {r.sigma_A_uncertain:g}): tau falls to "
              f"{r.min:.3f} (drop {drop:.3f}) in the diffusive limit; the invariance claim "
              f"{'holds' if drop <= 0.05 else 'does NOT hold'} once scattering is material-specific", warn_only=True)

    plt = plot_setup()
    CM = 1 / 2.54
    fig, axs = plt.subplots(1, 2, figsize=(16.0 * CM, 6.4 * CM))
    base = res[(res.sigma_A_known == 0) & (res.sigma_A_uncertain == 0)].sort_values("B_median")
    axs[0].plot(base.B_median, base.spread_median_dec, "o-", ms=3, color="C0")
    axs[0].set(xlabel="Ballisticity $B$", ylabel="$\\pm1\\sigma$ spread in $\\log_{10} I_\\mathrm{ON}$ (dec)")
    for (a, b), sty in zip(configs, (dict(color="k", marker="o"), dict(color="0.5", marker="^", ls=":"),
                                       dict(color="C1", marker="s"), dict(color="C3", marker="D"),
                                       dict(color="C2", marker="v"), dict(color="C4", marker="P", ls="--"))):
        s = res[(res.sigma_A_known == a) & (res.sigma_A_uncertain == b)].sort_values("B_median")
        axs[1].plot(s.B_median, s.kendall_tau, ms=3, label=f"$\\sigma_A$ known {a:g}, uncertain {b:g}", **sty)
    axs[1].set(xlabel="Ballisticity $B$", ylabel="Kendall $\\tau_b$ vs reference ranking")
    axs[1].legend(loc="lower right", fontsize=6.3)
    for a, l in zip(axs, "ab"):
        a.text(-0.2, 1.05, l, transform=a.transAxes, fontsize=9, fontweight="bold", va="top")
    fig.tight_layout(pad=0.4)
    save_fig(fig, "fig6_revised_transport_regime", log)
    return finish(log, "s04")


if __name__ == "__main__":
    sys.exit(main())
