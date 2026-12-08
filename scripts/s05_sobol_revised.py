"""
s05  Variance-based sensitivity, revised.

Sobol indices under the feasibility rule, with one mass factor shared by the four masses.

Design A, 'submitted': six independent inputs with uniform bounds of +/- 2 sigma,
    exactly as cell15. Reproduces the published regime split.
Design B, 'consistent': three inputs that match the Monte Carlo propagation:
    E_g ~ N(posterior mean, posterior sd), clipped at 0.05 eV
    z_m ~ N(0, sigma_ln_m), ONE factor shared by the four masses
    z_eps ~ N(0, sigma_ln_eps)
Quantities:
    log10(I_ON/I_OFF)     always defined
    log10(I_ON)           only for materials feasible in every design point
                          (otherwise I_ON is not read at the specification)
    feasible indicator    which input decides whether the spec can be met
                          (reported where it varies)
Regimes and representative materials are chosen exactly as in cell15.

Outputs: OUT/tables/sobol_revised.csv, sobol_revised_summary.csv
Figure : OUT/figures/fig4_revised_sobol
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
from SALib.sample import sobol as sobol_sample
from SALib.analyze import sobol as sobol_analyze

from rev import config as C
from rev.common import get_logger, load_inputs, plot_setup, save_fig, check, show, finish, run_tech, central
from rev.device_model import compute_fom

NSOB = 1024 if not C.QUICK else 128
NREP = 20
N6 = ["Eg", "m_dos_e", "m_cond_e", "m_dos_h", "m_cond_h", "eps"]
N3 = ["Eg", "mass (shared)", "eps"]


def evaluate(r, X, design, gv=(None, None)):
    t = np.full((len(X), 1), r.t_ch_m)
    kv = {} if gv[0] is None else dict(g_v_e=np.full((len(X), 1), gv[0]), g_v_h=np.full((len(X), 1), gv[1]))
    if design == "submitted":
        return compute_fom(Eg=X[:, 0:1], m_dos_e=X[:, 1:2], m_cond_e=X[:, 2:3], m_dos_h=X[:, 3:4],
                           m_cond_h=X[:, 4:5], eps_ch=X[:, 5:6], t_ch=t, tech=run_tech(), **kv)
    em = np.exp(X[:, 1:2])
    return compute_fom(Eg=np.clip(X[:, 0:1], 0.05, None), m_dos_e=r.cbm_m_dos_file * em,
                       m_cond_e=r.cbm_m_cond * em, m_dos_h=r.vbm_m_dos_file * em,
                       m_cond_h=r.vbm_m_cond * em, eps_ch=r.eps_ch * np.exp(X[:, 2:3]), t_ch=t, tech=run_tech(), **kv)


def problem(r, sd, design):
    if design == "submitted":
        sm, se = C.SIG_LN_M, C.SIG_LN_EPS
        return {"num_vars": 6, "names": N6, "bounds": [
            [max(0.05, r.E_mean - 2 * sd), r.E_mean + 2 * sd],
            [r.cbm_m_dos_file * np.exp(-2 * sm), r.cbm_m_dos_file * np.exp(2 * sm)],
            [r.cbm_m_cond * np.exp(-2 * sm), r.cbm_m_cond * np.exp(2 * sm)],
            [r.vbm_m_dos_file * np.exp(-2 * sm), r.vbm_m_dos_file * np.exp(2 * sm)],
            [r.vbm_m_cond * np.exp(-2 * sm), r.vbm_m_cond * np.exp(2 * sm)],
            [r.eps_ch * np.exp(-2 * se), r.eps_ch * np.exp(2 * se)]]}
    return {"num_vars": 3, "names": N3, "dists": ["norm", "norm", "norm"],
            "bounds": [[r.E_mean, sd], [0.0, C.SIG_LN_M], [0.0, C.SIG_LN_EPS]]}


def main():
    log = get_logger("s05_sobol_revised")
    D = load_inputs()
    par, Ep, gi = D["par"], D["Ep"], D["gi"]
    gs = D["gap_sensitive"]
    log.info(f"gap-sensitive (census spread > 0.30 dec on on/off): {int(gs.sum())} of {D['n']}")
    log.info(f"census source: {D.get('census_source', 'cell11')}")
    # r1.4.1: representatives are spread over the central I_ON of THIS run's device model (r1.4.0 statistics,
    # gate, valley model), not over the I_ON stored by the screening stage in device_parameters.parquet.
    I_central = central(D)["I_ON"].ravel()
    out = []
    for flag, label in ((False, "saturated"), (True, "gap-sensitive")):
        pool = np.where(gs == flag)[0]
        q = np.linspace(0.02, 0.98, min(NREP, len(pool)))
        pick = pool[np.argsort(-I_central[pool])]
        pick = pick[np.clip((q * (len(pick) - 1)).astype(int), 0, len(pick) - 1)]
        for design in ("submitted", "consistent"):
            for mi in pick:
                r = par.iloc[mi]
                prob = problem(r, float(Ep[gi[mi]].std()), design)
                X = sobol_sample.sample(prob, NSOB, calc_second_order=False, seed=C.SEED)
                gvi = (None, None) if D["gv"] is None else (D["gv"]["ge"][mi], D["gv"]["gh"][mi])
                o = evaluate(r, X, design, gvi)
                feas = o["feasible"].ravel()
                ys = {"on_off": np.log10(np.maximum(o["on_off"].ravel(), 1e-300))}
                if feas.all():
                    ys["I_ON"] = np.log10(o["I_ON"].ravel())
                if 0 < feas.mean() < 1:
                    ys["feasible"] = feas.astype(float)
                for fom, y in ys.items():
                    if y.std() < 1e-12:
                        continue
                    Si = sobol_analyze.analyze(prob, y, calc_second_order=False, print_to_console=False, seed=C.SEED)
                    for j, nm in enumerate(prob["names"]):
                        out.append(dict(regime=label, design=design, fom=fom, uid=r.uid, param=nm,
                                        ST=float(Si["ST"][j]), ST_conf=float(Si["ST_conf"][j]),
                                        S1=float(Si["S1"][j]), frac_feasible=float(feas.mean())))
            log.info(f"  {label:<13} {design:<10} done ({len(pick)} materials)")
    sob = pd.DataFrame(out)
    sob.to_csv(C.OUT_TABLES / "sobol_revised.csv", index=False)
    summ = (sob.groupby(["regime", "design", "fom", "param"])
               .agg(ST_median=("ST", "median"), ST_conf_median=("ST_conf", "median"), n_materials=("uid", "nunique"))
               .reset_index())
    summ["influential"] = summ.ST_median - summ.ST_conf_median > 0.02
    summ.to_csv(C.OUT_TABLES / "sobol_revised_summary.csv", index=False)
    show(log, summ.sort_values(["regime", "design", "fom", "ST_median"], ascending=[True, True, True, False]),
         "Sobol total-order indices: median over the sampled materials", max_rows=120)

    def st(rg, ds, fm, pm):
        v = summ[(summ.regime == rg) & (summ.design == ds) & (summ.fom == fm) & (summ.param == pm)].ST_median
        return float(v.iloc[0]) if len(v) else float("nan")
    v = st("saturated", "submitted", "on_off", "m_cond_e")
    check(log, abs(v - 0.957) <= 0.02, f"submitted design, saturated regime: m_cond_e ST = {v:.3f} "
          f"(submitted value 0.957 +- 0.02; gate = {C.GATE}, valley = {C.VALLEY})",
          warn_only=C.QUICK or not (C.GATE_IS_SUBMITTED and C.VALLEY_IS_G2))
    thin = summ[(summ.fom == "feasible") & (summ.n_materials < 10)]
    if len(thin):
        check(log, False, f"{len(thin)} 'feasible'-indicator rows rest on fewer than 10 materials (n = "
              f"{sorted(set(thin.n_materials))}), with ST confidence up to {thin.ST_conf_median.max():.2f}: "
              "do not report them; in the saturated regime the feasibility indicator is almost constant", warn_only=True)
    v = st("gap-sensitive", "submitted", "on_off", "Eg")
    check(log, v > 0.9, f"gap-sensitive regime: E_g dominates on/off, ST = {v:.3f} > 0.9")
    v = st("saturated", "consistent", "on_off", "mass (shared)")
    check(log, v > 0.9, f"shared-mass design, saturated regime: the single mass factor carries ST = {v:.3f}; the "
          "submitted split into four independent masses was a design artefact, not a physical attribution")
    for (rg, ds, fm), g in summ.groupby(["regime", "design", "fom"]):
        top = g.loc[g.ST_median.idxmax()]
        eg = g.loc[g.param == "Eg", "ST_median"]
        log.info(f"  {rg:<13} {ds:<10} {fm:<8} n={int(top.n_materials):>2} dominant={top.param:<14} "
                 f"ST={top.ST_median:.3f}  E_g ST={float(eg.iloc[0]) if len(eg) else float('nan'):.3f}")

    plt = plot_setup()
    CM = 1 / 2.54
    fig, axs = plt.subplots(1, 2, figsize=(16.0 * CM, 5.4 * CM), sharex=True)
    for ax, label, letter in zip(axs, ("saturated", "gap-sensitive"), "ab"):
        g = summ[(summ.regime == label) & (summ.design == "consistent") & (summ.fom == "on_off")].set_index("param")
        y = np.arange(len(N3))
        v = [g.ST_median.get(p, 0) for p in N3]
        e = [g.ST_conf_median.get(p, 0) for p in N3]
        ax.barh(y, v, xerr=e, color=["C0" if vi - ei > 0.02 else "0.75" for vi, ei in zip(v, e)], height=0.6,
                error_kw=dict(lw=0.7, capsize=1.8))
        ax.set_yticks(y); ax.set_yticklabels(["$E_\\mathrm{g}$", "$m^*$ (shared)", "$\\varepsilon_\\mathrm{ch}$"])
        ax.invert_yaxis(); ax.set_xlim(0, 1.05)
        ax.set_xlabel("Total-order Sobol index $S_T$, $I_\\mathrm{ON}/I_\\mathrm{OFF}$")
        ax.set_title(label, fontsize=8)
        ax.text(-0.25, 1.08, letter, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top")
    fig.tight_layout(pad=0.4, w_pad=2.5)
    save_fig(fig, "fig4_revised_sobol", log)
    return finish(log, "s05")


if __name__ == "__main__":
    sys.exit(main())
