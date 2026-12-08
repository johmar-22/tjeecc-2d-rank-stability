"""
s15  Gap-sensitivity census with the device model of this run (r1.4.1).

The census of Section 5.1 asks, per material, whether the band-gap uncertainty alone moves the on-to-off ratio:
a material is gap sensitive when the calibrated gap posterior, with every other input at its central value,
spreads log10(I_ON/I_OFF) by more than 0.30 decades between the 16th and 84th percentiles.

The screening stage (cell11) made this census with single-gate electrostatics, g_v = 2 and the equilibrium
sheet density N0 F0(u) (the carrier statistics before r1.4.0). This stage recomputes it with exactly the model of
every other result: the gate and valley model of the run (double gate, per-material g_v) and the Natori (1994)
two-stream statistics of r1.4.0. It uses the same 128 posterior draws, chosen with the same seed and the same
call as cell11, so the three evaluations below differ only in the device model:

  A  cell11 reproduction : single gate, g_v = 2, carriers = "as_submitted"  (must reproduce data/processed)
  B  bridge              : single gate, g_v = 2, carriers = "natori"
  C  primary             : gate and valley model of this run, carriers = "natori"   -> the census used from now on

Output (OUT/tables): gap_sensitivity_census_r141.csv (read by rev.common.load_inputs, hence by s01 and s05),
                     census_r141.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import numpy as np
import pandas as pd

from rev import config as C
from rev.common import get_logger, load_inputs, run_tech, central, check, show, finish, save_json, Timer
from rev.device_model import compute_fom, make_tech, scale_length, gate_terms

NS = 128          # as cell11
SENS = 0.30       # decades, as cell11 (a factor of 2)


def spread(v):
    lg = np.log10(np.maximum(v, 1e-300))
    return np.percentile(lg, 84, axis=1) - np.percentile(lg, 16, axis=1)


def evaluate(D, Eg, tech, gv=None):
    c = D["cols"]
    tile = lambda a: np.repeat(np.asarray(a)[:, None], Eg.shape[1], axis=1)
    kw = {}
    if gv is not None:
        kw = dict(g_v_e=tile(gv[0]), g_v_h=tile(gv[1]))
    return compute_fom(Eg=Eg, m_dos_e=tile(c["md_e"]), m_dos_h=tile(c["md_h"]), m_cond_e=tile(c["mc_e"]),
                       m_cond_h=tile(c["mc_h"]), eps_ch=tile(c["eps"]), t_ch=tile(c["t"]), tech=tech, **kw)


def describe(log, par, mask, label):
    E = par["E_mean"].to_numpy()
    if mask.sum():
        log.info(f"  {label}: {int(mask.sum())} of {len(mask)} gap sensitive; calibrated gap "
                 f"{E[mask].min():.2f} to {E[mask].max():.2f} eV (median {np.median(E[mask]):.2f}); "
                 f"others median {np.median(E[~mask]):.2f} eV")
    else:
        log.info(f"  {label}: 0 of {len(mask)} gap sensitive")


def main():
    log = get_logger("s15_gap_census")
    D = load_inputs()
    par, n = D["par"], D["n"]
    log.info(f"material set: {n} materials; gate {C.GATE}; valley model {D['valley']}; NS = {NS}; threshold "
             f"{SENS} decades on log10(I_ON/I_OFF), 16th to 84th percentile")

    # the same posterior columns as cell11: default_rng(SEED), first call
    rng = np.random.default_rng(C.SEED)
    gsel = rng.choice(D["Ep"].shape[1], NS, replace=False)
    Eg = np.clip(D["Ep"][D["gi"]][:, gsel], 0.05, None)
    dev = np.abs(Eg.mean(axis=1) - par["E_mean"].to_numpy()) / par["E_mean"].to_numpy()
    check(log, float(np.nanmax(dev)) < 0.25, f"gap draws aligned with the materials (max relative deviation of the "
          f"draw mean from E_mean {float(np.nanmax(dev)):.3f})")

    with Timer(log, "A cell11 reproduction (SG, g_v = 2, as_submitted statistics)"):
        oA = evaluate(D, Eg, make_tech(gate="as_submitted", carriers="as_submitted"))
    with Timer(log, "B bridge (SG, g_v = 2, Natori statistics)"):
        oB = evaluate(D, Eg, make_tech(gate="SG", carriers="natori"))
    gv = None if D.get("gv") is None else (D["gv"]["ge"], D["gv"]["gh"])
    with Timer(log, f"C primary ({C.GATE}, valley {D['valley']}, Natori statistics)"):
        oC = evaluate(D, Eg, run_tech(), gv)

    sA, sB, sC = spread(oA["on_off"]), spread(oB["on_off"]), spread(oC["on_off"])
    gA, gB, gC = sA > SENS, sB > SENS, sC > SENS

    # ---- A must reproduce the stored screening-stage census
    old = pd.read_csv(C.PROC / "gap_sensitivity_census.csv").set_index("uid")
    common = par["uid"].isin(old.index).to_numpy()
    ref = old.loc[par["uid"][common], "spr_gap_on_off"].to_numpy()
    d = np.abs(sA[common] - ref)
    same_class = np.array_equal(gA[common], ref > SENS)
    check(log, common.all() and float(d.max()) < 1e-6 and same_class,
          f"cell11 census reproduced for {int(common.sum())} of {n} materials: max |spread difference| "
          f"{float(d.max()):.1e} decades, classification identical = {same_class}")

    log.info("---- census results ----")
    describe(log, par, gA, "A cell11 model (SG, g_v = 2, as_submitted)")
    describe(log, par, gB, "B SG, g_v = 2, Natori statistics      ")
    describe(log, par, gC, f"C primary ({C.GATE}, {D['valley']}, Natori)     ")

    names = par["comp_key"].to_numpy()
    for lab, a, b in (("A -> C (cell11 census vs primary census)", gA, gC), ("B -> C (gate and valley)", gB, gC),
                      ("A -> B (carrier statistics)", gA, gB)):
        both, lost, gained = int((a & b).sum()), np.where(a & ~b)[0], np.where(~a & b)[0]
        log.info(f"  {lab}: common {both}; only in first {len(lost)}; only in second {len(gained)}")
        if len(lost) and len(lost) <= 40:
            log.info("    only in first : " + ", ".join(f"{names[i]} ({par['E_mean'].iloc[i]:.2f} eV)" for i in lost))
        if len(gained) and len(gained) <= 40:
            log.info("    only in second: " + ", ".join(f"{names[i]} ({par['E_mean'].iloc[i]:.2f} eV)" for i in gained))

    # ---- consistency of the primary census with the feasibility result of the same model
    feas = central(D)["feasible"].ravel()
    inf_in = int((~feas & gC).sum())
    check(log, inf_in == int((~feas).sum()),
          f"all {int((~feas).sum())} materials that miss the off-current specification at central values are gap "
          f"sensitive in the primary census ({inf_in} of them)", warn_only=True)
    E = par["E_mean"].to_numpy()
    if gC.any() and (~gC).any():
        overlap = int(((E > E[gC].min()) & (E < E[gC].max()) & ~gC).sum())
        log.info(f"  primary census: {overlap} gap-insensitive materials lie inside the gap range of the sensitive set "
                 f"(the gap alone does not decide the regime; masses and valley counts set the ambipolar floor)")
    med = lambda m, s: float(np.median(s[m])) if m.any() else float("nan")
    log.info(f"  median 16-84 % spread of log10(I_ON/I_OFF), primary: sensitive {med(gC, sC):.3f} dec, "
             f"insensitive {med(~gC, sC):.4f} dec")

    # ---- Eq. (4): validity of the long-channel form exp(-L_g/2 lambda) (Yan et al. 1992, Eq. 17 assumes exp(L/lambda) >> 1;
    #      they note that L/lambda = 5 to 10 is generally enough for reasonable subthreshold behaviour)
    tech = run_tech()
    lam = scale_length(D["cols"]["eps"], D["cols"]["t"], tech["eps_ox"], tech["EOT"], gate_terms(tech))
    r = tech["L_g"] / lam
    log.info(f"  Eq. (4) natural length ({C.GATE}): L_g/lambda min {r.min():.1f}, 5th percentile {np.percentile(r, 5):.1f}, "
             f"median {np.median(r):.1f}; below 10: {int((r < 10).sum())}; below 5: {int((r < 5).sum())} of {n}")
    lo = np.where(r < 5)[0]
    Ic = central(D)["I_ON"].ravel()
    rank_f = (-(Ic * feas)).argsort().argsort() + 1
    check(log, len(lo) == 0, "every material has L_g/lambda >= 5 (Yan et al. 1992)" if len(lo) == 0 else
          "L_g/lambda < 5, outside the long-channel form of Yan et al. 1992 (Eq. 17): " +
          ", ".join(f"{names[i]} (L_g/lambda {r[i]:.1f}, central rank {rank_f[i]} of {n} under the feasibility rule, "
                    f"meets the specification at central values: {bool(feas[i])})" for i in lo), warn_only=True)
    r_top = r[np.argsort(-Ic * feas)[:30]]
    log.info(f"  L_g/lambda in the central top 30 (feasibility rule): min {r_top.min():.1f}, median {np.median(r_top):.1f}")

    out = pd.DataFrame({
        "uid": par["uid"], "comp_key": par["comp_key"], "E_mean": E,
        "spr_gap_on_off": sC, "spr_gap_I_ON": spread(oC["I_ON"]), "gap_sensitive": gC,
        "spr_gap_on_off_sg_g2_natori": sB, "gap_sensitive_sg_g2_natori": gB,
        "spr_gap_on_off_cell11_model": sA, "gap_sensitive_cell11_model": gA,
        "feasible_central": feas, "Lg_over_lambda": r})
    out.to_csv(C.OUT_TABLES / "gap_sensitivity_census_r141.csv", index=False)
    summ = {"n_materials": n, "NS": NS, "threshold_dec": SENS, "gate": C.GATE, "valley": D["valley"],
            "seed": C.SEED, "posterior_columns_first10": [int(x) for x in gsel[:10]]}
    for k, m in (("primary", gC), ("sg_g2_natori", gB), ("cell11_model", gA)):
        summ[k] = {"n_sensitive": int(m.sum()),
                   "gap_min": float(E[m].min()) if m.any() else None, "gap_max": float(E[m].max()) if m.any() else None,
                   "gap_median_sensitive": float(np.median(E[m])) if m.any() else None,
                   "gap_median_insensitive": float(np.median(E[~m]))}
    save_json(summ, C.OUT_TABLES / "census_r141.json")
    log.info(f"  -> {C.OUT_TABLES / 'gap_sensitivity_census_r141.csv'} (read by load_inputs from now on)")
    show(log, pd.DataFrame([{"census": k, **{kk: summ[k][kk] for kk in ("n_sensitive", "gap_min", "gap_max",
                                                                         "gap_median_sensitive", "gap_median_insensitive")}}
                            for k in ("cell11_model", "sg_g2_natori", "primary")]), "census summary", floatfmt="{:.3f}")
    return finish(log, "s15_gap_census")


if __name__ == "__main__":
    sys.exit(main())
