"""
s08  Is the full-band correction common across materials?

Addresses reviewer comment 2 and the reviewer's general concern about model-form error.

Input: data_inputs/fullband_reference.csv, filled from
  Klinkert C, Szabo A, Stieger C, Campi D, Marzari N, Luisier M,
  ACS Nano 14, 8605 (2020), doi:10.1021/acsnano.0c02983
  Table 1 (single-gate, 13 materials, n and p) and Table 2 (double-gate, top
  performers), all at L_g = 15 nm, EOT = 0.6 nm, V_DD = 0.7 V, I_OFF = 0.1 uA/um,
  quasi-ballistic DFT+NEGF (fictitious e-ph scattering only to remove NDR),
  best of the two in-plane transport directions.
Rows with use = False have no C2DB counterpart of the same polymorph and are skipped.

For every usable row the model is run at that row's own corner AND gate geometry
(gate = SG or DG in rev.device_model), with two mass choices:
  harmonic  : m_c = harmonic mean of the in-plane masses (the submitted model)
  best-dir  : m_c = lightest principal mass, matching Klinkert's choice of the
              better transport direction
Reported:
  ln(model / reference): the median within each corner (carrier x gate) is the
  COMMON correction; the spread of the residuals after removing it is the
  MATERIAL-SPECIFIC part sigma_delta that can reorder a ranking
  Kendall tau_b between model and reference orderings within each corner
  DG/SG ratio of the model vs Klinkert (As4, P4), a direct test of the gate geometry
sigma_delta (harmonic, the model as used for ranking) goes to sigma_delta.json and
is used by s09 as the model-discrepancy term (Kennedy and O'Hagan 2001).
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from rev import config as C
from rev.common import get_logger, load_inputs, save_json, check, show, finish
from rev.device_model import compute_fom, compute_fom_ptype, make_tech

KLINKERT_DG_SG = (1.9, 2.3)   # Klinkert 2020, text accompanying Table 2: DG I_ON is 1.9 to 2.3 x SG


def run_row(m, r, mass, gv=None):
    tech = make_tech(L_g=r.L_g_nm * 1e-9, EOT=r.EOT_nm * 1e-9, V_DD=r.V_DD, I_OFF=r.I_OFF_uA_um, gate=r.gate)
    p = str(r.carrier).lower() == "p"
    fn = compute_fom_ptype if p else compute_fom
    mce = m.cbm_min_emass if mass == "best-dir" else m.cbm_m_cond
    mch = m.vbm_min_emass if mass == "best-dir" else m.vbm_m_cond
    o = fn(Eg=np.array([[m.E_mean]]), m_dos_e=np.array([[m.cbm_m_dos_file]]), m_dos_h=np.array([[m.vbm_m_dos_file]]),
           m_cond_e=np.array([[mce]]), m_cond_h=np.array([[mch]]),
           eps_ch=np.array([[m.eps_ch]]), t_ch=np.array([[m.t_ch_m]]), tech=tech,
           **({} if gv is None else dict(g_v_e=np.array([[gv[0]]]), g_v_h=np.array([[gv[1]]]))))
    return float(o["I_ON"][0, 0]), float(o["SS"][0, 0]), bool(o["feasible"][0, 0])


def spread(res):
    res = np.asarray(res, float)
    return float(1.4826 * np.median(np.abs(res - np.median(res)))), float(np.std(res, ddof=1))


def _gv_source(gvt, i, side):
    """Where the valley count of row i comes from: HSE mesh, documented override, or sampled fallback (median)."""
    if bool(gvt.get(f"override_{side}", np.zeros(i + 1, bool))[i]):
        return "override (documented)"
    return "fallback median" if bool(gvt.get(f"fallback_{side}", gvt["fallback"])[i]) else "HSE"


def main():
    log = get_logger("s08_fullband_benchmark")
    p = C.input_file("fullband_reference.csv")
    if not p.exists():
        check(log, False, "data_inputs/fullband_reference.csv not found: s08 skipped", warn_only=True)
        return finish(log, "s08")
    ref = pd.read_csv(p)
    use = ref["use"].astype(str).str.lower().isin(["true", "1", "yes"])
    log.info(f"fullband_reference.csv: {len(ref)} rows, {int(use.sum())} usable; skipped (no same-polymorph C2DB "
             f"entry): {', '.join(sorted(set(ref.loc[~use, 'formula'])))}")
    tr = sorted(set(ref.loc[use, "transport"].astype(str)))
    check(log, not any(t.lower().startswith("diss") for t in tr),
          f"reference transport: {tr}", warn_only=True)
    ref = ref[use]
    D = load_inputs()
    par = D["par"].set_index("uid")
    missing = sorted(set(ref.c2db_uid) - set(par.index))
    check(log, not missing, f"all {ref.c2db_uid.nunique()} reference uids are in the 754-material set"
          + (f" (missing: {missing})" if missing else ""))
    ref = ref[ref.c2db_uid.isin(par.index)]

    gvt = D["gv"]
    pos = {u: i for i, u in enumerate(D["par"].uid)}
    rows = []
    for r in ref.itertuples(index=False):
        m = par.loc[r.c2db_uid]
        gvp = None if gvt is None else (float(gvt["ge"][pos[r.c2db_uid]]), float(gvt["gh"][pos[r.c2db_uid]]))
        variants = [("harmonic", gvp), ("best-dir", gvp)] + ([("harmonic, g_v = 2", (2.0, 2.0))] if gvp else [])
        for mass, gv in variants:
            I, SS, fz = run_row(m, r, mass.split(",")[0], gv)
            rows.append(dict(formula=r.formula, uid=r.c2db_uid, carrier=r.carrier, gate=r.gate, mass=mass,
                             g_v=(2.0 if gv is None else (gv[1] if r.carrier == "p" else gv[0])),
                             g_v_source=("g_v = 2" if gv is None or mass.endswith("= 2") else
                                         _gv_source(gvt, pos[r.c2db_uid], "h" if r.carrier == "p" else "e")),
                             I_ON_ref=r.I_ON_ref_uA_um, I_ON_model=I, SS_ref=r.SS_ref_mV_dec, SS_model=SS,
                             feasible_model=fz, ln_ratio=np.log(I / r.I_ON_ref_uA_um) if I > 0 else np.nan))
    R = pd.DataFrame(rows)
    nf = int((~R.feasible_model).sum())
    check(log, nf == 0, f"model meets the I_OFF target for every reference row ({nf} infeasible)", warn_only=True)
    R = R[R.feasible_model].copy()
    R["corner"] = R.carrier + "-" + R.gate
    R["residual"] = R.ln_ratio - R.groupby(["mass", "corner"]).ln_ratio.transform("median")
    R.to_csv(C.OUT_TABLES / "fullband_comparison.csv", index=False)
    show(log, R[R.mass == "harmonic"].drop(columns=["mass", "feasible_model"]),
         f"model vs Klinkert 2020, harmonic m_c, valley model {C.VALLEY}, each row at its own gate geometry")
    show(log, R[R.mass == "best-dir"][["formula", "carrier", "gate", "I_ON_ref", "I_ON_model", "ln_ratio", "residual"]],
         "model vs Klinkert 2020, best-direction m_c")

    # ---- per corner: common offset, spread, tau
    cs = []
    for (mass, corner), g in R.groupby(["mass", "corner"]):
        kt = kendalltau(g.I_ON_ref, g.I_ON_model) if len(g) >= 5 else None
        t = float(kt.statistic) if kt is not None else np.nan
        cs.append(dict(mass=mass, corner=corner, n=len(g), common_factor=float(np.exp(g.ln_ratio.median())),
                       sd_ln_IONref=float(np.std(np.log(g.I_ON_ref), ddof=1)) if len(g) > 1 else np.nan,
                       sd_ln_IONmodel=float(np.std(np.log(g.I_ON_model), ddof=1)) if len(g) > 1 else np.nan,
                       kendall_tau=t, tau_p_value=float(kt.pvalue) if kt is not None else np.nan))
    CS = pd.DataFrame(cs)
    show(log, CS, "per corner: common factor (model/reference), spreads, Kendall tau (n >= 5 only)")

    out = dict(source="Klinkert et al., ACS Nano 14, 8605 (2020), Tables 1 and 2", by_corner=cs)
    for mass in [m_ for m_ in ("harmonic", "best-dir", "harmonic, g_v = 2") if m_ in set(R["mass"])]:
        g = R[(R.mass == mass) & (R.gate == "SG")]           # SG corners have n = 9 per carrier
        rob, pl = spread(g.residual)
        out[mass] = dict(n=int(len(g)), sigma_delta_robust=rob, sigma_delta_plain=pl,
                         between_material_sd_ln_IONref=float(np.std(np.log(g.I_ON_ref) -
                                                                   np.log(g.I_ON_ref).groupby(g.corner).transform("median"),
                                                                   ddof=1)))
        log.info(f"{mass:<9}: material-specific sigma_delta robust {rob:.3f}, plain {pl:.3f} (n = {len(g)}, SG n+p, "
                 f"corner medians removed); between-material SD of ln I_ON(ref) "
                 f"{out[mass]['between_material_sd_ln_IONref']:.3f}")
    h = out["harmonic"]
    out["sigma_delta"] = max(h["sigma_delta_robust"], h["sigma_delta_plain"])   # conservative: larger of the two
    out["sigma_delta_basis"] = (f"harmonic m_c, valley model {C.VALLEY}, SG rows, larger of robust and plain SD of "
                                "corner-centred ln(model/ref)")
    if "harmonic, g_v = 2" in out:
        g2 = out["harmonic, g_v = 2"]
        s2 = max(g2["sigma_delta_robust"], g2["sigma_delta_plain"])
        check(log, out["sigma_delta"] <= s2 + 1e-9, f"valley model g_eff vs g_v = 2 against full-band NEGF: sigma_delta "
              f"{out['sigma_delta']:.3f} vs {s2:.3f} (lower is closer to Klinkert); {int(((R.g_v_source == 'fallback median') & (R.gate == 'SG') & (R.mass == 'harmonic')).sum())} "
              f"of the {int(((R.gate == 'SG') & (R.mass == 'harmonic')).sum())} SG rows behind sigma_delta use the fallback median, "
              "so this comparison tests the fallback as much as the HSE g_eff", warn_only=True)
    res_h = R[(R.mass == "harmonic") & (R.gate == "SG")].residual.to_numpy()
    rng = np.random.default_rng(C.SEED + 8)
    bs = [max(spread(b)) for b in (rng.choice(res_h, len(res_h)) for _ in range(4000))]
    out["sigma_delta_ci90"] = [float(np.percentile(bs, 5)), float(np.percentile(bs, 95))]
    log.info(f"sigma_delta passed to s09 = {out['sigma_delta']:.3f} (bootstrap 90% CI {out['sigma_delta_ci90'][0]:.3f} "
             f"to {out['sigma_delta_ci90'][1]:.3f}, n = {len(res_h)} residuals from 9 materials)")
    check(log, out["sigma_delta"] < h["between_material_sd_ln_IONref"],
          f"material-specific model error ({out['sigma_delta']:.2f}) vs between-material spread of the reference "
          f"I_ON ({h['between_material_sd_ln_IONref']:.2f}): the model error is "
          f"{'LARGER' if out['sigma_delta'] >= h['between_material_sd_ln_IONref'] else 'smaller'} than the "
          "differences it is asked to rank", warn_only=True)
    check(log, False, "range restriction: every Klinkert reference lies between 3.2 and 5.4 mA/um (SG); these are "
          "pre-selected top performers, so tau here is attenuated and sigma_delta is estimated on a narrow, "
          "favourable subset", warn_only=True)
    for r_ in cs:
        if r_["mass"] == "harmonic" and np.isfinite(r_["kendall_tau"]):
            check(log, r_["tau_p_value"] < 0.05, f"corner {r_['corner']}: model ordering vs Klinkert, "
                  f"tau = {r_['kendall_tau']:.2f}, p = {r_['tau_p_value']:.2f} (n = {r_['n']}); "
                  f"{'significant' if r_['tau_p_value'] < 0.05 else 'NOT distinguishable from no ordering at n = 9'}",
                  warn_only=True)

    # ---- DG / SG ratio: direct test of the gate geometry
    dgsg = []
    for (f_, car, mass), g in R.groupby(["formula", "carrier", "mass"]):
        if set(g.gate) >= {"SG", "DG"}:
            sg, dg = g[g.gate == "SG"].iloc[0], g[g.gate == "DG"].iloc[0]
            dgsg.append(dict(formula=f_, carrier=car, mass=mass, ref_DG_over_SG=dg.I_ON_ref / sg.I_ON_ref,
                             model_DG_over_SG=dg.I_ON_model / sg.I_ON_model))
    G = pd.DataFrame(dgsg)
    out["dg_over_sg"] = dgsg
    if len(G):
        show(log, G, "DG/SG on-current ratio: Klinkert vs model (model run with gate = SG and gate = DG)")
        lo, hi = KLINKERT_DG_SG
        gh = G[G.mass == "harmonic"]
        ok = gh.model_DG_over_SG.between(lo - 0.1, hi + 0.1).all()
        check(log, ok, f"model DG/SG ratios {', '.join(f'{v:.2f}' for v in gh.model_DG_over_SG)} lie within "
              f"Klinkert's stated {lo} to {hi} (+-0.1): the gate option reproduces the geometry effect", warn_only=True)
    save_json(out, C.OUT_TABLES / "sigma_delta.json")
    return finish(log, "s08")


if __name__ == "__main__":
    sys.exit(main())
