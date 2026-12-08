"""
s09  Model-form uncertainty: parameter sensitivity, discrepancy term, permittivity.

Addresses the reviewer's general concern about model-form error and checks the slab-approximation
permittivity.

Part 1  Fixed device-model parameters (central values, feasible rule):
        beta in {5, 20}, C_it in {0, 2 uF/cm^2}, uniform g_v in {1, 4}.
        Mean and SD of ln(I_ON ratio): the SD is the material-specific part.
Part 2  Material-specific model discrepancy delta_i ~ LogNormal(0, sigma_delta)
        multiplying I_ON in every draw (Kennedy and O'Hagan 2001). sigma_delta
        from s08 if available, otherwise the grid {0.1, 0.2, 0.3}.
Part 3  Permittivity: slab value eps = 1 + 4 pi alpha / t for reference TMDs
        and h-BN, comparison with data_inputs/permittivity_reference.csv when
        filled, and the ranking and MoS2 validation ratio with eps scaled.

Outputs: OUT/tables/model_form_parameters.csv, model_discrepancy.csv,
         permittivity_check.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import json
import numpy as np
import pandas as pd
from scipy.stats import kendalltau

from rev import config as C
from rev.chem import ckey
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, check, show, finish, run_tech, save_json)
from rev.device_model import make_tech, compute_fom



def overlap(a, b, k):
    return len(set(np.argsort(-a)[:k]) & set(np.argsort(-b)[:k]))


def main():
    log = get_logger("s09_model_form")
    D = load_inputs()
    par = D["par"]
    o0 = central(D)
    I0, f0 = o0["I_ON"].ravel(), o0["feasible"].ravel()
    base = apply_rule(I0, f0, "feasible")

    # ---------------------------------------------------------------- part 1
    alt = "SG" if C.GATE == "DG" else "DG"
    alt_lab = ("gate = SG (submitted form)" if alt == "SG" else "gate = DG (2 C_ox, lambda/sqrt2)")
    n = D["n"]
    c0 = D["cols"]
    eps_static = (1 + 4 * np.pi * (par.alphax + par.alphay) / 2 / par.thickness).to_numpy()
    eps_static = np.where(np.isfinite(eps_static), eps_static, c0["eps"])
    sheet_med = float(np.median((c0["eps"] - 1) * c0["t"]))
    eps_const = 1 + sheet_med / c0["t"]
    full = lambda v: dict(g_v_e=np.full(n, v), g_v_h=np.full(n, v))
    cases = [("beta = 5", dict(tech=run_tech(beta=5.0))), ("beta = 20", dict(tech=run_tech(beta=20.0))),
             ("C_it = 0", dict(tech=run_tech(C_it=0.0))), ("C_it = 2 uF/cm2", dict(tech=run_tech(C_it=2e-2))),
             ("g_v = 1 (all)", full(1.0)), ("g_v = 4 (all)", full(4.0)),
             (alt_lab, dict(tech=run_tech(gate=alt))),
             ("eps_ch static (ionic included)", dict(eps=eps_static)),
             ("eps_ch with constant sheet polarizability", dict(eps=eps_const))]
    if not C.VALLEY_IS_G2:
        cases.insert(4, ("g_v = 2 (all, as submitted)", full(2.0)))
    rows = []
    for lab, kw in cases:
        DD = D
        if "eps" in kw:
            DD = dict(D, cols=dict(c0, eps=kw.pop("eps")))
        o = central(DD, **kw)
        I, fz = o["I_ON"].ravel(), o["feasible"].ravel()
        both = f0 & fz
        r = np.log(I[both] / I0[both])
        cur = apply_rule(I, fz, "feasible")
        rows.append(dict(change=lab, n_feasible=int(fz.sum()), mean_ln_ratio=float(r.mean()),
                         sd_ln_ratio=float(r.std(ddof=1)),
                         kendall_tau_feasible_subset=float(kendalltau(I0[both], I[both]).statistic),
                         top10_overlap=overlap(base, cur, 10), top30_overlap=overlap(base, cur, 30)))
        log.info(f"  {lab:<42} mean ln {rows[-1]['mean_ln_ratio']:+.3f} sd {rows[-1]['sd_ln_ratio']:.3f} "
                 f"tau {rows[-1]['kendall_tau_feasible_subset']:.3f} top10 {rows[-1]['top10_overlap']}/10 "
                 f"top30 {rows[-1]['top30_overlap']}/30")
    rr_ = eps_static / c0["eps"]
    log.info(f"static/electronic in-plane eps: median {np.median(rr_):.2f}, > 2x for {int((rr_ > 2).sum())} of {n}, "
             f"max {rr_.max():.0f} (soft polar modes make the static value unreliable for some materials; "
             "the electronic value stays primary)")
    P1 = pd.DataFrame(rows)
    P1.to_csv(C.OUT_TABLES / "model_form_parameters.csv", index=False)
    show(log, P1, "part 1: fixed device-model parameters changed one at a time (central values, feasible rule)")
    for r in P1.itertuples(index=False):
        check(log, r.top10_overlap >= 8, f"{r.change}: top-10 overlap {r.top10_overlap}/10, tau {r.kendall_tau_feasible_subset:.3f}, "
              f"material-specific SD of ln I_ON {r.sd_ln_ratio:.3f}", warn_only=True)
    dg = P1[P1.change.str.startswith("gate")].iloc[0]
    rDG = np.exp(dg.mean_ln_ratio) if alt == "DG" else np.exp(-dg.mean_ln_ratio)
    log.info(f"gate geometry (this run gate = {C.GATE}, alternative = {alt}): DG/SG I_ON ratio = {rDG:.2f} on average "
             "(Klinkert 2020: 1.9 to 2.3; Ni 2016 MoS2 10 nm: 348/187 = 1.86); "
             f"the ranking is {'nearly ' if dg.kendall_tau_feasible_subset > 0.9 else ''}unchanged "
             f"(tau {dg.kendall_tau_feasible_subset:.3f}) but the top 10 shares {dg.top10_overlap}/10: the SG/DG mislabel "
             "mainly affects absolute currents and comparisons with DG references")

    # ---------------------------------------------------------------- part 2
    sd_path = C.OUT_TABLES / "sigma_delta.json"
    grid = [0.0, 0.1, 0.2, 0.3]
    if sd_path.exists():
        sdel = round(json.loads(sd_path.read_text())["sigma_delta"], 3)
        grid = sorted(set(grid + [sdel]))
        check(log, True, f"sigma_delta from s08 (Klinkert benchmark) = {sdel} added to the grid")
    else:
        check(log, False, "sigma_delta.json from s08 not found: grid only", warn_only=True)
    NS = C.NS_SMALL
    rng = np.random.default_rng(C.SEED + 31)
    f = draw_factors(D, rng, NS, C.SIG_LN_M)
    I, fz = propagate(D, f)
    z = rng.normal(0.0, 1.0, I.shape)
    basis = {sd: "grid" for sd in grid}
    if sd_path.exists():
        basis[sdel] = "s08 total (Klinkert residual)"
        # ---- remove the part of the Klinkert residual that the parameter draws already represent
        c = D["cols"]
        k = np.exp(0.01)
        gkw = {} if D["gv"] is None else dict(g_v_e=D["gv"]["ge"][:, None], g_v_h=D["gv"]["gh"][:, None])
        o1 = compute_fom(Eg=c["Eg"][:, None], m_dos_e=k * c["md_e"][:, None], m_dos_h=k * c["md_h"][:, None],
                         m_cond_e=k * c["mc_e"][:, None], m_cond_h=k * c["mc_h"][:, None],
                         eps_ch=c["eps"][:, None], t_ch=c["t"][:, None], tech=run_tech(), **gkw)
        ok = f0 & o1["feasible"].ravel()
        elast = float(np.median(np.log(o1["I_ON"].ravel()[ok] / I0[ok]) / 0.01))
        good = fz.mean(axis=1) > 0.9
        sd_par = float(np.median(np.nanstd(np.log(np.where(fz, I, np.nan)[good]), axis=1, ddof=1)))
        s2 = C.OUT_TABLES / "sigma_m_empirical.json"
        s_code = json.loads(s2.read_text())["recommendation"]["bracket_low_code_to_code"] if s2.exists() else 0.131
        net_code = float(np.sqrt(max(0.0, sdel ** 2 - (abs(elast) * s_code) ** 2)))
        net_par = float(np.sqrt(max(0.0, sdel ** 2 - sd_par ** 2)))
        show(log, pd.DataFrame([
            dict(quantity="sigma_delta total (s08, Klinkert residual, ln I_ON)", value=sdel),
            dict(quantity="elasticity d ln I_ON / d ln m (median, feasible)", value=elast),
            dict(quantity="code-to-code mass spread sigma_code (s02, Ha-Giustino SOC e)", value=s_code),
            dict(quantity="per-material SD of ln I_ON from the parameter draws (median)", value=sd_par),
            dict(quantity="NET sigma_delta, code-to-code part removed (primary)", value=net_code),
            dict(quantity="NET sigma_delta, all parameter spread removed (lower bound)", value=net_par)]),
            "de-duplicating sigma_delta: the Klinkert residual also contains C2DB-vs-Klinkert band-parameter differences")
        log.info("Rationale: ln I_Klinkert - ln I_model(theta_C2DB) = parameter difference (C2DB vs the reference's own "
                 "DFT) + model-form error. The parameter draws (sigma_ln_m) already sample parameter error, so adding the "
                 "TOTAL residual double counts. Primary: remove the code-to-code part; bound: remove all of it.")
        ci = json.loads(sd_path.read_text()).get("sigma_delta_ci90")
        extra = [(round(net_code, 3), "net of code-to-code mass spread (primary)"),
                 (round(net_par, 3), "net of all parameter spread (lower bound)")]
        if ci:
            extra += [(round(ci[0], 3), "s08 bootstrap 90% CI, low"), (round(ci[1], 3), "s08 bootstrap 90% CI, high")]
        log.info(f"model-form discrepancy (net, primary) {net_code:.3f} vs propagated parameter spread {sd_par:.3f} per "
                 f"material: model-form error is {net_code / sd_par:.1f}x the input uncertainty that the paper propagated")
        for v, b in extra:
            if v not in basis:
                basis[v] = b
        grid = sorted(basis)
        check(log, net_par <= net_code <= sdel, f"sigma_delta bracket: lower bound {net_par:.3f} <= primary "
              f"{net_code:.3f} <= total {sdel:.3f}")
    rows = []
    for sd in grid:
        m, _ = all_metrics(apply_rule(I * np.exp(sd * z), fz, "feasible"), base, NS)
        rows.append(dict(sigma_delta=sd, basis=basis.get(sd, "grid"), **m))
        log.info(f"  sigma_delta={sd:.3f} tau={m['kendall_tau']:.3f} res95={m['resolved_0.95_pct']:.1f}% "
                 f"tied={m['tied_pct']:.1f}% top10={m['top10_retention_pct']:.1f}%")
    P2 = pd.DataFrame(rows)
    P2.to_csv(C.OUT_TABLES / "model_discrepancy.csv", index=False)
    show(log, P2[["sigma_delta", "basis", "kendall_tau", "top10_retention_pct", "resolved_0.95_pct", "tied_pct",
                  "mean_vs_lcb_overlap"]], "part 2: material-specific model discrepancy delta_i ~ LogNormal(0, sigma_delta)")
    t0 = float(P2.loc[P2.sigma_delta == 0, "kendall_tau"].iloc[0])
    for r in P2.itertuples(index=False):
        if r.sigma_delta > 0:
            check(log, t0 - r.kendall_tau <= 0.05, f"sigma_delta = {r.sigma_delta:.3f}: tau {r.kendall_tau:.3f} "
                  f"(drop {t0 - r.kendall_tau:.3f} from the parameter-only value {t0:.3f})", warn_only=True)

    # ---------------------------------------------------------------- part 3
    # The model uses the ELECTRONIC in-plane slab permittivity eps_ch = 1 + 4 pi mean(alpha_x_el, alpha_y_el) / t
    # (C2DB polarizabilities, C2DB atomic thickness t). A slab permittivity depends on the thickness convention;
    # the invariant is the sheet polarizability (eps - 1) * t (Laturia et al. 2018, Eq. 2). It is compared with the
    # reference eps_inf_par (electronic) and, for information, the static eps0_par with the C2DB static value.
    ref_p = C.input_file("permittivity_reference.csv")
    refeps = pd.read_csv(ref_p) if ref_p.exists() else pd.DataFrame(
        columns=["formula", "c2db_uid", "eps_inf_par_ref", "eps0_par_ref", "t_ref_A"])
    for col in ("eps_inf_par_ref", "eps0_par_ref", "t_ref_A"):
        refeps[col] = pd.to_numeric(refeps.get(col), errors="coerce")
    rows = []
    for rr in refeps.itertuples(index=False):
        u = str(rr.c2db_uid)
        s_ = par[par.uid == u]
        if not len(s_):
            continue
        m = s_.iloc[0]
        sheet_el = (m.eps_ch - 1) * m.thickness
        sheet_st = 4 * np.pi * (m.alphax + m.alphay) / 2
        ref_el = (rr.eps_inf_par_ref - 1) * rr.t_ref_A
        ref_st = (rr.eps0_par_ref - 1) * rr.t_ref_A
        rows.append(dict(formula=rr.formula, uid=u, t_c2db_A=m.thickness, eps_el_c2db=m.eps_ch,
                         sheet_el_c2db_A=sheet_el, sheet_el_ref_A=ref_el, ratio_el=sheet_el / ref_el,
                         sheet_static_c2db_A=sheet_st, sheet_static_ref_A=ref_st, ratio_static=sheet_st / ref_st))
    P3 = pd.DataFrame(rows)
    if len(P3) and P3.sheet_el_ref_A.notna().any():
        show(log, P3, "part 3: sheet polarizability (eps - 1) t, C2DB vs reference (A)")
        rel = P3.ratio_el.dropna()
        check(log, rel.between(0.7, 1.3).all(), f"electronic sheet polarizability C2DB/reference: {rel.min():.2f} to "
              f"{rel.max():.2f} (median {rel.median():.2f}) for {len(rel)} materials: a near-common offset, ranking-neutral "
              "(see the eps scaling rows below)", warn_only=True)
    else:
        check(log, False, "permittivity_reference.csv has no reference values yet: the slab permittivity is not checked "
              "against Laturia et al. 2018 / Rostami Osanloo et al. 2022", warn_only=True)
    rows = []
    for scale in (0.6, 0.8, 1.25):
        c = D["cols"]
        gkw = {} if D["gv"] is None else dict(g_v_e=D["gv"]["ge"][:, None], g_v_h=D["gv"]["gh"][:, None])
        oo = compute_fom(Eg=c["Eg"][:, None], m_dos_e=c["md_e"][:, None], m_dos_h=c["md_h"][:, None],
                         m_cond_e=c["mc_e"][:, None], m_cond_h=c["mc_h"][:, None],
                         eps_ch=scale * c["eps"][:, None], t_ch=c["t"][:, None], tech=run_tech(), **gkw)
        cur = apply_rule(oo["I_ON"].ravel(), oo["feasible"].ravel(), "feasible")
        both = f0 & oo["feasible"].ravel()
        rows.append(dict(eps_scale=scale,
                         kendall_tau_vs_primary=float(kendalltau(I0[both], oo['I_ON'].ravel()[both]).statistic),
                         top10_overlap=overlap(base, cur, 10), top30_overlap=overlap(base, cur, 30)))
        log.info(f"  eps x{scale}: tau {rows[-1]['kendall_tau_vs_primary']:.3f}, top10 {rows[-1]['top10_overlap']}/10")
    SC = pd.DataFrame(rows)
    (pd.concat([P3, SC], ignore_index=True) if len(P3) else SC).to_csv(C.OUT_TABLES / "permittivity_check.csv", index=False)
    show(log, SC, "part 3: uniform eps scaling (a common factor)")
    check(log, SC.top10_overlap.min() >= 8, f"global eps scaling 0.6 to 1.25: top-10 overlap "
          f"{SC.top10_overlap.min()} to {SC.top10_overlap.max()} of 10", warn_only=True)
    top_tier_spread(log)
    return finish(log, "s09")


def top_tier_spread(log):
    """How far apart are the shortlisted materials, compared with the model discrepancy? (r1.3.2)
    Uses s01's posterior-mean I_ON (feasible rule; infeasible draws count as 0) and the sigma_delta values of part 2."""
    pf, pd2 = C.OUT_TABLES / "per_material_feasible.csv", C.OUT_TABLES / "model_discrepancy.csv"
    if not (pf.exists() and pd2.exists()):
        log.info("top-tier spread skipped: run s01 and part 2 first")
        return
    d = pd.read_csv(pf).sort_values("mean_I_ON", ascending=False)
    l30 = np.log(d.mean_I_ON.to_numpy()[:30])
    gaps = -np.diff(l30)
    feas = d[d.P_meets_spec >= 0.5]
    sds = pd.read_csv(pd2).set_index("basis").sigma_delta
    sig = {b: float(sds[b]) for b in sds.index if b != "grid"}
    out = dict(source="per_material_feasible.csv (s01, posterior mean I_ON, feasible rule) and model_discrepancy.csv",
               n_materials=int(len(d)), top30_ln_range=float(l30[0] - l30[-1]), top30_ln_sd=float(np.std(l30, ddof=1)),
               top30_max_adjacent_gap=float(gaps.max()), top30_median_adjacent_gap=float(np.median(gaps)),
               top10_ln_range=float(l30[0] - l30[9]), n_feasible_P050=int(len(feas)),
               feasible_ln_sd=float(np.std(np.log(feas.mean_I_ON), ddof=1)),
               adjacent_gaps_below_sigma_delta={b: int((gaps < s).sum()) for b, s in sig.items()},
               sigma_delta=sig)
    save_json(out, C.OUT_TABLES / "top_tier_spread.json")
    log.info(f"top tier (posterior mean, feasible rule, {len(d)} materials): top 30 span {out['top30_ln_range']:.3f} in "
             f"ln I_ON (SD {out['top30_ln_sd']:.3f}, largest adjacent gap {out['top30_max_adjacent_gap']:.3f}); "
             f"SD over the {out['n_feasible_P050']} materials with P(meets spec) >= 0.5: {out['feasible_ln_sd']:.3f}")
    for b, s in sig.items():
        log.info(f"  adjacent top-30 gaps below sigma_delta = {s:.3f} ({b}): "
                 f"{out['adjacent_gaps_below_sigma_delta'][b]} of {len(gaps)}")
    prim = [b for b in sig if "primary" in b]
    if prim:
        s_p = sig[prim[0]]
        k = out["adjacent_gaps_below_sigma_delta"][prim[0]]
        names = d.comp_key.to_numpy()[:30]
        big = [f"rank {i + 1} {names[i]} -> rank {i + 2} {names[i + 1]} (gap {g:.3f})"
               for i, g in enumerate(gaps) if g >= s_p]
        if not big:
            msg = (f"top tier: all {len(gaps)} adjacent top-30 gaps are smaller than the net model discrepancy "
                   f"{s_p:.3f}; the screening separates a top tier but cannot order materials within it")
        else:
            msg = (f"top tier: {k} of {len(gaps)} adjacent top-30 gaps are smaller than the net model discrepancy "
                   f"{s_p:.3f}; the exception(s): " + "; ".join(big) + ". Only these steps exceed sigma_delta; "
                   "the order within each block between them is not resolved")
        check(log, False, msg, warn_only=True)     # a caveat for the text in either case, never a PASS


if __name__ == "__main__":
    sys.exit(main())
