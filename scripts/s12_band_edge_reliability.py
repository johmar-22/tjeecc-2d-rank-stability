"""
s12  Band-edge reliability of the conduction-band masses behind the shortlist (r1.3).

Why
  The device model uses the C2DB conduction mass m_c,e (and m_dos,e), fitted to the band energies within
  about 1 meV of the band extremum. In the on-state the carriers fill tens to hundreds of meV above the
  edge, so a mass from an extremum that is not an isolated parabolic minimum, or that is implausibly light,
  inflates I_ON. Several leaders of the feasible ranking have masses below 0.02 m0 (TlBr, GaTe). This
  stage flags such band edges with criteria that are defined independently of the ranking, and reports
  how the shortlist and the rank-stability statistics change when the flagged materials are set aside.

Flags (conduction band; the model is n-type)
  barrier : C2DB emass.json 'barrier_found' = True (the fitted extremum is not an isolated minimum)
  kp      : implied two-band Kane energy E_P = E_g,dir(PBE) * (1/m_c,e - 1) > 40 eV.
            In the two-band k.p model 1/m* = 1 + E_P/E_g (Kane 1957); measured Kane energies of
            semiconductors lie near 20 to 30 eV, so E_P > 40 eV means the mass is too light for the
            gap. Using the minimum direct PBE gap makes the implied E_P a lower bound (the local
            direct gap at the band-edge k-point can only be larger), so the flag is conservative.
  shallow : C2DB 'extremum_depth' < kT (25.85 meV at 300 K); reported, used only in the strict subset,
            because its definition is the database's own.

Subsets ranked with the SAME Monte Carlo draws as s01 (same random sequence)
  all          : the 754 materials (reproduces s01, feasible rule, when BANDEDGE = all)
  no_kp        : without the kp flag (the physically defined test; this is the set of --bandedge kp)
  no_kp_barrier: also without barrier flags
  strict       : also without shallow flags
The kp test is the primary one: it is defined by device physics, not by a database flag, and it separates
three outliers (implied E_P 79 to 186 eV) from every other material (25 eV or less), so any threshold
between about 26 and 79 eV selects the same materials.

Outputs (OUT/tables): band_edge_reliability.csv, band_edge_subset_metrics.csv, band_edge_top10.csv,
band_edge_reliability.json
"""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, apply_rule,
                        all_metrics, save_json, Timer, check, show, finish, kp_flag)
from rev.valley_table import fetch

KT_MEV = 25.85
EP_MAX = C.EP_MAX_EV


def main():
    log = get_logger("s12_band_edge_reliability")
    D = load_inputs(bandedge="all")          # the diagnostic always looks at all 754 materials
    par, n = D["par"], D["n"]

    # ---------------------------------------------------------------- flags
    files = fetch(par, log)
    rows = []
    for u in par.uid:
        r = dict(uid=u, cb_barrier=np.nan, cb_depth_meV=np.nan, cb_min_emass=np.nan, cb_max_emass=np.nan)
        p = files[u].get("emass.json")
        if p is not None:
            cb = json.loads(p.read_text()).get("cbm", {})
            r.update(cb_barrier=float(bool(cb.get("barrier_found"))) if "barrier_found" in cb else np.nan,
                     cb_depth_meV=cb.get("extremum_depth", np.nan),
                     cb_min_emass=cb.get("min_emass", np.nan), cb_max_emass=cb.get("max_emass", np.nan))
        rows.append(r)
    E = par[["uid", "comp_key", "gap_dir", "E_mean", "cbm_m_cond", "cbm_m_dos_file"]].merge(
        pd.DataFrame(rows), on="uid", how="left")
    E["E_P_implied_eV"], _ = kp_flag(E)
    E["anisotropy"] = E.cb_max_emass / E.cb_min_emass
    E["flag_barrier"] = E.cb_barrier.fillna(0).astype(bool)
    E["flag_kp"] = E.E_P_implied_eV > EP_MAX
    E["flag_shallow"] = E.cb_depth_meV < KT_MEV
    E["unreliable"] = E.flag_barrier | E.flag_kp          # kp or barrier
    E["unreliable_strict"] = E.unreliable | E.flag_shallow
    n_missing = int(E.cb_barrier.isna().sum())
    check(log, n_missing == 0, f"emass.json band-edge fields available for {n - n_missing} of {n} materials",
          warn_only=True)

    o = central(D)
    I0, feas0 = o["I_ON"].ravel(), o["feasible"].ravel()
    ref_all = apply_rule(I0, feas0, "feasible")
    E["I_ON_central"] = I0
    E["feasible_central"] = feas0
    E["rank_central_feasible"] = (-ref_all).argsort().argsort() + 1
    E["fallback_g_v_e"] = D["gv"]["fallback_e"] if D.get("gv") is not None else False
    E.to_csv(C.OUT_TABLES / "band_edge_reliability.csv", index=False)

    cnt = pd.DataFrame([dict(set=lab, n=int(len(s)), barrier=int(s.flag_barrier.sum()), kp=int(s.flag_kp.sum()),
                             shallow=int(s.flag_shallow.sum()), kp_or_barrier=int(s.unreliable.sum()),
                             unreliable_strict=int(s.unreliable_strict.sum()))
                        for lab, s in (("all 754", E), ("central top 30, feasible", E[E.rank_central_feasible <= 30]),
                                       ("central top 10, feasible", E[E.rank_central_feasible <= 10]))])
    show(log, cnt, "band-edge flags (conduction band)")
    top = E[E.rank_central_feasible <= 30].sort_values("rank_central_feasible")
    show(log, top[["rank_central_feasible", "comp_key", "uid", "gap_dir", "cbm_m_cond", "cb_min_emass", "anisotropy",
                   "E_P_implied_eV", "cb_depth_meV", "flag_barrier", "flag_kp", "flag_shallow", "fallback_g_v_e"]],
         "central top 30 (feasible rule) with band-edge flags")
    bad10 = top[(top.rank_central_feasible <= 10) & top.flag_kp]
    ep_sorted = np.sort(E.E_P_implied_eV.to_numpy())[::-1]
    log.info(f"implied Kane energies, largest five: {np.round(ep_sorted[:5], 1).tolist()} eV; median "
             f"{np.median(ep_sorted):.1f} eV; the threshold sits in the gap between the third and fourth values")
    check(log, len(bad10) == 0, f"{len(bad10)} of the central top 10 have a conduction mass too light for their gap "
          f"(E_P > {EP_MAX:g} eV): " + "; ".join(f"{r.comp_key} (rank {r.rank_central_feasible}, m_c "
          f"{r.cbm_m_cond:.4f}, E_P {r.E_P_implied_eV:.0f} eV{', barrier' if r.flag_barrier else ''})"
          for r in bad10.itertuples()), warn_only=True)

    # ---------------------------------------------------------------- Monte Carlo, s01 random sequence
    NS = C.NS_MAIN
    rng = np.random.default_rng(C.SEED)
    rng.normal(0.0, C.SIG_LN_M, (n, 64)); rng.normal(0.0, C.SIG_LN_EPS, (n, 64))
    rng.choice(D["Ep"].shape[1], 64, replace=False)            # same calls as s01, so the draws match
    with Timer(log, f"propagate {n} x {NS}"):
        f = draw_factors(D, rng, NS, C.SIG_LN_M)
        I, feas = propagate(D, f)
    F_all = apply_rule(I, feas, "feasible")

    out, tops = [], []
    names = par["comp_key"].to_numpy()
    for lab, keep in (("all", np.ones(n, bool)), ("no_kp", ~E.flag_kp.to_numpy()),
                      ("no_kp_barrier", ~E.unreliable.to_numpy()), ("strict", ~E.unreliable_strict.to_numpy())):
        idx = np.where(keep)[0]
        m, x = all_metrics(F_all[idx], ref_all[idx], NS)
        out.append(dict(subset=lab, n_materials=int(len(idx)), **m))
        for r in range(10):
            a, b = idx[x["top_mean"][r]], idx[x["top_lcb"][r]]
            tops.append(dict(subset=lab, rank=r + 1, mean_comp=names[a], mean_I_ON=float(x["mean"][x["top_mean"][r]]),
                             mean_fallback_g_v_e=bool(E.fallback_g_v_e.iloc[a]), lcb_comp=names[b],
                             lcb_I_ON_p10=float(x["lcb"][x["top_lcb"][r]])))
    M = pd.DataFrame(out)
    T = pd.DataFrame(tops)
    M.to_csv(C.OUT_TABLES / "band_edge_subset_metrics.csv", index=False)
    T.to_csv(C.OUT_TABLES / "band_edge_top10.csv", index=False)
    show(log, M[["subset", "n_materials", "kendall_tau", "top10_retention_pct", "top20_retention_pct",
                 "resolved_0.95_pct", "tied_pct", "entropy_median_top30", "mean_vs_lcb_overlap"]],
         "rank stability by subset (feasible rule, sigma_ln_m = 0.20, same draws as s01)")
    show(log, T.pivot(index="rank", columns="subset", values="mean_comp")[["all", "no_kp", "no_kp_barrier", "strict"]],
         "top 10 by posterior mean, per subset")

    s01p = C.OUT_TABLES / "s01_metrics.json"
    if s01p.exists() and C.BANDEDGE == "all":
        t01 = json.load(open(s01p))["results"]["feasible"]["kendall_tau"]
        t12 = float(M.loc[M.subset == "all", "kendall_tau"].iloc[0])
        check(log, abs(t12 - t01) < 1e-6, f"full set reproduces s01 (same draws): tau {t12:.4f} vs {t01:.4f}")
    ov = len(set(T[(T.subset == "all")].mean_comp) & set(T[(T.subset == "no_kp")].mean_comp))
    nk = int(E.flag_kp.sum())
    ma, mk = M.set_index("subset").loc["all"], M.set_index("subset").loc["no_kp"]
    check(log, ov >= 7, f"top 10 without the {nk} kp-flagged materials shares {ov} of 10 with the full top 10 "
          f"(the flagged ones leave by construction)", warn_only=True)
    check(log, abs(mk["top10_retention_pct"] - ma["top10_retention_pct"]) < 5 and
          abs(mk["resolved_0.95_pct"] - ma["resolved_0.95_pct"]) < 5,
          f"rank-stability statistics without the {nk} kp-flagged materials: top-10 retention "
          f"{ma['top10_retention_pct']:.1f} -> {mk['top10_retention_pct']:.1f}%, resolved(0.95) "
          f"{ma['resolved_0.95_pct']:.1f} -> {mk['resolved_0.95_pct']:.1f}%, tau {ma['kendall_tau']:.3f} -> "
          f"{mk['kendall_tau']:.3f}" + ("" if abs(mk["top10_retention_pct"] - ma["top10_retention_pct"]) < 5 else
          ": the full-set statistics are carried partly by leaders whose masses fail the test"), warn_only=True)
    save_json(dict(kT_meV=KT_MEV, E_P_max_eV=EP_MAX, counts=cnt.to_dict("records"),
                   metrics=M.to_dict("records"), top10_overlap_all_vs_no_kp=ov,
                   kp_flagged=E.loc[E.flag_kp, "comp_key"].tolist(),
                   flagged_top10=bad10.comp_key.tolist(),
                   basis="two-band k.p (Kane 1957): 1/m* = 1 + E_P/E_g; E_g = minimum direct PBE gap (lower bound "
                         "on the implied E_P); C2DB emass barrier_found and extremum_depth fields"),
              C.OUT_TABLES / "band_edge_reliability.json")
    return finish(log, "s12")


if __name__ == "__main__":
    sys.exit(main())
