"""
s00  Reproduction gate.

Before any revised number is produced, confirm that this package reproduces
the SUBMITTED results from the same inputs:
  1. device-model unit tests (cell10 set + revision additions)
  2. central figures of merit identical to device_parameters.parquet
  3. Section 5.2 statistics with the cell13 random sequence:
       15.4 % resolved, 21.4 % tied, entropy 0.812 / 0.561, overlap 4/10
  4. Table 3 validation ratios identical to table8_validation_real.csv
If any check fails the orchestrator stops, because a revised number is only
meaningful as a change relative to a reproduced baseline.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.chem import ckey
from rev.common import (get_logger, load_inputs, central, draw_factors, propagate, all_metrics, save_json,
                        check, show, finish, WARN)
from rev.device_model import run_unit_tests, compute_fom, make_tech, flux_integral_check
from rev.common import run_tech
# s00 reproduces the submitted manuscript, whatever config.GATE is: one gate, g_v = 2 and the carrier
# statistics of the submitted code (cell10). Every analysis stage uses the corrected Natori statistics.
SUB = make_tech(gate="as_submitted", carriers="as_submitted")



def main():
    log = get_logger("s00_reproduce_and_check")
    res = {}

    log.info("1. unit tests")
    res["unit_tests"] = check(log, run_unit_tests(lambda m: log.info(m.replace("[PASS]", "ok  ").replace("[FAIL]", "BAD "))),
                              "device-model unit tests (cell10 set + revision additions, gate tests k and l)")

    log.info("2. central figures of merit vs stored device_parameters.parquet")
    D = load_inputs(valley="g2", bandedge="all")
    par = D["par"]
    o = central(D, tech=SUB)
    d_on = np.max(np.abs(o["I_ON"].ravel() / par["I_ON"].to_numpy() - 1))
    d_off = np.max(np.abs(o["I_OFF"].ravel() / par["I_OFF"].to_numpy() - 1))
    res["central_identical"] = check(log, d_on < 1e-9 and d_off < 1e-9,
        f"central I_ON / I_OFF identical to device_parameters.parquet (max rel. diff {d_on:.1e} / {d_off:.1e}, {len(par)} materials)")

    log.info("3. Section 5.2 statistics with the cell13 random sequence")
    if C.QUICK or C.NS_MAIN != 2000:
        WARN(log, "QUICK mode or NS != 2000: exact reproduction of Section 5.2 not possible, check skipped")
        res["section52_reproduced"] = None
    else:
        rng = np.random.default_rng(C.SEED)
        rng.normal(0.0, C.SIG_LN_M, (D["n"], 64)); rng.normal(0.0, C.SIG_LN_EPS, (D["n"], 64))
        rng.choice(D["Ep"].shape[1], 64, replace=False)          # cell13 near-tie draws
        f = draw_factors(D, rng, 2000, C.SIG_LN_M)
        I, _ = propagate(D, f, tech=SUB)
        m, _ = all_metrics(I, o["I_ON"].ravel(), 2000)
        got = dict(resolved_095=round(m["resolved_0.95_pct"], 1), tied=round(m["tied_pct"], 1),
                   entropy_all=round(m["entropy_median_all"], 3),
                   entropy_top30=round(m["entropy_median_top30"], 3), lcb_overlap=m["mean_vs_lcb_overlap"])
        res["section52"] = got
        show(log, pd.DataFrame([dict(source="published", **C.PUBLISHED), dict(source="this package", **got)]),
             "Section 5.2 statistics")
        res["section52_reproduced"] = check(log, got == C.PUBLISHED, "Section 5.2 statistics reproduced exactly")

    log.info("4. Table 3 validation ratios vs table8_validation_real.csv")
    val = pd.read_csv(C.PROC / "table8_validation_real.csv")
    ok = True
    rows = []
    for r in val.itertuples(index=False):
        sub = par[par["comp_key"] == ckey(r.formula)]
        m_ = sub.iloc[0]
        tech = make_tech(L_g=r.L_g * 1e-9, V_DD=r.V_DD, EOT=r.EOT * 1e-9, I_OFF=r.I_OFF_uA, carriers="as_submitted")
        out = compute_fom(Eg=np.array([[m_.E_mean]]), m_dos_e=np.array([[m_.cbm_m_dos_file]]),
                          m_dos_h=np.array([[m_.vbm_m_dos_file]]), m_cond_e=np.array([[m_.cbm_m_cond]]),
                          m_cond_h=np.array([[m_.vbm_m_cond]]), eps_ch=np.array([[m_.eps_ch]]),
                          t_ch=np.array([[m_.t_ch_m]]), tech=tech)
        ion = float(out["I_ON"][0, 0])
        same = abs(ion / r.I_ON_model - 1) < 1e-9
        ok &= same
        rows.append(dict(formula=r.formula, cls=r.cls, L_g=r.L_g, I_ON_model=ion, I_ON_stored=r.I_ON_model, identical=same))
    show(log, pd.DataFrame(rows), "Table 3 currents, recomputed vs stored")
    res["validation_identical"] = check(log, ok, "Table 3 model currents identical to table8_validation_real.csv")

    log.info("5. Natori statistics against a direct k-space integration, every material of this run at its own off and on point")
    D2 = load_inputs()                                    # the run's material set and valley model
    c2, gv = D2["cols"], D2["gv"]
    ge = np.full(D2["n"], 2.0) if gv is None else gv["ge"]
    gh = np.full(D2["n"], 2.0) if gv is None else gv["gh"]
    rows_all = []
    for label, tech in (("natori", run_tech()), ("as_submitted", run_tech(carriers="as_submitted"))):
        sel = np.arange(D2["n"]) if label == "natori" else np.argsort(-central(D2)["I_ON"].ravel())[:10]
        o = compute_fom(Eg=c2["Eg"][sel, None], m_dos_e=c2["md_e"][sel, None], m_dos_h=c2["md_h"][sel, None],
                        m_cond_e=c2["mc_e"][sel, None], m_cond_h=c2["mc_h"][sel, None], eps_ch=c2["eps"][sel, None],
                        t_ch=c2["t"][sel, None], tech=tech, g_v_e=ge[sel, None], g_v_h=gh[sel, None], return_u=True)
        up = [dict(off=float(o["u_off"][j, 0]), on=float(o["u_on"][j, 0])) for j in range(len(sel))]
        fr = pd.DataFrame(flux_integral_check(c2["Eg"][sel], c2["md_e"][sel], c2["md_h"][sel], c2["mc_e"][sel],
                                              c2["mc_h"][sel], ge[sel], gh[sel], up, tech))
        fr["uid"] = D2["par"].uid.to_numpy()[sel][fr["index"].to_numpy()]
        fr["comp_key"] = D2["par"].comp_key.to_numpy()[sel][fr["index"].to_numpy()]
        fr["carriers"] = label
        rows_all.append(fr)
        dn = float(np.max(np.abs(np.r_[fr.n_ratio, fr.p_ratio] - 1)))
        di = float(np.max(np.abs(np.r_[fr.In_ratio, fr.Ip_ratio] - 1)))
        log.info(f"  {label:<13} {len(sel)} materials x 2 points: max |ratio - 1| density {dn:.2e}, current {di:.2e}; "
                 f"median I_n ratio {np.median(fr.In_ratio):.4f}, median n_s ratio at the on point "
                 f"{np.median(fr.loc[fr.point == 'on', 'n_ratio']):.4f}")
        if label == "natori":
            res["flux_integral_identical"] = check(log, dn < 1e-4 and di < 5e-3,
                f"Natori statistics match the k-space integral for all {len(sel)} materials of this run at their off and on "
                f"points (density within {dn:.1e}, current within {di:.1e}; the current tolerance 5e-3 covers the "
                f"0.38 percent error of the Bednarczyk F1/2)")
        else:
            check(log, di > 0.5, f"the submitted statistics fail the same test (current off by a factor "
                  f"{np.median(fr.In_ratio):.3f} for the 10 leading materials): the check detects the r1.3.3 error")
    pd.concat(rows_all).to_csv(C.OUT_TABLES / "flux_integral_check.csv", index=False)

    passed = all(v is not False for k, v in res.items() if k.endswith(("tests", "identical", "reproduced")))
    res["PASS"] = bool(passed)
    save_json(res, C.OUT_TABLES / "s00_reproduction.json")
    check(log, passed, "REPRODUCTION GATE (all checks above)")
    return finish(log, "s00")


if __name__ == "__main__":
    sys.exit(main())
