"""
s02  Empirical effective-mass dispersion from second first-principles sources.

Addresses reviewer comment 8 and the statement of the submitted manuscript (Section 5.4) that no
second source of band masses exists.

Sources (data_inputs/, all bundled and filled):
  rasmussen_thygesen_2015_table5.csv   G0W0 (+SOC) masses, 51 TMD/TMO monolayers, Table 5
                                       (principal directions -> DOS mass sqrt(m1 m2))
  ha_giustino_2024_SI.csv              conductivity masses x/y of 166 (no SOC, Suppl. Table 1)
                                       and 95 (SOC, Suppl. Table 2) Materials Cloud monolayers,
                                       matched to C2DB uids (composition, formula units, gap)
  kormanyos_2015_table3_cb_masses.csv  PBE vs HSE K-valley masses, 6 TMDs (no C2DB involved)

For each comparison r = ln(m_C2DB / m_other):
  median(r)         COMMON part: shifts every material, cannot reorder
  1.4826 * MAD(r)   MATERIAL-SPECIFIC part (robust), what reorders a ranking
  SD(r), tail       fraction of materials with |r - median| > 3 robust SD
What each comparison measures:
  Ha-Giustino       same functional (PBE), different code and a 300 K thermal average:
                    a LOWER bound on the material-specific uncertainty
  Rasmussen-Thygesen G0W0 vs PBE: level of theory, closer to "error vs reality"
The recommended sigma is the Rasmussen-Thygesen electron value; the bracket
[Ha-Giustino SOC, Rasmussen-Thygesen] is reported alongside it.

Outputs: OUT/tables/empirical_mass_pairs.csv, sigma_m_empirical.json
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.chem import ckey
from rev.common import get_logger, save_json, check, show, finish

PHASE_TO_LAYERGROUP = {"2H": "p-6m2", "1T": "p-3m1"}


def robust(r, n_boot=2000, seed=C.SEED):
    r = np.asarray(r, float)
    r = r[np.isfinite(r)]
    if len(r) < 3:
        return dict(n=int(len(r)))
    med = float(np.median(r))
    mad = float(1.4826 * np.median(np.abs(r - med)))
    rng = np.random.default_rng(seed)
    bs = [1.4826 * np.median(np.abs(s - np.median(s))) for s in (rng.choice(r, len(r)) for _ in range(n_boot))]
    return dict(n=int(len(r)), common_median=med, specific_robust_sd=mad,
                specific_robust_sd_90ci=[float(np.percentile(bs, 5)), float(np.percentile(bs, 95))],
                plain_sd=float(np.std(r, ddof=1)),
                tail_fraction=float(np.mean(np.abs(r - med) > 3 * mad)) if mad > 0 else 0.0)


def main():
    log = get_logger("s02_empirical_mass_sigma")
    dev = pd.read_parquet(C.PROC / "c2db_device_ready.parquet").dropna(subset=["cbm_m_dos_file", "vbm_m_dos_file"])
    devi = dev.set_index("uid")
    out, pairs, summ = {}, [], []

    # ---------------------------------------------------------------- Rasmussen & Thygesen
    rt = pd.read_csv(C.input_file("rasmussen_thygesen_2015_table5.csv"))
    check(log, len(rt) == 51, f"Rasmussen-Thygesen Table 5: {len(rt)} rows read (paper lists 51)")
    rt["comp_key"] = rt["formula"].map(ckey)
    rt["layergroup"] = rt["phase"].map(PHASE_TO_LAYERGROUP)
    m = rt.merge(dev[["uid", "comp_key", "layergroup", "cbm_m_dos_file", "vbm_m_dos_file"]],
                 on=["comp_key", "layergroup"], how="inner")
    dup = m.duplicated(["phase", "formula"], keep=False)
    m = m[~dup]
    check(log, len(m) >= 20, f"Rasmussen-Thygesen: {len(m)} materials matched to C2DB (composition + layer group)",
          warn_only=True)
    for car, a, b, col in (("e", "me_1", "me_2", "cbm_m_dos_file"), ("h", "mh_1", "mh_2", "vbm_m_dos_file")):
        ok = (m[[a, b]] > 0).all(axis=1) & (m[[a, b]] < 10).all(axis=1)
        mdos = np.sqrt(m[a] * m[b])
        r = np.log(m[col] / mdos)
        out[f"rasmussen_thygesen_{car}"] = robust(r[ok])
        summ.append(dict(comparison="C2DB PBE vs G0W0 (Rasmussen-Thygesen 2015)", carrier=car, mass="DOS",
                         **{k: v for k, v in out[f'rasmussen_thygesen_{car}'].items() if k != 'specific_robust_sd_90ci'}))
        for u, f_, v1, v2, rr, k in zip(m.uid, m.formula, m[col], mdos, r, ok):
            pairs.append(dict(source="Rasmussen-Thygesen 2015 (G0W0)", carrier=car, uid=u, formula=f_,
                              m_c2db=v1, m_other=v2, ln_ratio=rr, used=bool(k)))

    # ---------------------------------------------------------------- Ha & Giustino
    hg = pd.read_csv(C.input_file("ha_giustino_2024_SI.csv"))
    nS1, nS2 = int(hg.table.str.startswith("S1").sum()), int(hg.table.str.startswith("S2").sum())
    check(log, nS1 == 166 and nS2 == 95, f"Ha-Giustino Supplementary Tables 1 and 2: {nS1} and {nS2} rows (paper: 166 and 95)")
    hgm = hg[hg.c2db_uid.notna() & (hg.c2db_uid.astype(str) != "")]
    show(log, hgm.groupby(["table", "match_quality"]).size().reset_index(name="n"), "Ha-Giustino rows matched to C2DB")
    for tab, lab in (("S2", "with SOC (Suppl. Table 2)"), ("S1", "no SOC (Suppl. Table 1)")):
        s = hgm[hgm.table.str.startswith(tab)]
        for car, a, b, col in (("e", "me_x", "me_y", "cbm_m_cond"), ("h", "mh_x", "mh_y", "vbm_m_cond")):
            mc_other = 2.0 / (1.0 / s[a] + 1.0 / s[b])          # harmonic mean, same definition as C2DB m_cond
            mc_c2db = devi.loc[s.c2db_uid, col].to_numpy()
            r = np.log(mc_c2db / mc_other.to_numpy())
            key = f"ha_giustino_{tab}_{car}"
            out[key] = robust(r)
            summ.append(dict(comparison=f"C2DB vs Ha-Giustino 2024, {lab}", carrier=car, mass="conductivity",
                             **{k: v for k, v in out[key].items() if k != 'specific_robust_sd_90ci'}))
            for u, f_, v1, v2, rr in zip(s.c2db_uid, s.reduced_formula, mc_c2db, mc_other, r):
                pairs.append(dict(source=f"Ha-Giustino 2024 {tab}", carrier=car, uid=u, formula=f_,
                                  m_c2db=v1, m_other=v2, ln_ratio=rr, used=True))

    # ---------------------------------------------------------------- Kormanyos PBE vs HSE
    k = pd.read_csv(C.input_file("kormanyos_2015_table3_cb_masses.csv"))
    rk = np.r_[np.log(k.m_cb1_HSE / k.m_cb1_PBE), np.log(k.m_cb2_HSE / k.m_cb2_PBE)]
    out["kormanyos_HSE_vs_PBE_cb"] = robust(rk)
    summ.append(dict(comparison="HSE vs PBE, same code (Kormanyos 2015)", carrier="e", mass="K-valley band",
                     **{k_: v for k_, v in out["kormanyos_HSE_vs_PBE_cb"].items() if k_ != 'specific_robust_sd_90ci'}))
    S = pd.DataFrame(summ)
    show(log, S, "effective-mass dispersion: common part (median) and material-specific part (robust SD)")

    # ---------------------------------------------------------------- recommendation
    rte = out["rasmussen_thygesen_e"]
    hge = out.get("ha_giustino_S2_e", {})
    rec = dict(sigma_ln_m_empirical=round(rte["specific_robust_sd"], 3),
               basis="material-specific robust spread of ln(m_C2DB/m_G0W0), electrons (Rasmussen-Thygesen 2015)",
               n=rte["n"], ci90=rte["specific_robust_sd_90ci"],
               bracket_low_code_to_code=round(hge.get("specific_robust_sd", np.nan), 3),
               bracket_note="Ha-Giustino (same functional, different code, SOC) gives the lower bound; "
                            "Rasmussen-Thygesen (G0W0 vs PBE) the recommended value",
               tail_fraction_code_to_code=hge.get("tail_fraction"),
               caveats=["Rasmussen-Thygesen fit 19 k-points of a 30x30 mesh: part of the spread is fitting error (conservative)",
                        "Ha-Giustino masses are 300 K thermal averages; C2DB are band-edge curvatures",
                        "matched sets are dominated by TMDs/TMOs; heavy-element compounds of the shortlist are under-represented",
                        "the common (order-preserving) part is NOT used as a ranking uncertainty"])
    out["recommendation"] = rec
    pd.DataFrame(pairs).to_csv(C.OUT_TABLES / "empirical_mass_pairs.csv", index=False)
    S.to_csv(C.OUT_TABLES / "empirical_mass_summary.csv", index=False)
    save_json(out, C.OUT_TABLES / "sigma_m_empirical.json")
    log.info(f"RECOMMENDED empirical sigma_ln_m = {rec['sigma_ln_m_empirical']} "
             f"(90% CI {rec['ci90'][0]:.3f} to {rec['ci90'][1]:.3f}, n = {rec['n']}); "
             f"code-to-code lower bound {rec['bracket_low_code_to_code']}")
    check(log, rec["bracket_low_code_to_code"] <= C.SIG_LN_M <= rec["ci90"][1],
          f"assumed sigma_ln_m = {C.SIG_LN_M} lies inside the measured bracket "
          f"[{rec['bracket_low_code_to_code']}, {rec['ci90'][1]:.3f}]", warn_only=True)
    if (hge.get("tail_fraction") or 0) > 0.1:
        check(log, False, f"heavy tail: {100*hge['tail_fraction']:.0f}% of code-to-code pairs lie beyond 3 robust SD; "
              "a single Gaussian sigma understates rare large mass errors", warn_only=True)
    return finish(log, "s02")


if __name__ == "__main__":
    sys.exit(main())
