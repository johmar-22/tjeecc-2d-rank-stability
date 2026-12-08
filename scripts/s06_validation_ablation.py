"""
s06  Validation against published quantum transport: ablation and p-type rows.

Addresses reviewer comments 1 and 3.

Reference rows: data_inputs/validation_references_r1.csv (each with the
original source, its transport status and the reference subthreshold swing).

1. 'submitted'   : reproduces Table 3 (n-branch for every row, WSe2 EOT midpoint).
2. ablation      : for the n-type MoS2 rows, change ONE electrostatic assumption
                   at a time: C_it = 0, beta = 5 or 20, and the body factor forced
                   so that the model SS equals the reference SS (and 60/65/70/80).
                   This attributes the deficit to the electrostatic model.
3. p-type WSe2   : the Sun et al. rows are p-type, so they are evaluated with the
                   hole branch (compute_fom_ptype), at both ends of the stated EOT
                   range (0.41 and 0.54 nm), because the per-row EOT is not given.
4. gate geometry : every reference device is DOUBLE-gated (gate column). The submitted
                   model uses C_ox = eps_ox/EOT and lambda = sqrt(eps_ch t_ch t_ox/eps_ox),
                   which is the single-gate form. Each row is therefore also run with
                   gate = 'DG' (2 C_ox, lambda/sqrt(2)), the like-for-like comparison.
5. transport     : rows whose reference includes phonon scattering (transport_class =
                   dissipative: Liu 2013, Cao 2015) are flagged; a ballistic model is
                   expected to EXCEED them, so a ratio below 1 there is a model deficit.

Outputs: OUT/tables/validation_revised_long.csv, table3_revised_draft.csv
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from rev import config as C
from rev.chem import ckey
from rev.common import get_logger, load_inputs, check, show, finish
from rev.device_model import compute_fom, compute_fom_ptype, make_tech, KB, Q

KT_DEC = KB * 300.0 / Q * np.log(10.0) * 1e3     # 59.5 mV/dec



def run(m, row, EOT, ptype=False, gv=None, src=False, **tech_kw):
    """src=True: device conditions checked against the primary source (L_g_nm_src, V_DD_src) instead of the
    values as transcribed by Ni et al.; gv=(g_v_e, g_v_h) overrides the submitted g_v = 2."""
    Lg = getattr(row, "L_g_nm_src", row.L_g_nm) if src else row.L_g_nm
    Vdd = getattr(row, "V_DD_src", row.V_DD) if src else row.V_DD
    tech = make_tech(L_g=Lg * 1e-9, V_DD=Vdd, EOT=EOT * 1e-9, I_OFF=row.I_OFF_uA_um, **tech_kw)
    fn = compute_fom_ptype if ptype else compute_fom
    kv = {} if gv is None else dict(g_v_e=np.array([[gv[0]]]), g_v_h=np.array([[gv[1]]]))
    o = fn(Eg=np.array([[m.E_mean]]), m_dos_e=np.array([[m.cbm_m_dos_file]]), m_dos_h=np.array([[m.vbm_m_dos_file]]),
           m_cond_e=np.array([[m.cbm_m_cond]]), m_cond_h=np.array([[m.vbm_m_cond]]),
           eps_ch=np.array([[m.eps_ch]]), t_ch=np.array([[m.t_ch_m]]), tech=tech, **kv)
    return float(o["I_ON"][0, 0]), float(o["SS"][0, 0]), bool(o["feasible"][0, 0])


def main():
    log = get_logger("s06_validation_ablation")
    D = load_inputs()
    par = D["par"]
    ref = pd.read_csv(C.input_file("validation_references_r1.csv"))
    if "contact" not in ref:
        check(log, False, "validation_references_r1.csv has no 'contact' column: use the version in data_inputs/ "
              "(Ni 2016 rows are Ti-contact Schottky-barrier FETs)",
              warn_only=True)
        ref["contact"] = "not recorded"
    short = lambda x: x.astype(str).str.split(r"[;(]").str[0].str.strip().str.slice(0, 45)
    show(log, ref[["row_id", "cls", "carrier", "L_g_nm", "V_DD", "EOT_nm", "I_ON_pub", "SS_ref", "gate",
                   "transport_class"]].assign(contact=short(ref.contact)),
         "validation references (data_inputs/validation_references_r1.csv)")
    sub = ref[ref.SS_ref < KT_DEC - 0.5]
    for r in sub.itertuples(index=False):
        check(log, False, f"{r.row_id}: reference SS = {r.SS_ref:g} mV/dec is below the 300 K thermionic limit "
              f"{KT_DEC:.1f} mV/dec. The source attributes such values to source-to-drain tunneling in sub-10 nm "
              "channels; the top-of-barrier model has no tunneling, so the row is excluded from the SS comparison "
              "(I_ON is still compared)", warn_only=True)
    metal = ref[ref.contact.str.lower().str.contains("schottky|metal")]
    if len(metal):
        check(log, False, f"{', '.join(metal.row_id)}: metal-contact (Schottky-barrier) devices; the model assumes doped, "
              "ideal source/drain, so contact resistance is outside the model and inflates model/published",
              warn_only=True)
    for r in ref.itertuples(index=False):
        if str(r.transport_class).startswith("dissip"):
            check(log, False, f"{r.row_id}: reference current includes phonon scattering ({r.transport_class}); "
                  "a ballistic upper-bound model should exceed it, so it tests the bound, not the value",
                  warn_only=True)
    check(log, set(ref.gate) == {"DG"}, f"all {len(ref)} reference devices are double-gated: gate = {sorted(set(ref.gate))}",
          warn_only=True)

    for c_ in ("L_g_nm", "EOT_nm", "V_DD"):
        if f"{c_}_src" not in ref:
            ref[f"{c_}_src"] = ref[c_]
    chg = ref[(ref.L_g_nm_src != ref.L_g_nm) | (ref.EOT_nm_src != ref.EOT_nm) | (ref.V_DD_src != ref.V_DD)]
    if len(chg):
        show(log, chg[["row_id", "L_g_nm", "L_g_nm_src", "EOT_nm", "EOT_nm_src", "V_DD", "V_DD_src"]],
             "device conditions corrected against the primary source (used by the primary case only)")
    gvt = D["gv"]
    long, draft = [], []
    for r in ref.itertuples(index=False):
        mi = int(np.where(par.comp_key == ckey(r.formula))[0][0])
        m = par.iloc[mi]                                       # same selection as cell16
        gvp = (2.0, 2.0) if gvt is None else (float(gvt["ge"][mi]), float(gvt["gh"][mi]))
        rec = lambda case, I, SS, feas, eot: long.append(dict(
            row_id=r.row_id, case=case, EOT_nm=eot, I_ON_model=I, I_ON_pub=r.I_ON_pub,
            ratio=I / r.I_ON_pub, SS_model=SS, SS_ref=r.SS_ref, feasible=feas, uid=m.uid))
        I, SS, fz = run(m, r, r.EOT_nm)
        rec("single gate, g_v = 2, rounded conditions (n-branch)", I, SS, fz, r.EOT_nm)
        I_leg, _, _ = run(m, r, r.EOT_nm, carriers="as_submitted")      # the submitted code, for the reproduction check
        rec("as submitted (cell10 carrier statistics)", I_leg, SS, fz, r.EOT_nm)
        d = dict(row_id=r.row_id, cls=r.cls, carrier=r.carrier, L_g_nm=r.L_g_nm, V_DD=r.V_DD,
                 I_ON_pub=r.I_ON_pub, transport_class=r.transport_class, contact=r.contact, original=r.original,
                 I_ON_model_submitted=I, ratio_submitted=I / r.I_ON_pub, SS_model=SS, SS_ref=r.SS_ref,
                 I_ON_model_as_submitted=I_leg, ratio_as_submitted=I_leg / r.I_ON_pub)
        if r.carrier == "n":
            Ig, SSg, fg = run(m, r, r.EOT_nm, gate=r.gate); rec(f"gate = {r.gate}", Ig, SSg, fg, r.EOT_nm)
            d["ratio_gate_matched"], d["SS_model_gate_matched"] = Ig / r.I_ON_pub, SSg
            d["SS_model_submitted_form"] = SS
            Ip_, SSp_, fp_ = run(m, r, r.EOT_nm_src, gv=gvp, src=True, gate=C.GATE)
            rec(f"PRIMARY: gate {C.GATE}, g_v,e = {gvp[0]:.2f}, source conditions", Ip_, SSp_, fp_, r.EOT_nm_src)
            d["ratio_primary"], d["SS_model_primary"], d["g_v_primary"] = Ip_ / r.I_ON_pub, SSp_, gvp[0]
            I0, SS0, f0 = run(m, r, r.EOT_nm, C_it=0.0); rec("C_it = 0", I0, SS0, f0, r.EOT_nm)
            d["ratio_C_it0"], d["SS_model_C_it0"] = I0 / r.I_ON_pub, SS0
            for b in (5.0, 20.0):
                Ib, SSb, fb = run(m, r, r.EOT_nm, beta=b); rec(f"beta = {b:g}", Ib, SSb, fb, r.EOT_nm)
            for ss in (80.0, 70.0, 65.0, 60.0):
                Is, SSs, fs = run(m, r, r.EOT_nm, m_body=ss / KT_DEC); rec(f"SS forced {ss:g}", Is, SSs, fs, r.EOT_nm)
            if np.isfinite(r.SS_ref):
                Im, SSm, fm = run(m, r, r.EOT_nm, m_body=max(r.SS_ref / KT_DEC, 1.0))
                rec("SS forced to reference", Im, SSm, fm, r.EOT_nm)
                d["ratio_SS_matched"] = Im / r.I_ON_pub
        else:
            for gate, tag in (("as_submitted", "ptype"), (r.gate, "ptype_gate_matched")):
                ratios = []
                for eot in (r.EOT_min_nm, r.EOT_nm, r.EOT_max_nm):
                    Ip, SSp, fp = run(m, r, eot, ptype=True, gate=gate)
                    rec(f"p-type (hole branch), gate = {gate}", Ip, SSp, fp, eot)
                    ratios.append(Ip / r.I_ON_pub)
                d[f"ratio_{tag}_EOT_min"], d[f"ratio_{tag}_EOT_mid"], d[f"ratio_{tag}_EOT_max"] = ratios
                d[f"SS_model_{tag}_mid"] = long[-2]["SS_model"]
            pr = []
            for eot in (r.EOT_min_nm, r.EOT_nm_src, r.EOT_max_nm):
                Ip, SSp, fp = run(m, r, eot, ptype=True, gv=gvp, src=True, gate=C.GATE)
                rec(f"PRIMARY: p-type, gate {C.GATE}, g_v,h = {gvp[1]:.2f}", Ip, SSp, fp, eot)
                pr.append((Ip / r.I_ON_pub, SSp))
            d["ratio_primary_EOT_min"], d["ratio_primary"], d["ratio_primary_EOT_max"] = (x[0] for x in pr)
            d["SS_model_primary"], d["g_v_primary"] = pr[1][1], gvp[1]
            d["ratio_gate_matched"] = d["ratio_ptype_gate_matched_EOT_mid"]
            d["SS_model_gate_matched"] = d["SS_model_ptype_gate_matched_mid"]
            d["SS_model_submitted_form"] = d["SS_model_ptype_mid"]
        draft.append(d)
    L = pd.DataFrame(long); Dr = pd.DataFrame(draft)
    L.to_csv(C.OUT_TABLES / "validation_revised_long.csv", index=False)
    Dr.to_csv(C.OUT_TABLES / "table3_revised_draft.csv", index=False)

    # ---- reproduction of the submitted Table 3 (cell16 output in data/processed)
    t8p = C.PROC / "table8_validation_real.csv"
    if t8p.exists():
        t8 = pd.read_csv(t8p)
        rel = np.abs(Dr.I_ON_model_as_submitted.to_numpy() / t8.I_ON_model.to_numpy() - 1.0)
        check(log, len(t8) == len(Dr) and rel.max() < 1e-6,
              f"submitted Table 3 reproduced from {t8p.name}: max relative difference {rel.max():.2e}")
    else:
        check(log, False, f"{t8p} not found: submitted Table 3 not cross-checked", warn_only=True)

    show(log, L, "validation: every case, every row", max_rows=200)
    cols = ["row_id", "cls", "carrier", "transport_class", "contact", "I_ON_pub", "ratio_submitted", "ratio_gate_matched",
            "ratio_primary", "g_v_primary", "ratio_C_it0", "ratio_SS_matched", "SS_model", "SS_model_gate_matched",
            "SS_model_primary", "SS_ref"]
    show(log, Dr[[c for c in cols if c in Dr]].assign(contact=short(Dr.contact)),
         "Table 3 revised draft: model / published I_ON")
    pc = [c for c in Dr if c.startswith("ratio_ptype")]
    if pc:
        show(log, Dr.loc[Dr.carrier == "p", ["row_id"] + pc], "p-type WSe2 rows: hole branch at EOT 0.41/0.48/0.54 nm")

    ok = Dr.SS_ref >= KT_DEC - 0.5
    SSc = Dr.loc[ok, ["row_id", "SS_ref", "SS_model_submitted_form", "SS_model_gate_matched"]].copy()
    SSc["err_submitted"] = SSc.SS_model_submitted_form - SSc.SS_ref
    SSc["err_DG"] = SSc.SS_model_gate_matched - SSc.SS_ref
    show(log, SSc, f"subthreshold swing: model vs reference ({int(ok.sum())} rows with SS_ref above the thermionic limit)")
    mae_s, mae_g = SSc.err_submitted.abs().mean(), SSc.err_DG.abs().mean()
    check(log, mae_g < mae_s, f"SS mean absolute error: {mae_s:.1f} mV/dec with the submitted (single-gate) form, "
          f"{mae_g:.1f} mV/dec with the double-gate form the references use: the electrostatics of the DG option "
          "match the references; the remaining I_ON gap lies in the on-state (injection, contacts, band structure)")
    gm = lambda s: float(np.exp(np.mean(np.log(s))))
    ema = Dr[Dr.cls == "EMA-NEGF"]; dft = Dr[(Dr.cls == "DFT-NEGF") & (Dr.carrier == "n")]
    S = pd.DataFrame([
        dict(group="EMA-NEGF MoS2 (dissipative refs)", submitted=gm(ema.ratio_submitted),
             gate_matched_DG=gm(ema.ratio_gate_matched), primary=gm(ema.ratio_primary), C_it0=gm(ema.ratio_C_it0),
             SS_matched=gm(ema.ratio_SS_matched)),
        dict(group="DFT-NEGF MoS2 n (ballistic, Ti-contact refs)", submitted=gm(dft.ratio_submitted),
             gate_matched_DG=gm(dft.ratio_gate_matched), primary=gm(dft.ratio_primary), C_it0=gm(dft.ratio_C_it0),
             SS_matched=gm(dft.ratio_SS_matched)),
        dict(group="DFT-NEGF WSe2 p (ballistic, doped refs)", submitted=gm(Dr[Dr.carrier == "p"].ratio_submitted),
             gate_matched_DG=gm(Dr[Dr.carrier == "p"].ratio_gate_matched), primary=gm(Dr[Dr.carrier == "p"].ratio_primary),
             C_it0=np.nan, SS_matched=np.nan)])
    show(log, S, "geometric-mean model/published ratio by reference class")
    check(log, (ema.ratio_primary > 1).all(), f"primary model (gate {C.GATE}, valley {C.VALLEY}, source conditions) exceeds "
          f"both dissipative EMA-NEGF references ({', '.join(f'{v:.2f}' for v in ema.ratio_primary)}), as a ballistic bound must",
          warn_only=True)
    check(log, (ema.ratio_gate_matched > 1).all(),
          "with the DG geometry the ballistic model exceeds both dissipative EMA-NEGF references, as an upper "
          "bound should", warn_only=True)
    off_s, off_g = gm(dft.ratio_submitted), gm(dft.ratio_gate_matched)
    check(log, off_g < 2.0,
          f"DFT-NEGF MoS2 (Ni 2016) offset: model/published = {off_s:.1f}x submitted, {off_g:.1f}x with the matching DG "
          "geometry. These references are Ti-contact Schottky-barrier FETs, the model has ideal doped contacts; "
          "state the offset as a known bias of an ideal-contact upper bound, not as agreement",
          warn_only=True)
    return finish(log, "s06")


if __name__ == "__main__":
    sys.exit(main())
