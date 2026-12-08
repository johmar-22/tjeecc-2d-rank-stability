#!/usr/bin/env python3
"""
Run the revision analyses (stages s00 to s16) in order.

  python run_revision.py                 all stages, 754-material set (about 50 min on a Colab CPU)
  python run_revision.py --bandedge kp   all stages, primary 751-material set
  python run_revision.py --only s01 s06  selected stages
  python run_revision.py --from s03      resume
  python run_revision.py --quick         smoke test with few draws (minutes)
  python run_revision.py --list

Stage s00 is a reproduction gate: if this package does not reproduce the
submitted numbers from its inputs, the run stops (override with --force).
Each stage runs in its own Python process, so a failure in one stage is
reported and the others continue. All output is streamed to the console; the
final summary counts the [PASS] / [WARN] / [FAIL] tags of every stage and
repeats every [WARN] and [FAIL] line, so the end of the console log is a
complete verification checklist.
"""
import argparse
import re
import os
import subprocess
import sys
import time
from pathlib import Path

PKG = Path(__file__).resolve().parent
TAG = re.compile(r"(?:^|\| )\[(PASS|WARN|FAIL)\] ")   # a tag that STARTS a log message
STAGES = [
    ("s00", "s00_reproduce_and_check", "reproduction gate"),
    ("s00v", "s00v_valley_table", "valley table: HSE g_eff + symmetry fallback"),
    ("s15", "s15_gap_census", "gap-sensitivity census with the device model of this run (r1.4.1)"),
    ("s01", "s01_feasibility_rank_stability", "feasibility rule, Sec. 5.2 statistics, Table 4, comments 6-7"),
    ("s02", "s02_empirical_mass_sigma", "empirical sigma_ln_m (comment 8)"),
    ("s03", "s03_sigma_sweep", "sigma sweep on all rank metrics (comment 8), correlated mass errors"),
    ("s04", "s04_transport_scattering", "scattering prefactor (comments 4-5)"),
    ("s05", "s05_sobol_revised", "Sobol under the feasibility rule, shared-mass design"),
    ("s06", "s06_validation_ablation", "validation ablation, p-type WSe2 (comments 1, 3)"),
    ("s07", "s07_valley_degeneracy", "valley degeneracy from HSE eigenvalues (comment 2)"),
    ("s08", "s08_fullband_benchmark", "full-band benchmark against Klinkert et al. 2020"),
    ("s09", "s09_model_form", "model-form sensitivity, discrepancy, permittivity"),
    ("s10", "s10_figure1_pipeline", "Figure 1 redraw (comment 9)"),
    ("s12", "s12_band_edge_reliability", "band-edge reliability of the shortlist masses (r1.3)"),
    ("s13", "s13_figure_revisions", "revised Figures 3, 5, 6 for the manuscript (r1.3)"),
    ("s14", "s14_publication_figures", "publication figures, JCE artwork rules, boxed legends, no-overlap gate (r1.3.3)"),
    ("s11", "s11_collect_results", "REVISION_RESULTS.md"),
    ("s16", "s16_r141_consistency", "r1.4.1 against r1.4.0: unchanged tables, census, Sobol (r1.4.1)"),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--from", dest="start")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--valley", choices=["g_eff", "g2"],
                    help="valley model of stages s01 to s11 (default: TJEECC_R1_VALLEY or g_eff); s00 always uses g2")
    ap.add_argument("--gate", choices=["DG", "SG", "as_submitted"],
                    help="device-model gate of stages s01 to s11 (default: TJEECC_R1_GATE or DG); s00 is always as submitted")
    ap.add_argument("--bandedge", choices=["all", "kp"],
                    help="material set of stages s01 to s11: all 754 (default) or without the conduction masses "
                         "that fail the k.p plausibility test of s12 (kp); s00, s00v and s12 always use all 754")
    a = ap.parse_args()
    if a.list:
        for k, s, d in STAGES:
            print(f"{k}  {s:<34} {d}")
        return 0
    env = dict(os.environ)
    if a.gate:
        env["TJEECC_R1_GATE"] = a.gate
    if a.valley:
        env["TJEECC_R1_VALLEY"] = a.valley
    if a.bandedge:
        env["TJEECC_R1_BANDEDGE"] = a.bandedge
    gate = env.get("TJEECC_R1_GATE", "DG")
    print(f"GATE = {gate}, VALLEY = {env.get('TJEECC_R1_VALLEY', 'g_eff')}, BANDEDGE = "
          f"{env.get('TJEECC_R1_BANDEDGE', 'all')}  (s00 always reproduces the submitted "
          "single-gate, g_v = 2 equations)", flush=True)
    if a.quick:
        env["TJEECC_R1_QUICK"] = "1"
    sel = STAGES
    if a.only:
        sel = [s for s in STAGES if s[0] in a.only]
    elif a.start:
        keys = [s[0] for s in STAGES]
        sel = STAGES[keys.index(a.start):]
    status, flagged = [], []
    for key, stem, desc in sel:
        print(f"\n{'#' * 78}\n# {key}  {desc}\n{'#' * 78}", flush=True)
        t = time.time()
        n = {"PASS": 0, "WARN": 0, "FAIL": 0}
        pr = subprocess.Popen([sys.executable, "-u", str(PKG / "scripts" / f"{stem}.py")], env=env, cwd=str(PKG),
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in pr.stdout:
            print(line, end="", flush=True)
            mt = TAG.search(line)
            if mt:
                tag = mt.group(1)
                n[tag] += 1
                if tag != "PASS":
                    flagged.append((key, tag, line[mt.end():].strip()))
        rc = pr.wait()
        if rc != 0 and n["FAIL"] == 0:
            flagged.append((key, "FAIL", f"process exited with code {rc} (Python error: see traceback above)"))
            n["FAIL"] += 1
        status.append((key, rc, time.time() - t, n))
        if key == "s00" and rc != 0 and not a.force and not a.quick:
            print("\n[FAIL] Reproduction gate FAILED: stopping. Inspect logs/s00_reproduce_and_check.log in the output folder "
                  "(use --force to continue anyway).")
            break
    print(f"\n{'=' * 78}\nRUN SUMMARY\n{'=' * 78}")
    tot = {"PASS": 0, "WARN": 0, "FAIL": 0}
    for key, rc, dt, n in status:
        for k in tot:
            tot[k] += n[k]
        print(f"  {key}  exit {rc}  {dt/60:5.1f} min   [PASS] {n['PASS']:>3}  [WARN] {n['WARN']:>3}  [FAIL] {n['FAIL']:>3}")
    print(f"  ALL               [PASS] {tot['PASS']:>3}  [WARN] {tot['WARN']:>3}  [FAIL] {tot['FAIL']:>3}")
    if flagged:
        print("\nEvery [WARN] and [FAIL] of this run:")
        for key, tag, msg in flagged:
            print(f"  {key} [{tag}] {msg}")
    print("\n[WARN] marks a scientific finding or caveat reported in the manuscript; it is not a code error. "
          "[FAIL] marks a check that should not fail.")
    return 0 if all(rc == 0 for _, rc, _, _ in status) else 1


if __name__ == "__main__":
    sys.exit(main())
