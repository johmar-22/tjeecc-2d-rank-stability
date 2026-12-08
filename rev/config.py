"""
Paths and fixed settings for the JCE round-1 revision analyses.

Inputs are READ ONLY. Nothing in this package writes into data/processed,
data/raw or figures/ of the original project. Every output goes to OUT.

Override any path with an environment variable before running:
    TJEECC_ROOT     project root            (default: the repository directory)
    TJEECC_R1_OUT   output folder           (default <ROOT>/results/outputs<run tag>)
    TJEECC_SCRATCH  fast local disk         (default /content/scratch_r1 on Colab)
    TJEECC_R1_NS    Monte Carlo draws for the main rank analysis (default 2000)
    TJEECC_R1_QUICK set to 1 for a fast smoke test (fewer draws everywhere)
    TJEECC_R1_GATE  gate electrostatics of every analysis stage (s01 to s11):
                    'DG' (default from r1.1: 2 C_ox and lambda/sqrt2, the double-gate device the
                    manuscript describes) or 'as_submitted' (= 'SG', the equations as submitted).
                    s00 always uses 'as_submitted', because it reproduces the submitted manuscript.
                    The default output folder follows the gate: outputs_DG or outputs.
    TJEECC_R1_VALLEY valley degeneracy of every analysis stage (s01 to s11):
                    'g_eff' (default from r1.2: Boltzmann-weighted valley count from the C2DB HSE06
                    eigenvalues; for the 47 materials without hse.json, draws from the g_eff of the
                    materials with the same symmetry valley count, built by s00v) or 'g2' (g_v = 2
                    for every material, as submitted). s00 always uses g2.
                    The output folder carries the choice: outputs_DG_geff, outputs_DG, outputs.
"""
import os
import tempfile
from pathlib import Path

PKG_DIR = Path(__file__).resolve().parent.parent          # repository root
DATA_INPUTS = PKG_DIR / "data_inputs"

ROOT = Path(os.environ.get("TJEECC_ROOT", str(PKG_DIR))).expanduser()
PROC = ROOT / "data" / "processed"                         # read only
RAW_TAR = ROOT / "data" / "raw" / "c2db.tar.gz"            # read only (used by s00v and s12)

GATE = os.environ.get("TJEECC_R1_GATE", "DG")
if GATE not in ("DG", "SG", "as_submitted"):
    raise ValueError(f"TJEECC_R1_GATE must be DG, SG or as_submitted, not {GATE!r}")
GATE_IS_SUBMITTED = GATE in ("SG", "as_submitted")
VALLEY = os.environ.get("TJEECC_R1_VALLEY", "g_eff")
if VALLEY not in ("g_eff", "g2"):
    raise ValueError(f"TJEECC_R1_VALLEY must be g_eff or g2, not {VALLEY!r}")
VALLEY_IS_G2 = VALLEY == "g2"
BANDEDGE = os.environ.get("TJEECC_R1_BANDEDGE", "all")
if BANDEDGE not in ("all", "kp"):
    raise ValueError(f"TJEECC_R1_BANDEDGE must be all or kp, not {BANDEDGE!r}")
EP_MAX_EV = 40.0    # implied two-band Kane energy above which a conduction mass is too light for its gap (s12)
_RUN_TAG = (("" if GATE_IS_SUBMITTED else "_DG") + ("" if VALLEY_IS_G2 else "_geff")
            + ("" if BANDEDGE == "all" else "_nokp"))
_OUT_NAME = "outputs" + _RUN_TAG
OUT = Path(os.environ.get("TJEECC_R1_OUT", str(ROOT / "results" / _OUT_NAME))).expanduser()
if OUT.name.startswith("outputs") and OUT.name != _OUT_NAME:
    OUT = OUT.parent / _OUT_NAME             # never let one model configuration overwrite another's results
OUT_TABLES = OUT / "tables"
OUT_FIGS = OUT / "figures"
OUT_LOGS = OUT / "logs"

if os.environ.get("TJEECC_SCRATCH"):
    SCRATCH = Path(os.environ["TJEECC_SCRATCH"]).expanduser()
elif Path("/content").is_dir():
    SCRATCH = Path("/content/scratch_r1")                  # Colab local disk, not Drive
else:
    SCRATCH = Path(tempfile.gettempdir()) / "tjeecc_scratch_r1"

QUICK = os.environ.get("TJEECC_R1_QUICK", "") == "1"

# Optional local override: a file in <ROOT>/revision_jce_r1/data_inputs/ takes
# precedence over the copy in data_inputs/ with the same name.
DATA_OVERRIDE = ROOT / "revision_jce_r1" / "data_inputs"


def input_file(name):
    """Path of a data_inputs file: the local override if present, else the copy in data_inputs/."""
    o = DATA_OVERRIDE / name
    return o if o.exists() else DATA_INPUTS / name

# --- fixed analysis settings (identical to the submitted pipeline) -----------
SEED = 20260815
SIG_LN_M = 0.20          # assumed effective-mass dispersion (submitted value)
SIG_LN_EPS = 0.19        # measured permittivity dispersion (submitted value)
TOPK_DOM = 30            # dominance matrix size (Figure 5)
NS_MAIN = int(os.environ.get("TJEECC_R1_NS", "2000")) if not QUICK else 300
NS_SWEEP = 2000 if not QUICK else 200
NS_REGIME = 500 if not QUICK else 100
NS_SMALL = 1000 if not QUICK else 150
SIGMA_GRID = (0.0, 0.05, 0.10, 0.20, 0.30, 0.40)
DOM_THRESHOLDS = (0.80, 0.90, 0.95, 0.99)

# Published values used as a reproduction gate (manuscript Section 5.2, Table 4).
PUBLISHED = dict(resolved_095=15.4, tied=21.4, entropy_all=0.812,
                 entropy_top30=0.561, lcb_overlap=4)


def ensure_dirs():
    for p in (OUT, OUT_TABLES, OUT_FIGS, OUT_LOGS, SCRATCH):
        p.mkdir(parents=True, exist_ok=True)
    # Guard: never let outputs land inside the original inputs.
    for forbidden in (PROC, ROOT / "data" / "raw", ROOT / "figures"):
        try:
            OUT.resolve().relative_to(forbidden.resolve())
        except ValueError:
            continue
        raise RuntimeError(f"Output folder {OUT} lies inside protected input folder {forbidden}")


def check_inputs(need_tar=False):
    required = ["device_parameters.parquet", "gap_posterior.npy", "gap_posterior_uids.csv",
                "step4_per_material_gap.csv", "gap_sensitivity_census.csv",
                "c2db_device_ready.parquet", "table8_validation_real.csv"]
    missing = [f for f in required if not (PROC / f).exists()]
    if need_tar and not RAW_TAR.exists():
        missing.append(str(RAW_TAR))
    if missing:
        raise FileNotFoundError(
            "Missing inputs under " + str(PROC) + ": " + ", ".join(missing) +
            "\nSet TJEECC_ROOT to the folder that contains data/processed/.")
