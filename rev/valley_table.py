"""
Per-material valley degeneracy used by every analysis stage when config.VALLEY == 'g_eff'.

Primary value
  g_eff from the C2DB HSE06 eigenvalues on the full Brillouin-zone mesh (rev/valley.py):
  Boltzmann-weighted count of band minima (maxima) within 0.20 eV of the band edge, spin removed,
  capped at 6 (larger values come from flat multi-band edges, a band count rather than a valley count).

Fallback for the 47 of 754 materials without hse.json in this C2DB release
  The symmetry valley count ("star of k", rev/valley_star.py) of the band-edge k-point in emass.json
  is computed for all 754 materials. On the 707 with HSE data it predicts g_eff only partly (spin-orbit
  splitting and near-degenerate inequivalent valleys are invisible to symmetry), so it is NOT used as
  a point value. Instead each missing material gets, per Monte Carlo draw, a g_eff drawn from the
  HSE values of the materials in the same symmetry bin (1, 2, 3 to 5, 6 or more); its central value
  is the bin median. This propagates the fallback uncertainty instead of hiding it.
"""
import json
import tarfile

import numpy as np
import pandas as pd

from . import config as C
from .valley import g_eff_from_hse
from .valley_star import star_count

CAP = 6.0
FILES = ("hse.json", "emass.json", "structure.json")


def sym_bin(s):
    s = int(s)
    return 1 if s == 1 else 2 if s == 2 else 3 if s <= 5 else 6


def fetch(par, log, timer=None):
    """Return {uid: {file: path}} for the three C2DB files, streaming the archive at most once."""
    cache = C.SCRATCH / "c2db_valley_cache"
    cache.mkdir(parents=True, exist_ok=True)
    legacy = C.SCRATCH / "hse_json"                      # r1.0/r1.1 cache of hse.json files
    want = {}
    for u, s, f, m in zip(par.uid, par.stoich, par.folder_tree, par.magstate_tree.astype(str)):
        for fn in FILES:
            want[f"materials/{s}/{f}/{m}/{fn}"] = (u, fn)
    path = lambda u, fn: cache / f"{u}__{fn}"
    if legacy.exists():
        for u in par.uid:
            lp = legacy / f"{u}.json"
            if lp.exists() and not path(u, "hse.json").exists():
                path(u, "hse.json").write_bytes(lp.read_bytes())
    marker = cache / "_archive_scanned.txt"
    todo = {k: v for k, v in want.items() if not path(*v).exists()}
    if todo and not marker.exists():
        C.check_inputs(need_tar=True)
        log.info(f"streaming {C.RAW_TAR} for {len(todo)} files (hse.json, emass.json, structure.json) ...")
        with tarfile.open(C.RAW_TAR, "r|gz") as tf:
            for mem in tf:
                name = mem.name[2:] if mem.name.startswith("./") else mem.name
                if name in todo:
                    path(*todo[name]).write_bytes(tf.extractfile(mem).read())
        marker.write_text(f"scanned {C.RAW_TAR}\n")
    elif todo:
        log.info(f"{len(todo)} files not in cache; the archive was already scanned: absent from this C2DB release")
    return {u: {fn: path(u, fn) for fn in FILES if path(u, fn).exists()} for u in par.uid}


def build(par, log):
    """Valley table (one row per material) and the empirical pools for the fallback."""
    files = fetch(par, log)
    rows = []
    for u, ck in zip(par.uid, par.comp_key):
        r = dict(uid=u, comp_key=ck, has_hse=False)
        fs = files[u]
        if "hse.json" in fs:
            try:
                r.update(g_eff_from_hse(json.loads(fs["hse.json"].read_text())))
                r["has_hse"] = True
            except Exception as ex:                       # malformed file or irregular mesh
                r["hse_error"] = str(ex)
        if "emass.json" in fs and "structure.json" in fs:
            em = json.loads(fs["emass.json"].read_text())
            st = json.loads(fs["structure.json"].read_text())
            for side, key in (("e", "cbm"), ("h", "vbm")):
                try:
                    r[f"star_{side}"] = star_count(em[key]["coords"], st, symprec=1e-2, tol=5e-3)
                except Exception as ex:
                    r[f"star_{side}"] = np.nan
                    r["star_error"] = str(ex)
        rows.append(r)
    V = pd.DataFrame(rows)
    V = par[["uid", "gap_hse"]].merge(V, on="uid", how="left")
    for side in ("e", "h"):
        V[f"g_eff_{side}"] = V.pop(f"g_v_{side}") if f"g_v_{side}" in V else np.nan
        V[f"bin_{side}"] = V[f"star_{side}"].map(lambda s: sym_bin(s) if np.isfinite(s) else 2)
    hse = V.has_hse.astype(bool)
    pools = {}
    for side in ("e", "h"):
        capped = np.minimum(V[f"g_eff_{side}"], CAP)
        pools[side] = {int(b): sorted(map(float, capped[hse & (V[f"bin_{side}"] == b)]))
                       for b in sorted(V[f"bin_{side}"].unique())}
        med = {b: float(np.median(v)) if len(v) else 2.0 for b, v in pools[side].items()}
        V[f"g_v_{side}"] = np.where(hse, capped, V[f"bin_{side}"].map(med))
        V[f"source_{side}"] = np.where(hse, "HSE g_eff (capped at 6)", "fallback: symmetry-bin median, sampled per draw")
        V[f"override_{side}"] = False
    apply_overrides(V, log)
    return V, pools


def apply_overrides(V, log=None):
    """Replace fallback values by documented valley counts (data_inputs/valley_overrides.csv, r1.3.1).
    Only materials without HSE eigenvalues may be overridden; empty cells are ignored."""
    p = C.input_file("valley_overrides.csv")
    if not p.exists():
        return 0
    O = pd.read_csv(p)
    n = 0
    for r in O.itertuples():
        hit = V.index[V.uid == r.uid]
        if not len(hit):
            continue
        i = hit[0]
        if bool(V.at[i, "has_hse"]):
            if log:
                log.info(f"valley override for {r.uid} ignored: HSE eigenvalues exist")
            continue
        for side in ("e", "h"):
            val = getattr(r, f"g_v_{side}", np.nan)
            if pd.notna(val):
                V.at[i, f"g_v_{side}"] = min(float(val), CAP)
                V.at[i, f"source_{side}"] = f"override: {getattr(r, 'source', '')}"
                V.at[i, f"override_{side}"] = True
                n += 1
    if log:
        log.info(f"valley overrides applied: {n} values from {p}")
    return n


def save(V, pools):
    V.to_csv(C.OUT_TABLES / "valley_table.csv", index=False)
    (C.OUT_TABLES / "valley_pools.json").write_text(json.dumps(pools))


def load(par):
    """Arrays for the device model: central g_v (e, h), mask of fallback materials, pools, bins."""
    p = C.OUT_TABLES / "valley_table.csv"
    if not p.exists():
        raise FileNotFoundError(f"{p} not found: run stage s00v first (python run_revision.py --only s00v)")
    V = pd.read_csv(p).set_index("uid").loc[par.uid]
    pools = {s: {int(k): np.array(v) for k, v in d.items()}
             for s, d in json.loads((C.OUT_TABLES / "valley_pools.json").read_text()).items()}
    hse = V.has_hse.astype(bool).to_numpy()
    ov_e = V["override_e"].astype(bool).to_numpy() if "override_e" in V else np.zeros(len(V), bool)
    ov_h = V["override_h"].astype(bool).to_numpy() if "override_h" in V else np.zeros(len(V), bool)
    fb_e, fb_h = ~hse & ~ov_e, ~hse & ~ov_h
    return dict(ge=V.g_v_e.to_numpy(float), gh=V.g_v_h.to_numpy(float),
                fallback=fb_e | fb_h, fallback_e=fb_e, fallback_h=fb_h, override_e=ov_e, override_h=ov_h,
                bin_e=V.bin_e.to_numpy(int), bin_h=V.bin_h.to_numpy(int), pools=pools)


def draws(gv, NS, seed=C.SEED + 404):
    """(n, NS) arrays: HSE materials fixed at g_eff, fallback materials drawn from their symmetry-bin pool.
    Deterministic for a given NS, so every stage sees the same draws."""
    rng = np.random.default_rng(seed)
    out = []
    for side, cen, bins in (("e", gv["ge"], gv["bin_e"]), ("h", gv["gh"], gv["bin_h"])):
        G = np.repeat(cen[:, None], NS, axis=1)
        for i in np.where(gv.get(f"fallback_{side}", gv["fallback"]))[0]:
            pool = gv["pools"][side].get(int(bins[i]))
            if pool is not None and len(pool):
                G[i] = rng.choice(pool, NS)
        out.append(G)
    return out
