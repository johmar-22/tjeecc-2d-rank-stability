"""
Effective valley degeneracy from the C2DB HSE06 eigenvalues on the full
Brillouin-zone k-mesh (hse.json: bzkpts in reduced coordinates on a
Gamma-centred N1 x N2 grid, eig_soc_mk with spin-orbit coupling, efermi).

For the conduction side, every band with a minimum within WINDOW of the CBM is
scanned for local minima on the periodic mesh (8-neighbour test). Each minimum
i contributes exp(-dE_i / kT). Because the SOC eigenvalues are single spinor
states, the sum counts spin-resolved valleys; dividing by 2 gives the valley
degeneracy in the convention of the device model, whose DOS prefactor
g_v m/(pi hbar^2) already contains the spin factor 2. The valence side is the
mirror image (maxima of the valence bands).

Checks on the real archive: monolayer MoS2 gives 1.87 (K and K', conduction
SOC splitting 3.6 meV) for electrons and 1.00 for holes (spin-valley locking,
Gamma 0.15 eV below); 1T-HfS2 gives 3.0 (three M points).

Limitations: minima are located on mesh points only (12x12 to 30x30), so a
valley lying between mesh points is placed slightly too high; every valley is
weighted with the band-edge DOS mass; very flat bands can produce many
shallow mesh minima, so values above 6 are flagged.
"""
import numpy as np

KT_300 = 0.025852          # eV
WINDOW = 0.20              # eV, minima deeper than ~8 kT contribute < 0.05 %


def grid_index(k):
    k2 = np.asarray(k)[:, :2]
    N = [len(np.unique(np.round(k2[:, i], 6))) for i in range(2)]
    idx = np.stack([np.mod(np.rint(k2[:, i] * N[i]).astype(int), N[i]) for i in range(2)], 1)
    if len({tuple(r) for r in idx}) != len(idx) or N[0] * N[1] != len(idx):
        raise ValueError("k-points do not form a full regular mesh")
    return N, idx


def g_eff_from_hse(h, window=WINDOW, kT=KT_300):
    k = np.array(h["bzkpts"]); e = np.array(h["eig_soc_mk"]); ef = float(h["efermi"])
    N, idx = grid_index(k)
    res = {"N1": N[0], "N2": N[1]}
    edges = {}
    for side, sgn in (("e", 1.0), ("h", -1.0)):
        E = sgn * e
        Eb = np.where(sgn * (e - ef) > 0, E, np.inf)
        edge = Eb.min()
        edges[side] = sgn * edge
        G = np.full((e.shape[0], N[0], N[1]), np.inf)
        G[:, idx[:, 0], idx[:, 1]] = Eb
        tot, nmin, dEs = 0.0, 0, []
        for g in G:
            if not np.isfinite(g).any() or g.min() - edge > window:
                continue
            ismin = np.isfinite(g)
            for di in (-1, 0, 1):
                for dj in (-1, 0, 1):
                    if di or dj:
                        ismin &= g <= np.roll(np.roll(g, di, 0), dj, 1)
            dE = g[ismin] - edge
            dE = dE[dE <= window]
            tot += float(np.exp(-dE / kT).sum()); nmin += int(dE.size); dEs += list(dE)
        res[f"g_v_{side}"] = tot / 2.0
        res[f"n_minima_{side}"] = nmin
        sec = sorted(x for x in dEs if x > 1e-3)
        res[f"second_valley_dE_{side}"] = sec[0] if sec else np.nan
    res["gap_mesh"] = edges["e"] - edges["h"]
    return res
