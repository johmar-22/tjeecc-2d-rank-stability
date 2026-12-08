"""
Symmetry valley count ("star of k") of a band edge, used where the C2DB HSE
eigenvalues (hse.json) are missing.

Inputs, both in the C2DB archive for every material:
  emass.json      band-edge k-point in reduced (fractional) reciprocal coordinates
  structure.json  ASE atoms dict: cell, Cartesian positions, atomic numbers

The space-group rotations of the structure (spglib) are applied to the band-edge
k-point, time reversal (k -> -k, the 754 materials are non-magnetic) is added, and
the number of distinct k-points modulo a reciprocal lattice vector is counted. This
is the number of symmetry-equivalent valleys: K gives 2 (K, K'), M gives 3, Gamma 1,
a general point on Gamma-M or Gamma-K gives 6.

What it cannot see, and why it is only the fallback:
  * near-degenerate but inequivalent valleys (MoS2: Q lies about 0.2 eV above K),
    which the Boltzmann-weighted HSE count includes;
  * spin-orbit splitting of a valley (spin-valley locking at the MoS2 valence K
    point halves the count), which the HSE spinor count includes.
s01v reports how often the two counts agree on the 707 materials that have both.
"""
import numpy as np


def _spglib_cell(struct):
    a = struct["1"] if "1" in struct else struct
    cell = np.array(a["cell"], float)
    pos = np.array(a["positions"], float)
    frac = np.linalg.solve(cell.T, pos.T).T
    return cell, frac, np.array(a["numbers"], int)


def star_count(k2, struct, symprec=1e-3, tol=2e-3):
    """Number of distinct k-points in the star of the 2D reduced k-point k2 (time reversal included)."""
    import spglib
    cell, frac, num = _spglib_cell(struct)
    sym = spglib.get_symmetry((cell, frac, num), symprec=symprec)
    if sym is None:
        raise ValueError("spglib found no symmetry")
    k = np.array([k2[0], k2[1], 0.0])
    pts = []
    for R in sym["rotations"]:
        kp = np.linalg.inv(R).T @ k          # reduced reciprocal coordinates transform with (R^-1)^T
        for s in (1.0, -1.0):                # time reversal
            q = np.mod(s * kp[:2] + tol / 2, 1.0) - tol / 2
            pts.append(q)
    pts = np.array(pts)
    uniq = []
    for q in pts:
        if not any(np.all(np.abs(((q - u) + 0.5) % 1.0 - 0.5) < tol) for u in uniq):
            uniq.append(q)
    return len(uniq)
