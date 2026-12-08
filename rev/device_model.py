"""
Ballistic ambipolar double-gate 2D MOSFET model, top-of-barrier form of Natori (1994).

r1.4.0 (3 Dec 2026): carrier statistics corrected to Natori, J. Appl. Phys. 76, 4879 (1994):

  Eq. (10)  sheet charge at the top of the barrier: states moving towards the drain are filled from
            the source, states moving towards the source are filled from the drain,
                n_s = (N0e/2) [F0(u) + F0(u - u_D)],      p_s = (N0h/2) [F0(w) + F0(w + u_D)],
  Eq. (8)   current of each stream (Landauer flux of one hemisphere of k space),
                I_n = q (N0e/2) v_Te [F1/2(u) - F1/2(u - u_D)],
                I_p = q (N0h/2) v_Th [F1/2(w + u_D) - F1/2(w)],
  with N0 = g_v m_d k_B T / (pi hbar^2) (spin included), v_T = (2 k_B T / pi m_c)^(1/2), normalised
  Fermi-Dirac integrals (F_j -> e^eta), u = (E_F,source - E_C)/k_B T, w = -u - E_g/k_B T, u_D = q V_DS/k_B T.

The submitted code (src/cell10_step5_device_model.py, ported unchanged up to r1.3.3) used the
equilibrium charge N0 F0(u) at every drain bias and a current q N0 v_T [...], i.e. twice Natori's
Eq. (8) for the same u. The two departures cancel in the non-degenerate saturated limit, which is all
that its prefactor unit test checked; they do not cancel for the ambipolar floor (twice too high) or in
the degenerate on-state. tech["carriers"] = "as_submitted" keeps the old statistics so that stage s00
can still reproduce the submitted numbers; every analysis stage uses the default "natori".

Other options, all as in r1.3.3:
  * compute_fom returns "feasible": True where the off-current specification is reachable.
  * tech["gate"]   "DG": total oxide capacitance 2 eps_ox/EOT and the double-gate natural length;
                   "SG" / "as_submitted": one gate.
  * tech["beta"]   electrostatic prefactor of the body factor (default 10)
  * tech["m_body"] if set, overrides the body factor
  * g_v_e, g_v_h   per-material valley degeneracy arrays (default tech["g_v"])
  * compute_fom_ptype: p-type figures of merit by electron/hole exchange (exact symmetry).
  * flux_integral_check: the Natori statistics against a direct numerical integration of the
                   two-stream occupation over k space, evaluated for real materials at their own
                   operating points (stage s00).
"""
import numpy as np
from scipy import constants as sc

KB = sc.Boltzmann
Q = sc.elementary_charge
HBAR = sc.hbar
M0 = sc.electron_mass
EPS0 = sc.epsilon_0

TECH = dict(
    L_g=12e-9,          # gate length, m
    EOT=0.6e-9,         # equivalent oxide thickness, m
    eps_ox=3.9,         # SiO2 relative permittivity (EOT reference)
    V_DD=0.65,          # supply, V
    T=300.0,            # K
    C_it=1e-2,          # interface trap capacitance, F/m^2 (1 uF/cm^2)
    g_v=2.0,            # valley degeneracy (default for every material)
    I_OFF=100e-9 / 1e-6,  # 100 nA/um in A/m
    W=1.0,
    beta=10.0,          # electrostatic prefactor of the body factor (assumed)
    m_body=None,        # optional override of the body factor
    gate="as_submitted",  # gate geometry, see gate_terms()
    carriers="natori",  # top-of-barrier statistics: "natori" (r1.4.0) or "as_submitted" (cell10)
)
CARRIERS = ("natori", "as_submitted")


def make_tech(**kw):
    t = dict(TECH)
    t.update(kw)
    if t["carriers"] not in CARRIERS:
        raise ValueError(f"tech['carriers'] must be one of {CARRIERS}, not {t['carriers']!r}")
    return t


# --- Fermi-Dirac integrals (normalised: F_j -> exp(eta) as eta -> -inf) -----
def F0(eta):
    eta = np.asarray(eta, dtype=np.float64)
    return np.where(eta > 30.0, eta, np.log1p(np.exp(np.minimum(eta, 30.0))))


def F_half(eta):
    """Bednarczyk & Bednarczyk (1978) approximation, relative error below 0.4 percent."""
    eta = np.asarray(eta, dtype=np.float64)
    e = np.clip(eta, -700, 700)
    xi = (3.0 * np.sqrt(np.pi) / 4.0) * (
        e**4 + 50.0 + 33.6 * e * (1.0 - 0.68 * np.exp(-0.17 * (e + 1.0) ** 2))
    ) ** (-0.375)
    return 1.0 / (np.exp(-np.clip(e, -700, 700)) + xi)


def _dos_prefactor(m_dos, g_v, T):
    """N0 = g_v m_d k_B T / (pi hbar^2): 2D density of states times k_B T, spin included."""
    return g_v * m_dos * M0 * KB * T / (np.pi * HBAR**2)


def _v_thermal(m_cond, T):
    """Unidirectional thermal velocity (2 k_B T / pi m_c)^(1/2) (Lundstrom 1997)."""
    return np.sqrt(2.0 * KB * T / (np.pi * m_cond * M0))


def carrier_densities(u, Eg_kT, N0e, N0h, uD=0.0, carriers="natori"):
    """Sheet electron and hole densities at the top of the barrier (Natori 1994, Eq. 10)."""
    w = -u - Eg_kT
    if carriers == "as_submitted":
        return N0e * F0(u), N0h * F0(w)
    n_s = 0.5 * N0e * (F0(u) + F0(u - uD))
    p_s = 0.5 * N0h * (F0(w) + F0(w + uD))
    return n_s, p_s


def scale_length(eps_ch, t_ch, eps_ox, t_ox, n_gates=1):
    """Natural length. n_gates = 1: sqrt(eps_ch t_ch t_ox / eps_ox) (single gate).
    n_gates = 2: the double-gate form sqrt(eps_ch t_ch t_ox / (2 eps_ox)) (Yan et al. 1992)."""
    return np.sqrt(np.maximum(eps_ch / (n_gates * eps_ox), 1e-6) * t_ch * t_ox)


def gate_terms(tech):
    """Number of gates acting on the channel: 'as_submitted' and 'SG' -> 1, 'DG' -> 2."""
    g = tech.get("gate", "as_submitted")
    if g in ("as_submitted", "SG"):
        return 1
    if g == "DG":
        return 2
    raise ValueError(f"unknown gate geometry {g!r}")


def body_factor(eps_ch, t_ch, C_ox, tech):
    if tech.get("m_body") is not None:
        return np.full(np.shape(eps_ch), float(tech["m_body"]))
    lam = scale_length(eps_ch, t_ch, tech["eps_ox"], tech["EOT"], gate_terms(tech))
    return 1.0 + tech["C_it"] / C_ox + tech.get("beta", 10.0) * np.exp(-tech["L_g"] / (2.0 * lam))


def V_G_of_u(u, Eg_kT, N0e, N0h, C_ox, T, m_body=1.0, uD=0.0, carriers="natori"):
    n_s, p_s = carrier_densities(u, Eg_kT, N0e, N0h, uD, carriers)
    return m_body * u * (KB * T / Q) + Q * (n_s - p_s) / C_ox


def solve_u(V_G, Eg_kT, N0e, N0h, C_ox, T, m_body=1.0, n_iter=45, uD=0.0, carriers="natori"):
    shape = np.broadcast(V_G, Eg_kT, N0e, N0h, m_body).shape
    lo = np.full(shape, -400.0)
    hi = np.full(shape, 400.0)
    for _ in range(n_iter):
        mid = 0.5 * (lo + hi)
        too_small = V_G_of_u(mid, Eg_kT, N0e, N0h, C_ox, T, m_body, uD, carriers) < V_G
        lo = np.where(too_small, mid, lo)
        hi = np.where(too_small, hi, mid)
    return 0.5 * (lo + hi)


def ballistic_current(u, Eg_kT, N0e, N0h, vTe, vTh, V_DS, T, carriers="natori"):
    """Electron and hole currents per unit width (Natori 1994, Eq. 8)."""
    uD = Q * V_DS / (KB * T)
    k = 1.0 if carriers == "as_submitted" else 0.5
    I_n = k * Q * N0e * vTe * (F_half(u) - F_half(u - uD))
    w_src = -u - Eg_kT
    w_drn = w_src + uD
    I_p = k * Q * N0h * vTh * (F_half(w_drn) - F_half(w_src))
    return I_n, I_p


def ballisticity(m_dos, m_cond, lambda0_over_l, m_ref=0.5):
    """B = lambda/(2 l_kT + lambda), lambda ~ 1/(m_d sqrt(m_c)).
    lambda0_over_l may be a scalar or an array broadcastable to the masses
    (used in s04 to carry a material-specific scattering prefactor)."""
    lam = lambda0_over_l * (m_ref / m_dos) * np.sqrt(m_ref / m_cond)
    return lam / (2.0 + lam)


def compute_fom(Eg, m_dos_e, m_dos_h, m_cond_e, m_cond_h, eps_ch, t_ch,
                tech=TECH, n_vg=128, chunk=8, lambda0_over_l=None,
                g_v_e=None, g_v_h=None, return_u=False):
    """Figures of merit for n-type operation. All arrays (n_materials, n_draws).

    Returns I_ON, I_OFF, on_off, SS, DIBL, lambda, tau, energy, EDP, B and
    feasible (bool): True where I_OFF <= spec is reachable. With return_u, also u_off and u_on,
    the reduced electron Fermi level at the top of the barrier at the off and on points.
    """
    T, V_DD = tech["T"], tech["V_DD"]
    carriers = tech.get("carriers", "natori")
    uD = Q * V_DD / (KB * T)
    shape = np.broadcast(Eg, m_dos_e, m_dos_h, m_cond_e, m_cond_h, eps_ch, t_ch).shape
    ng = gate_terms(tech)
    C_ox = ng * tech["eps_ox"] * EPS0 / tech["EOT"]

    gve = tech["g_v"] if g_v_e is None else g_v_e
    gvh = tech["g_v"] if g_v_h is None else g_v_h
    Eg_kT = Eg * Q / (KB * T)
    N0e = _dos_prefactor(m_dos_e, gve, T)
    N0h = _dos_prefactor(m_dos_h, gvh, T)
    vTe = _v_thermal(m_cond_e, T)
    vTh = _v_thermal(m_cond_h, T)

    lam = scale_length(eps_ch, t_ch, tech["eps_ox"], tech["EOT"], ng)
    dibl_fac = np.exp(-tech["L_g"] / (2.0 * lam))
    m_body = body_factor(eps_ch, t_ch, C_ox, tech)
    SS = m_body * (KB * T / Q) * np.log(10.0) * 1e3
    DIBL = 1000.0 * 0.8 * dibl_fac

    flat = [np.asarray(x, float).reshape(-1) for x in
            np.broadcast_arrays(Eg_kT, N0e, N0h, vTe, vTh, m_body, np.zeros(shape))[:6]]
    n_tot = flat[0].size
    I_on_f = np.empty(n_tot)
    I_off_f = np.empty(n_tot)
    feas_f = np.empty(n_tot, dtype=bool)
    u_on_f = np.empty(n_tot) if return_u else None
    u_off_f = np.empty(n_tot) if return_u else None
    BLOCK = max(1, int(chunk) * 4096)
    target = tech["I_OFF"]
    frac = np.linspace(0.0, 1.0, n_vg)[None, :]

    for s in range(0, n_tot, BLOCK):
        e = min(s + BLOCK, n_tot)
        eg, n0e, n0h, ve, vh, mb = (a[s:e][:, None] for a in flat)
        u_lo = -(eg + 25.0)
        u_hi = np.full_like(eg, 30.0)
        u = u_lo + (u_hi - u_lo) * frac

        In, Ip = ballistic_current(u, eg, n0e, n0h, ve, vh, V_DD, T, carriers)
        Itot = In + Ip
        Vg = V_G_of_u(u, eg, n0e, n0h, C_ox, T, mb, uD, carriers)

        imin = np.argmin(Itot, axis=1)
        rows = np.arange(Itot.shape[0])
        on_branch = np.arange(n_vg)[None, :] >= imin[:, None]
        masked = np.where(on_branch, Itot, -np.inf)

        I_floor = Itot[rows, imin]
        reachable = I_floor <= target
        hit = masked >= target
        any_hit = reachable & hit.any(axis=1)
        idx = np.where(any_hit, np.argmax(hit, axis=1), imin)

        i1 = np.clip(idx, 1, n_vg - 1)
        i0 = i1 - 1
        lI0 = np.log(np.maximum(Itot[rows, i0], 1e-300))
        lI1 = np.log(np.maximum(Itot[rows, i1], 1e-300))
        V0, V1 = Vg[rows, i0], Vg[rows, i1]
        denom = np.where(np.abs(lI1 - lI0) < 1e-12, 1e-12, lI1 - lI0)
        w = (np.log(target) - lI0) / denom
        v_interp = V0 + np.clip(w, 0.0, 1.0) * (V1 - V0)
        v_off = np.where(any_hit & (idx > imin), v_interp, Vg[rows, idx])

        v_on = v_off + V_DD
        u_on = solve_u(v_on[:, None], eg, n0e, n0h, C_ox, T, mb, uD=uD, carriers=carriers)
        In_on, Ip_on = ballistic_current(u_on, eg, n0e, n0h, ve, vh, V_DD, T, carriers)
        I_on_f[s:e] = (In_on + Ip_on).ravel()
        I_off_f[s:e] = np.where(any_hit, target, I_floor)
        feas_f[s:e] = any_hit
        if return_u:
            u_on_f[s:e] = u_on.ravel()
            u_off_f[s:e] = solve_u(v_off[:, None], eg, n0e, n0h, C_ox, T, mb, uD=uD, carriers=carriers).ravel()

    I_on = I_on_f.reshape(shape)
    I_off = I_off_f.reshape(shape)
    feasible = feas_f.reshape(shape)

    if lambda0_over_l is not None:
        B = ballisticity(m_dos_e, m_cond_e, lambda0_over_l)
        I_on = I_on * B
    else:
        B = np.ones_like(I_on)

    C_g = C_ox * tech["L_g"]
    tau = C_g * V_DD / np.maximum(I_on, 1e-30)
    energy = C_g * V_DD**2
    out = {
        "I_ON": I_on, "I_OFF": I_off, "on_off": I_on / np.maximum(I_off, 1e-30),
        "SS": np.broadcast_to(SS, shape).copy(), "DIBL": np.broadcast_to(DIBL, shape).copy(),
        "lambda": np.broadcast_to(lam, shape).copy(),
        "tau": tau, "energy": np.broadcast_to(energy, shape).copy(),
        "EDP": energy * tau, "B": np.broadcast_to(B, shape).copy(),
        "feasible": feasible,
    }
    if return_u:
        out["u_on"] = u_on_f.reshape(shape)
        out["u_off"] = u_off_f.reshape(shape)
    return out


def compute_fom_ptype(Eg, m_dos_e, m_dos_h, m_cond_e, m_cond_h, eps_ch, t_ch,
                      tech=TECH, g_v_e=None, g_v_h=None, **kw):
    """p-type figures of merit (|V_DD|, |I|) by exchanging electron and hole parameters.

    Exact for this model: with w = -u - E_g/kT, the charge balance and the two ballistic branches
    map onto each other with source and drain exchanged, so a p-FET is the n-FET of this model with
    the electron and hole masses (and valley degeneracies) swapped. The constant shift of V_G is
    irrelevant because the gate window is placed relative to the off-current point.
    """
    return compute_fom(Eg, m_dos_h, m_dos_e, m_cond_h, m_cond_e, eps_ch, t_ch,
                       tech=tech, g_v_e=g_v_h, g_v_h=g_v_e, **kw)


# --- independent check: two-stream occupation integrated numerically over k space -------------
def _two_stream_numeric(u, uD, m_d, m_c, g_v, T, n=1201):
    """Sheet density and net current per unit width of an elliptic 2D band, by direct summation over
    k space: states with k_x > 0 occupied with reduced Fermi level u (source), states with k_x < 0 with
    u - uD (drain). Transport along x with m_x = m_c, and m_y = m_d^2 / m_c so that sqrt(m_x m_y) = m_d.
    Spin 2 and g_v valleys. Uses no Fermi-Dirac integral and no prefactor of the model."""
    kT = KB * T
    mx, my = m_c * M0, (m_d ** 2 / m_c) * M0
    R = np.sqrt(max(u, u - uD, 0.0) + 46.0)
    half = n // 2
    x = (R / half) * np.arange(-half, half + 1)    # reduced k_x (E_x / kT = x^2); x = 0 exactly on the grid
    n = x.size
    X, Y = np.meshgrid(x, x, indexing="ij")
    e2 = X ** 2 + Y ** 2
    f_fwd = 1.0 / (1.0 + np.exp(np.clip(e2 - u, -700, 700.0)))
    f_bwd = 1.0 / (1.0 + np.exp(np.clip(e2 - (u - uD), -700, 700.0)))
    occ = np.where(X > 0, f_fwd, np.where(X < 0, f_bwd, 0.5 * (f_fwd + f_bwd)))
    h = x[1] - x[0]
    wts = np.full(n, h)
    wts[0] = wts[-1] = h / 2.0                     # trapezoid
    Wt = wts[:, None] * wts[None, :]
    dk2 = (2.0 * kT / HBAR ** 2) * np.sqrt(mx * my)   # d^2k = dk2 dx dy
    g = 2.0 * g_v / (2.0 * np.pi) ** 2
    n_s = g * dk2 * np.sum(occ * Wt)
    vx = np.sqrt(2.0 * kT / mx) * X
    J = Q * g * dk2 * np.sum(vx * occ * Wt)
    return float(n_s), float(J)


def flux_integral_check(Eg, m_dos_e, m_dos_h, m_cond_e, m_cond_h, g_e, g_h, u_points, tech, n=1201):
    """For each material and each reduced Fermi level u in u_points (its own off and on points), compare
    the model's n_s, p_s, I_n and I_p with _two_stream_numeric. Returns a list of dict rows."""
    T, V_DD = tech["T"], tech["V_DD"]
    carriers = tech.get("carriers", "natori")
    uD = Q * V_DD / (KB * T)
    rows = []
    for i in range(len(Eg)):
        egkt = Eg[i] * Q / (KB * T)
        N0e = _dos_prefactor(m_dos_e[i], g_e[i], T)
        N0h = _dos_prefactor(m_dos_h[i], g_h[i], T)
        vTe, vTh = _v_thermal(m_cond_e[i], T), _v_thermal(m_cond_h[i], T)
        for label, u in u_points[i].items():
            n_mod, p_mod = carrier_densities(np.array(u), egkt, N0e, N0h, uD, carriers)
            In_mod, Ip_mod = ballistic_current(np.array(u), egkt, N0e, N0h, vTe, vTh, V_DD, T, carriers)
            n_num, In_num = _two_stream_numeric(u, uD, m_dos_e[i], m_cond_e[i], g_e[i], T, n)
            w = -u - egkt
            p_num, Jh = _two_stream_numeric(w, -uD, m_dos_h[i], m_cond_h[i], g_h[i], T, n)
            rows.append(dict(index=i, point=label, u=float(u), w=float(w),
                             n_ratio=float(n_mod) / n_num, In_ratio=float(In_mod) / In_num,
                             p_ratio=float(p_mod) / p_num, Ip_ratio=float(Ip_mod) / (-Jh)))
    return rows


# --- unit tests (cell10 set plus revision additions) -------------------------
def run_unit_tests(log=print):
    res = []
    T = 300.0
    md = np.array([0.5]); mc = np.array([0.5])
    N0 = _dos_prefactor(md, 2.0, T); vT = _v_thermal(mc, T)
    u = np.array([-8.0]); uD = 40.0
    n_s, _ = carrier_densities(u, 100.0, N0, N0, uD)
    I = 0.5 * Q * N0 * vT * (F_half(u) - F_half(u - uD))
    ratio = float(np.ravel(I / (Q * n_s * vT))[0])
    res.append(("(a) non-degenerate saturated limit: I_n -> q n_s v_T with the two-stream n_s", abs(ratio - 1) < 0.05,
                f"ratio={ratio:.4f}"))
    i_leg, _ = ballistic_current(u, 100.0, N0, N0, vT, vT, uD * KB * T / Q, T, "as_submitted")
    i_nat, _ = ballistic_current(u, 100.0, N0, N0, vT, vT, uD * KB * T / Q, T, "natori")
    res.append(("(b) legacy current is twice Natori's Eq. (8) at the same u", abs(float(np.ravel(i_leg / i_nat)[0]) - 2.0) < 1e-12,
                f"{float(np.ravel(i_leg / i_nat)[0]):.6f}"))

    kT_q_dec = (KB * T / Q) * np.log(10.0) * 1e3
    res.append(("(c) thermionic limit (kT/q) ln10 at 300 K is 59.5 mV/dec", abs(kT_q_dec - 59.52) < 0.05,
                f"{kT_q_dec:.2f} mV/dec"))

    base = dict(m_dos_e=np.array([[0.5]]), m_dos_h=np.array([[0.6]]),
                m_cond_e=np.array([[0.5]]), m_cond_h=np.array([[0.6]]),
                eps_ch=np.array([[5.0]]), t_ch=np.array([[6e-10]]))
    r1 = compute_fom(Eg=np.array([[0.6]]), **base)
    r2 = compute_fom(Eg=np.array([[2.0]]), **base)
    res.append(("(f) on/off increases with E_g", r2["on_off"][0, 0] > 3 * r1["on_off"][0, 0], ""))
    res.append(("(g) feasibility flag: E_g = 2.0 eV feasible", bool(r2["feasible"][0, 0]), ""))
    res.append(("(h) feasibility flag: E_g = 0.6 eV infeasible at V_DD = 0.65 V",
                not bool(r1["feasible"][0, 0]), f"I_OFF={r1['I_OFF'][0,0]:.3g} A/m"))

    sym = dict(m_dos_e=np.array([[0.4]]), m_dos_h=np.array([[0.4]]),
               m_cond_e=np.array([[0.4]]), m_cond_h=np.array([[0.4]]),
               eps_ch=np.array([[5.0]]), t_ch=np.array([[6e-10]]))
    a = compute_fom(Eg=np.array([[1.8]]), **sym)["I_ON"][0, 0]
    b = compute_fom_ptype(Eg=np.array([[1.8]]), **sym)["I_ON"][0, 0]
    res.append(("(i) p-type == n-type for symmetric bands", abs(a / b - 1) < 1e-12, f"{a:.6g} vs {b:.6g}"))

    t0 = compute_fom(Eg=np.array([[2.0]]), **base)["I_ON"][0, 0]
    t1 = compute_fom(Eg=np.array([[2.0]]), tech=make_tech(beta=10.0, m_body=None), **base)["I_ON"][0, 0]
    res.append(("(j) explicit defaults reproduce defaults", t0 == t1, ""))

    sg = compute_fom(Eg=np.array([[2.0]]), tech=make_tech(gate="SG"), **base)
    res.append(("(k) gate = 'SG' is numerically identical to gate = 'as_submitted'", sg["I_ON"][0, 0] == t0, ""))
    dg = compute_fom(Eg=np.array([[2.0]]), tech=make_tech(gate="DG"), **base)
    rat = dg["I_ON"][0, 0] / t0
    res.append(("(l) gate = 'DG': I_ON(DG)/I_ON(SG) within 1.6 to 2.6 and thermionic limit <= SS(DG) < SS(SG)",
                1.6 < rat < 2.6 and kT_q_dec <= dg["SS"][0, 0] < sg["SS"][0, 0],
                f"ratio {rat:.3f}, SS {sg['SS'][0, 0]:.1f} -> {dg['SS'][0, 0]:.1f} mV/dec"))

    allok = True
    for name, ok, note in res:
        allok &= bool(ok)
        log(f"  [{'PASS' if ok else 'FAIL'}] {name}   {note}")
    return allok
