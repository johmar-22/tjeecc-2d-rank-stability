# Revision results (JCE round 1)

Generated from /content/drive/MyDrive/TJEECC/data/processed into /content/drive/MyDrive/TJEECC/revision_jce_r1/r140/outputs_DG_geff. All numbers below are produced by this package; GATE = DG: every stage except s00 uses the double-gate electrostatics, so the 'submitted rule' column differs from the manuscript by design; the single-gate run lives in outputs/.

Device-model settings of this run: gate **DG**, valley model **g_eff**, material set **all 754**

## Reproduction gate (s00)

PASS = True; details: `{'unit_tests': True, 'central_identical': True, 'section52': {'resolved_095': 15.4, 'tied': 21.4, 'entropy_all': 0.812, 'entropy_top30': 0.561, 'lcb_overlap': 4}, 'section52_reproduced': True, 'validation_identical': True, 'flux_integral_identical': True, 'PASS': True}`

## Section 5.2 statistics (s01, sigma_ln_m = 0.20)

| Quantity | Submitted rule | Feasible rule |
|---|---|---|
| Materials failing the off-current spec (central) | not reported | 21 of 754 |
| Top-30 pairs with dominance probability > 0.95 (%) | 24.6 | 29.9 |
| ... > 0.90 (%) | 30.1 | 32.4 |
| ... > 0.99 (%) | 16.6 | 21.1 |
| Top-30 pairs tied, 0.4 to 0.6 (%) | 27.1 | 30.1 |
| Median normalised rank entropy, all | 0.804 | 0.785 |
| Median normalised rank entropy, top 30 | 0.616 | 0.557 |
| Kendall tau_b vs reference | 0.815 | 0.789 |
| Top-10 retention (%) | 61.1 | 76.2 |
| Mean vs 10th-percentile top-10 overlap | 6 | 8 |
| Rank 10 to 11 separation (%) | 0.40 | 0.34 |
| Median per-material relative sigma (%) | 10.38 | 10.57 |

Monte Carlo draws: 2000; Mahalanobis threshold d = 3.103

## Table 4, feasible rule (s01)

| Rank | By posterior mean | P(meets spec) | By 10th percentile | Entropy |
|---|---|---|---|---|
| 1 | Br1-Tl1 | 1.00 | Br1-Tl1 | 0.162 |
| 2 | Sb1 | 1.00 | Sb1 | 0.236 |
| 3 | Pb1-Se1 | 0.99 | Pb1-Se1 | 0.223 |
| 4 | Ga1-Te1 | 1.00 | Bi1-O4-P1 | 0.270 |
| 5 | Bi1-O4-P1 | 1.00 | Bi1-H1-O6-S2 | 0.263 |
| 6 | Al1-Ge1-Te3 | 1.00 | Al1-Ge1-Te3 | 0.307 |
| 7 | Bi1-H1-O6-S2 | 1.00 | Ge1-P1-Te3 | 0.434 |
| 8 | P1-Sb1 | 0.99 | P1-Sb1 | 0.495 |
| 9 | Ge1-P1-Te3 | 0.97 | In1-Se1-Si1 | 0.511 |
| 10 | Bi1-F1-Te1 | 0.95 | Ge1-In1-Te3 | 0.475 |

## Reviewer comment 7 (s01)

| set | n_beyond_mahal95 | n_outside_box | n_anchored | beyond95 | outside_box |
|---|---|---|---|---|---|
| Fig5 top30 central, submitted | 2 | 3 | 7.0 | Cl1-N1-Ti1;Br1-N1-Ti1 | As1-Ir1-Te3;I1-Pt1;Hf3-N2-O2 |
| Fig5 top30 central, feasible | 3 | 0 | 8.0 | Cl1-N1-Ti1;Br1-N1-Ti1;Br1-Cl1-N2-Ti2 |  |
| Table4 mean column, submitted | 0 | 3 |  |  | I1-Pt1;As1-Ir1-Te3;Hf3-N2-O2 |
| Table4 lcb column, submitted | 0 | 1 |  |  | As1-Ir1-Te3 |
| Table4 mean column, feasible | 0 | 0 |  |  |  |
| Table4 lcb column, feasible | 0 | 0 |  |  |  |

## Empirical effective-mass dispersion (s02)

Recommendation:

```
{
 "sigma_ln_m_empirical": 0.219,
 "basis": "material-specific robust spread of ln(m_C2DB/m_G0W0), electrons (Rasmussen-Thygesen 2015)",
 "n": 27,
 "ci90": [
  0.09091989516867433,
  0.29885819275663755
 ],
 "bracket_low_code_to_code": 0.131,
 "bracket_note": "Ha-Giustino (same functional, different code, SOC) gives the lower bound; Rasmussen-Thygesen (G0W0 vs PBE) the recommended value",
 "tail_fraction_code_to_code": 0.1276595744680851,
 "caveats": [
  "Rasmussen-Thygesen fit 19 k-points of a 30x30 mesh: part of the spread is fitting error (conservative)",
  "Ha-Giustino masses are 300 K thermal averages; C2DB are band-edge curvatures",
  "matched sets are dominated by TMDs/TMOs; heavy-element compounds of the shortlist are under-represented",
  "the common (order-preserving) part is NOT used as a ranking uncertainty"
 ]
}
```

## Sigma sweep (s03, reviewer comment 8)

| sigma_ln_m | rule | kendall_tau | top10_retention_pct | resolved_0.95_pct | tied_pct | mean_vs_lcb_overlap |
|---|---|---|---|---|---|---|
| 0.0 | submitted | 0.952 | 63.07 | 36.092 | 25.977 | 5 |
| 0.0 | feasible | 0.923 | 84.54 | 52.184 | 18.391 | 9 |
| 0.05 | submitted | 0.921 | 62.35 | 31.264 | 24.138 | 5 |
| 0.05 | feasible | 0.891 | 83.36 | 40.92 | 20.46 | 9 |
| 0.1 | submitted | 0.886 | 62.295 | 27.126 | 27.356 | 5 |
| 0.1 | feasible | 0.857 | 81.675 | 34.943 | 24.138 | 9 |
| 0.2 | submitted | 0.815 | 60.19 | 24.138 | 27.816 | 6 |
| 0.2 | feasible | 0.791 | 76.02 | 29.655 | 31.264 | 8 |
| 0.219 | submitted | 0.801 | 60.31 | 22.989 | 27.586 | 6 |
| 0.219 | feasible | 0.776 | 74.66 | 29.425 | 33.563 | 8 |
| 0.3 | submitted | 0.746 | 58.61 | 19.08 | 28.506 | 6 |
| 0.3 | feasible | 0.723 | 67.59 | 22.299 | 37.471 | 8 |
| 0.4 | submitted | 0.681 | 54.975 | 12.874 | 30.345 | 6 |
| 0.4 | feasible | 0.661 | 56.935 | 14.483 | 41.149 | 8 |

### Common vs material-specific mass error (s03)

| sigma_ln_m | rho_common | sigma_material_specific | kendall_tau | resolved_0.95_pct | top10_retention_pct |
|---|---|---|---|---|---|
| 0.2 | 0.0 | 0.2 | 0.79 | 29.885 | 75.905 |
| 0.2 | 0.5 | 0.141 | 0.824 | 30.805 | 78.135 |
| 0.2 | 0.9 | 0.063 | 0.869 | 33.793 | 80.385 |
| 0.219 | 0.0 | 0.219 | 0.778 | 28.966 | 74.835 |
| 0.219 | 0.5 | 0.155 | 0.813 | 28.966 | 77.295 |
| 0.219 | 0.9 | 0.069 | 0.86 | 31.034 | 79.84 |

## Transport regime with scattering prefactor (s04, reviewer comment 4)

| sigma_A_known | sigma_A_uncertain | regime | B_median | spread_median_dec | kendall_tau | resolved_0.95_pct |
|---|---|---|---|---|---|---|
| 0.0 | 0.0 | 0.1 | 0.032 | 0.337 | 0.795 | 27.816 |
| 0.0 | 0.0 | 0.25 | 0.077 | 0.326 | 0.795 | 28.506 |
| 0.0 | 0.0 | 0.5 | 0.143 | 0.311 | 0.795 | 31.954 |
| 0.0 | 0.0 | 1.0 | 0.25 | 0.285 | 0.794 | 35.632 |
| 0.0 | 0.0 | 2.0 | 0.4 | 0.248 | 0.793 | 34.713 |
| 0.0 | 0.0 | 4.0 | 0.572 | 0.206 | 0.791 | 33.793 |
| 0.0 | 0.0 | 8.0 | 0.728 | 0.169 | 0.789 | 33.103 |
| 0.0 | 0.0 | 20.0 | 0.87 | 0.131 | 0.788 | 31.724 |
| 0.0 | 0.0 | 100.0 | 0.971 | 0.104 | 0.788 | 31.034 |
| 0.0 | 0.0 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |
| 0.5 | 0.0 | 0.1 | 0.032 | 0.336 | 0.802 | 30.115 |
| 0.5 | 0.0 | 0.25 | 0.077 | 0.326 | 0.802 | 32.184 |
| 0.5 | 0.0 | 0.5 | 0.143 | 0.312 | 0.801 | 38.161 |
| 0.5 | 0.0 | 1.0 | 0.251 | 0.285 | 0.8 | 37.241 |
| 0.5 | 0.0 | 2.0 | 0.401 | 0.249 | 0.798 | 34.943 |
| 0.5 | 0.0 | 4.0 | 0.572 | 0.206 | 0.796 | 34.253 |
| 0.5 | 0.0 | 8.0 | 0.728 | 0.169 | 0.793 | 33.333 |
| 0.5 | 0.0 | 20.0 | 0.87 | 0.131 | 0.79 | 31.724 |
| 0.5 | 0.0 | 100.0 | 0.971 | 0.104 | 0.789 | 30.805 |
| 0.5 | 0.0 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |
| 0.5 | 0.5 | 0.1 | 0.032 | 0.53 | 0.73 | 15.172 |
| 0.5 | 0.5 | 0.25 | 0.077 | 0.509 | 0.731 | 15.402 |
| 0.5 | 0.5 | 0.5 | 0.143 | 0.478 | 0.732 | 24.138 |
| 0.5 | 0.5 | 1.0 | 0.251 | 0.43 | 0.735 | 32.644 |
| 0.5 | 0.5 | 2.0 | 0.401 | 0.357 | 0.74 | 34.253 |
| 0.5 | 0.5 | 4.0 | 0.572 | 0.282 | 0.748 | 33.563 |
| 0.5 | 0.5 | 8.0 | 0.728 | 0.21 | 0.757 | 33.103 |
| 0.5 | 0.5 | 20.0 | 0.87 | 0.145 | 0.77 | 31.724 |
| 0.5 | 0.5 | 100.0 | 0.971 | 0.105 | 0.785 | 31.034 |
| 0.5 | 0.5 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |
| 1.0 | 1.0 | 0.1 | 0.03 | 0.883 | 0.643 | 8.736 |
| 1.0 | 1.0 | 0.25 | 0.073 | 0.844 | 0.646 | 11.264 |
| 1.0 | 1.0 | 0.5 | 0.135 | 0.787 | 0.649 | 14.023 |
| 1.0 | 1.0 | 1.0 | 0.238 | 0.693 | 0.655 | 19.77 |
| 1.0 | 1.0 | 2.0 | 0.385 | 0.567 | 0.664 | 30.345 |
| 1.0 | 1.0 | 4.0 | 0.556 | 0.433 | 0.678 | 31.954 |
| 1.0 | 1.0 | 8.0 | 0.715 | 0.315 | 0.696 | 31.954 |
| 1.0 | 1.0 | 20.0 | 0.862 | 0.191 | 0.724 | 31.034 |
| 1.0 | 1.0 | 100.0 | 0.969 | 0.113 | 0.766 | 31.494 |
| 1.0 | 1.0 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |
| 1.25 | 1.25 | 0.1 | 0.03 | 1.071 | 0.612 | 5.977 |
| 1.25 | 1.25 | 0.25 | 0.072 | 1.02 | 0.615 | 9.655 |
| 1.25 | 1.25 | 0.5 | 0.135 | 0.95 | 0.619 | 12.184 |
| 1.25 | 1.25 | 1.0 | 0.237 | 0.835 | 0.625 | 18.851 |
| 1.25 | 1.25 | 2.0 | 0.384 | 0.691 | 0.635 | 22.989 |
| 1.25 | 1.25 | 4.0 | 0.555 | 0.532 | 0.649 | 29.885 |
| 1.25 | 1.25 | 8.0 | 0.713 | 0.374 | 0.668 | 31.034 |
| 1.25 | 1.25 | 20.0 | 0.862 | 0.229 | 0.698 | 31.034 |
| 1.25 | 1.25 | 100.0 | 0.969 | 0.12 | 0.749 | 31.034 |
| 1.25 | 1.25 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |
| 1.9 | 1.9 | 0.1 | 0.03 | 1.567 | 0.561 | 4.598 |
| 1.9 | 1.9 | 0.25 | 0.071 | 1.485 | 0.564 | 6.667 |
| 1.9 | 1.9 | 0.5 | 0.133 | 1.376 | 0.568 | 8.736 |
| 1.9 | 1.9 | 1.0 | 0.235 | 1.213 | 0.574 | 13.333 |
| 1.9 | 1.9 | 2.0 | 0.38 | 1.007 | 0.583 | 18.391 |
| 1.9 | 1.9 | 4.0 | 0.551 | 0.789 | 0.596 | 19.77 |
| 1.9 | 1.9 | 8.0 | 0.71 | 0.574 | 0.613 | 24.368 |
| 1.9 | 1.9 | 20.0 | 0.86 | 0.354 | 0.642 | 29.195 |
| 1.9 | 1.9 | 100.0 | 0.968 | 0.15 | 0.697 | 30.805 |
| 1.9 | 1.9 | ballistic | 1.0 | 0.092 | 0.789 | 30.345 |

Grounded scattering prefactor (Ha and Giustino 2024, aiBTE mobilities):

```
{
 "source": "Ha & Giustino, npj Comput Mater 10, 229 (2024), aiBTE, SOC, 300 K",
 "definition": "ln A = ln(mu_e * m_d * m_c), source masses (Suppl. Table 2)",
 "electrons": {
  "n": 14,
  "plain_sd": 1.2505027226225611,
  "robust_sd": 1.8950898970349186,
  "min": 0.1289603362465087,
  "max": 3.707614968129564
 },
 "holes": {
  "n": 14,
  "plain_sd": 1.7482266791475007,
  "robust_sd": 1.880527538144886,
  "min": 0.1500350794935714,
  "max": 6.13524774339313
 },
 "primary": "plain_sd",
 "materials": [
  "MoS2",
  "Sb",
  "SiH",
  "Tl2O",
  "Bi2TeSe2",
  "GeSe",
  "SnTe",
  "ZrSe2",
  "HfSe2",
  "TiNCl",
  "TiNBr",
  "WS2",
  "WTe2",
  "Bi"
 ],
 "caveat": "14 materials selected by the source (Emin pre-screen for high mobility, plus closely related compounds); not a random sample of C2DB. h-Bi hole mobility is read from Fig. 18 (not tabulated) and its ring-shaped valence band makes A_h ill-defined"
}
```

## Sobol (s05)

| regime | design | fom | param | ST_median | ST_conf_median | n_materials | influential |
|---|---|---|---|---|---|---|---|
| saturated | consistent | feasible | Eg | 1.013 | 0.089 | 5 | True |
| saturated | submitted | feasible | Eg | 1.006 | 0.116 | 2 | True |
| gap-sensitive | consistent | feasible | Eg | 1.001 | 0.059 | 20 | True |
| saturated | consistent | I_ON | mass (shared) | 1.0 | 0.062 | 15 | True |
| saturated | consistent | on_off | mass (shared) | 1.0 | 0.062 | 20 | True |
| gap-sensitive | submitted | feasible | Eg | 0.998 | 0.057 | 19 | True |
| gap-sensitive | submitted | on_off | Eg | 0.996 | 0.052 | 20 | True |
| gap-sensitive | consistent | on_off | Eg | 0.996 | 0.061 | 20 | True |
| saturated | submitted | I_ON | m_cond_e | 0.949 | 0.056 | 18 | True |
| saturated | submitted | on_off | m_cond_e | 0.947 | 0.056 | 20 | True |
| saturated | submitted | feasible | m_dos_h | 0.131 | 0.068 | 2 | True |
| saturated | submitted | on_off | m_dos_e | 0.051 | 0.004 | 20 | True |
| saturated | submitted | I_ON | m_dos_e | 0.051 | 0.004 | 18 | True |
| gap-sensitive | consistent | feasible | mass (shared) | 0.018 | 0.013 | 20 | False |
| gap-sensitive | submitted | feasible | m_dos_e | 0.015 | 0.01 | 19 | False |
| gap-sensitive | consistent | on_off | mass (shared) | 0.004 | 0.0 | 20 | False |
| gap-sensitive | submitted | on_off | m_cond_e | 0.002 | 0.0 | 20 | False |
| saturated | consistent | on_off | eps | 0.0 | 0.0 | 20 | False |
| saturated | consistent | I_ON | eps | 0.0 | 0.0 | 15 | False |
| saturated | consistent | feasible | mass (shared) | 0.0 | 0.0 | 5 | False |

## Validation (s06, reviewer comments 1 and 3)

| row_id | transport_class | contact | I_ON_pub | ratio_submitted | ratio_gate_matched | ratio_primary | g_v_primary | SS_model | SS_model_primary | SS_ref | ratio_C_it0 | ratio_SS_matched | ratio_ptype_EOT_min | ratio_ptype_EOT_max | ratio_ptype_gate_matched_EOT_mid |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MoS2_EMA_6nm | dissipative | doped source/drain (EMA-NEGF MOSFET); Ni 2016 notes that the semi-empirical (SE) methods of Table 1 approximate the electrodes by doping (MOSFET) | 2133 | 0.58 | 1.74 | 1.71 | 1.87 | 93.98 | 71.35 | 80.0 | 0.69 | 0.78 |  |  |  |
| MoS2_EMA_8nm | dissipative | doped source/drain (EMA-NEGF MOSFET); Ni 2016 notes that the semi-empirical (SE) methods of Table 1 approximate the electrodes by doping (MOSFET) | 2100 | 0.82 | 2.04 | 2.07 | 1.87 | 79.88 | 66.62 | 65.0 | 0.96 | 1.07 |  |  |  |
| MoS2_DFT_10nm | ballistic | metal: bulk Ti electrodes, Schottky-barrier FET (Ni 2016, Fig. 2 and Methods) | 348 | 3.69 | 8.2 | 8.2 | 1.87 | 72.54 | 64.41 | 63.0 | 4.43 | 4.51 |  |  |  |
| MoS2_DFT_8nm | ballistic | metal: bulk Ti electrodes, Schottky-barrier FET (Ni 2016, Fig. 2 and Methods) | 273 | 3.99 | 9.99 | 9.98 | 1.87 | 79.88 | 66.14 | 67.0 | 4.83 | 5.29 |  |  |  |
| MoS2_DFT_6nm | ballistic | metal: bulk Ti electrodes, Schottky-barrier FET (Ni 2016, Fig. 2 and Methods) | 221 | 3.03 | 10.26 | 10.23 | 1.87 | 99.46 | 73.08 | 90.0 | 3.79 | 3.87 |  |  |  |
| WSe2_DFT_p_5nm | ballistic | doped: degenerately p-doped monolayer WSe2 electrodes (Sun 2020, Method) | 1464 | 0.69 | 2.52 | 2.24 | 1.0 | 120.33 | 82.88 | 82.0 |  |  | 0.94 | 0.5 | 2.52 |
| WSe2_DFT_p_7nm | ballistic | doped: degenerately p-doped monolayer WSe2 electrodes (Sun 2020, Method) | 1302 | 1.83 | 4.65 | 4.23 | 1.0 | 87.69 | 68.53 | 53.0 |  |  | 2.22 | 1.42 | 4.65 |
| WSe2_DFT_p_9nm | ballistic | doped: degenerately p-doped monolayer WSe2 electrodes (Sun 2020, Method) | 1292 | 2.51 | 5.54 | 5.08 | 1.0 | 75.33 | 64.9 | 41.0 |  |  | 2.92 | 2.0 | 5.54 |

## Valley degeneracy (s07, reviewer comment 2)

| variant | tau_central_vs_g2 | top10_overlap | top30_overlap | n_feasible | kendall_tau | resolved_0.95_pct | top10_retention_pct |
|---|---|---|---|---|---|---|---|
| g_v = 2 for all (submitted) | 1.0 | 10 | 30 | 733 | 0.789 | 24.828 | 70.9 |
| primary: g_eff + sampled fallback | 0.889 | 5 | 9 | 733 | 0.789 | 30.345 | 76.25 |
| g_eff, fallback fixed at 1 | 0.887 | 5 | 9 | 733 | 0.791 | 33.103 | 77.93 |
| g_eff, fallback fixed at 2 | 0.889 | 5 | 8 | 733 | 0.792 | 31.954 | 74.87 |
| g_eff, fallback fixed at 3 | 0.887 | 5 | 8 | 733 | 0.793 | 27.586 | 77.47 |
| g_eff capped at 4 | 0.891 | 5 | 9 | 733 | 0.789 | 30.575 | 76.15 |

## Full-band benchmark against Klinkert et al. 2020 (s08)

| formula | carrier | gate | I_ON_ref | I_ON_model | ln_ratio | residual |
|---|---|---|---|---|---|---|
| As4 | n | SG | 4440.0 | 2711.323 | -0.493 | -0.082 |
| As4 | p | SG | 5180.0 | 3981.247 | -0.263 | -0.118 |
| Ge2Se2 | n | SG | 3400.0 | 3746.134 | 0.097 | 0.508 |
| Ge2Se2 | p | SG | 4380.0 | 3788.029 | -0.145 | 0.0 |
| HfS2 | n | SG | 3270.0 | 2167.014 | -0.411 | 0.0 |
| HfS2 | p | SG | 3590.0 | 2950.218 | -0.196 | -0.051 |
| P4 | n | SG | 5010.0 | 3320.078 | -0.411 | -0.0 |
| P4 | p | SG | 5360.0 | 2814.101 | -0.644 | -0.499 |
| Sb2 | n | SG | 5110.0 | 4826.964 | -0.057 | 0.354 |
| Sb2 | p | SG | 3800.0 | 3738.922 | -0.016 | 0.129 |
| Si2H2 | n | SG | 4460.0 | 2897.286 | -0.431 | -0.02 |
| Si2H2 | p | SG | 3200.0 | 3203.119 | 0.001 | 0.146 |
| Ti2Br2N2 | n | SG | 3490.0 | 3230.117 | -0.077 | 0.334 |
| Ti2Br2N2 | p | SG | 3250.0 | 3574.567 | 0.095 | 0.24 |
| Ti2N2Cl2 | n | SG | 3440.0 | 3322.722 | -0.035 | 0.377 |
| Ti2N2Cl2 | p | SG | 3480.0 | 3616.908 | 0.039 | 0.184 |
| ZrS2 | n | SG | 3240.0 | 1998.875 | -0.483 | -0.072 |
| ZrS2 | p | SG | 3370.0 | 2847.228 | -0.169 | -0.023 |
| As4 | n | DG | 9150.0 | 5746.475 | -0.465 | -0.059 |
| As4 | p | DG | 10220.0 | 7334.494 | -0.332 | 0.108 |
| P4 | n | DG | 9510.0 | 6726.525 | -0.346 | 0.059 |
| P4 | p | DG | 10850.0 | 6277.773 | -0.547 | -0.108 |

| mass | corner | n | common_factor | sd_ln_IONref | sd_ln_IONmodel | kendall_tau | tau_p_value |
|---|---|---|---|---|---|---|---|
| best-dir | n-DG | 2 | 0.862 | 0.027 | 0.13 |  |  |
| best-dir | n-SG | 9 | 0.879 | 0.188 | 0.253 | 0.611 | 0.025 |
| best-dir | p-DG | 2 | 0.833 | 0.042 | 0.036 |  |  |
| best-dir | p-SG | 9 | 0.94 | 0.197 | 0.175 | 0.222 | 0.477 |
| harmonic | n-DG | 2 | 0.666 | 0.027 | 0.111 |  |  |
| harmonic | n-SG | 9 | 0.663 | 0.188 | 0.27 | 0.389 | 0.18 |
| harmonic | p-DG | 2 | 0.644 | 0.042 | 0.11 |  |  |
| harmonic | p-SG | 9 | 0.865 | 0.197 | 0.133 | 0.278 | 0.358 |
| harmonic, g_v = 2 | n-DG | 2 | 0.67 | 0.027 | 0.141 |  |  |
| harmonic, g_v = 2 | n-SG | 9 | 0.693 | 0.188 | 0.273 | 0.333 | 0.26 |
| harmonic, g_v = 2 | p-DG | 2 | 0.661 | 0.042 | 0.217 |  |  |
| harmonic, g_v = 2 | p-SG | 9 | 0.867 | 0.197 | 0.178 | 0.167 | 0.612 |

sigma_delta (to s09) = 0.235; harmonic: {'n': 18, 'sigma_delta_robust': 0.18310575961408743, 'sigma_delta_plain': 0.23457702033463085, 'between_material_sd_ln_IONref': 0.1875717791182747}; best-direction: {'n': 18, 'sigma_delta_robust': 0.16771306290850158, 'sigma_delta_plain': 0.17731696731851992, 'between_material_sd_ln_IONref': 0.1875717791182747}

DG/SG ratio, model vs Klinkert:

| formula | carrier | mass | ref_DG_over_SG | model_DG_over_SG |
|---|---|---|---|---|
| As4 | n | best-dir | 2.061 | 2.124 |
| As4 | n | harmonic | 2.061 | 2.119 |
| As4 | n | harmonic, g_v = 2 | 2.061 | 2.246 |
| As4 | p | best-dir | 1.973 | 1.847 |
| As4 | p | harmonic | 1.973 | 1.842 |
| As4 | p | harmonic, g_v = 2 | 1.973 | 2.004 |
| P4 | n | best-dir | 1.898 | 2.032 |
| P4 | n | harmonic | 1.898 | 2.026 |
| P4 | n | harmonic, g_v = 2 | 1.898 | 2.216 |
| P4 | p | best-dir | 2.024 | 2.232 |
| P4 | p | harmonic | 2.024 | 2.231 |
| P4 | p | harmonic, g_v = 2 | 2.024 | 2.216 |

## Model-form parameters (s09)

| change | n_feasible | mean_ln_ratio | sd_ln_ratio | kendall_tau_feasible_subset | top10_overlap | top30_overlap |
|---|---|---|---|---|---|---|
| beta = 5 | 733 | 0.004 | 0.021 | 0.988 | 9 | 30 |
| beta = 20 | 733 | -0.008 | 0.042 | 0.978 | 9 | 28 |
| C_it = 0 | 733 | 0.096 | 0.025 | 0.975 | 10 | 27 |
| C_it = 2 uF/cm2 | 733 | -0.097 | 0.024 | 0.976 | 9 | 28 |
| g_v = 2 (all, as submitted) | 733 | 0.024 | 0.093 | 0.893 | 5 | 9 |
| g_v = 1 (all) | 735 | 0.022 | 0.083 | 0.914 | 4 | 12 |
| g_v = 4 (all) | 723 | -0.023 | 0.136 | 0.889 | 5 | 11 |
| gate = SG (submitted form) | 733 | -0.752 | 0.092 | 0.905 | 8 | 11 |
| eps_ch static (ionic included) | 733 | -0.108 | 0.472 | 0.815 | 7 | 18 |
| eps_ch with constant sheet polarizability | 733 | 0.008 | 0.043 | 0.973 | 8 | 29 |

## Model discrepancy term (s09)

| sigma_delta | basis | kendall_tau | top10_retention_pct | top20_retention_pct | entropy_median_all | entropy_median_top30 | mean_vs_lcb_overlap | n_pairs | tied_pct | resolved_0.80_pct | resolved_0.90_pct | resolved_0.95_pct | resolved_0.99_pct | mc_se_at_0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.0 | grid | 0.789 | 75.98 | 68.24 | 0.774 | 0.554 | 8 | 435 | 30.805 | 39.31 | 32.644 | 30.115 | 17.011 | 0.007 |
| 0.1 | grid | 0.718 | 63.49 | 56.345 | 0.827 | 0.714 | 9 | 435 | 40.92 | 31.034 | 21.839 | 15.632 | 5.517 | 0.007 |
| 0.161 | s08 bootstrap 90% CI, low | 0.656 | 51.23 | 45.005 | 0.855 | 0.777 | 9 | 435 | 47.816 | 22.989 | 14.713 | 7.356 | 0.0 | 0.007 |
| 0.2 | grid | 0.617 | 44.06 | 38.96 | 0.867 | 0.799 | 8 | 435 | 51.954 | 18.391 | 10.575 | 3.448 | 0.0 | 0.007 |
| 0.21 | net of all parameter spread (lower bound) | 0.607 | 42.35 | 37.68 | 0.87 | 0.806 | 8 | 435 | 52.414 | 17.011 | 9.195 | 2.529 | 0.0 | 0.007 |
| 0.224 | net of code-to-code mass spread (primary) | 0.594 | 40.1 | 35.815 | 0.874 | 0.813 | 8 | 435 | 52.874 | 16.322 | 7.586 | 1.149 | 0.0 | 0.007 |
| 0.235 | s08 total (Klinkert residual) | 0.583 | 38.35 | 34.52 | 0.876 | 0.819 | 8 | 435 | 53.793 | 15.632 | 7.126 | 0.46 | 0.0 | 0.007 |
| 0.3 | grid | 0.527 | 29.81 | 28.295 | 0.888 | 0.838 | 8 | 435 | 57.241 | 13.333 | 2.759 | 0.0 | 0.0 | 0.007 |
| 0.307 | s08 bootstrap 90% CI, high | 0.522 | 28.98 | 27.705 | 0.889 | 0.839 | 9 | 435 | 57.931 | 12.644 | 1.839 | 0.0 | 0.0 | 0.007 |

## Permittivity check (s09)

| formula | uid | t_c2db_A | eps_el_c2db | sheet_el_c2db_A | sheet_el_ref_A | ratio_el | sheet_static_c2db_A | sheet_static_ref_A | ratio_static | eps_scale | kendall_tau_vs_primary | top10_overlap | top30_overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MoS2 | 1MoS2-1 | 3.127 | 25.883 | 77.812 | 87.984 | 0.884 | 79.019 | 88.595 | 0.892 |  |  |  |  |
| MoSe2 | 1MoSe2-1 | 3.338 | 28.404 | 91.478 | 102.542 | 0.892 | 95.239 | 106.436 | 0.895 |  |  |  |  |
| MoTe2 | 1MoTe2-1 | 3.61 | 33.957 | 118.983 | 132.77 | 0.896 | 131.972 | 146.26 | 0.902 |  |  |  |  |
| WS2 | 1WS2-1 | 3.146 | 23.28 | 70.084 | 79.56 | 0.881 | 70.422 | 79.56 | 0.885 |  |  |  |  |
| WSe2 | 1WSe2-1 | 3.359 | 25.657 | 82.813 | 92.664 | 0.894 | 84.468 | 94.608 | 0.893 |  |  |  |  |
| HfS2 | 1HfS2-1 | 2.896 | 16.639 | 45.294 | 52.808 | 0.858 | 225.944 | 301.924 | 0.748 |  |  |  |  |
| HfSe2 | 1HfSe2-1 | 3.152 | 22.453 | 67.614 | 79.077 | 0.855 | 341.961 | 502.66 | 0.68 |  |  |  |  |
| ZrS2 | 1ZrS2-1 | 2.892 | 19.28 | 52.861 | 58.548 | 0.903 | 286.782 | 377.118 | 0.76 |  |  |  |  |
| TiNCl | 2ClNTi-1 | 5.245 | 13.368 | 64.864 | 89.832 | 0.722 | 583.542 | 579.338 | 1.007 |  |  |  |  |
| TiNBr | 2BrNTi-1 | 5.515 | 14.341 | 73.569 | 101.64 | 0.724 | 515.751 | 554.484 | 0.93 |  |  |  |  |
|  |  |  |  |  |  |  |  |  |  | 0.6 | 0.98 | 9.0 | 29.0 |
|  |  |  |  |  |  |  |  |  |  | 0.8 | 0.989 | 9.0 | 30.0 |
|  |  |  |  |  |  |  |  |  |  | 1.25 | 0.983 | 9.0 | 28.0 |

## Band-edge reliability: rank stability by subset (s12)

| subset | n_materials | kendall_tau | top10_retention_pct | top20_retention_pct | entropy_median_all | entropy_median_top30 | mean_vs_lcb_overlap | n_pairs | tied_pct | resolved_0.80_pct | resolved_0.90_pct | resolved_0.95_pct | resolved_0.99_pct | mc_se_at_0.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 754 | 0.789 | 76.205 | 68.36 | 0.785 | 0.557 | 8 | 435 | 30.115 | 39.31 | 32.414 | 29.885 | 21.149 | 0.005 |
| no_kp | 751 | 0.789 | 66.885 | 64.845 | 0.785 | 0.596 | 6 | 435 | 37.471 | 31.724 | 24.368 | 22.299 | 15.172 | 0.005 |
| no_kp_barrier | 646 | 0.787 | 67.845 | 67.572 | 0.782 | 0.592 | 7 | 435 | 34.943 | 33.563 | 25.057 | 22.989 | 15.632 | 0.005 |
| strict | 428 | 0.739 | 67.07 | 68.785 | 0.812 | 0.617 | 8 | 435 | 30.575 | 35.172 | 23.908 | 20.23 | 14.023 | 0.005 |

## Band-edge reliability: top 10 per subset (s12)

| subset | rank | mean_comp | mean_I_ON | mean_fallback_g_v_e | lcb_comp | lcb_I_ON_p10 |
|---|---|---|---|---|---|---|
| all | 1 | Br1-Tl1 | 11322.448 | True | Br1-Tl1 | 8411.229 |
| all | 2 | Sb1 | 8978.231 | False | Sb1 | 7845.492 |
| all | 3 | Pb1-Se1 | 8302.989 | False | Pb1-Se1 | 7684.928 |
| all | 4 | Ga1-Te1 | 7367.064 | True | Bi1-O4-P1 | 6858.535 |
| all | 5 | Bi1-O4-P1 | 7152.799 | False | Bi1-H1-O6-S2 | 6835.721 |
| all | 6 | Al1-Ge1-Te3 | 6963.659 | False | Al1-Ge1-Te3 | 6681.355 |
| all | 7 | Bi1-H1-O6-S2 | 6955.316 | False | Ge1-P1-Te3 | 5892.409 |
| all | 8 | P1-Sb1 | 6340.921 | False | P1-Sb1 | 5747.696 |
| all | 9 | Ge1-P1-Te3 | 6134.21 | False | In1-Se1-Si1 | 5519.4 |
| all | 10 | Bi1-F1-Te1 | 6081.034 | False | Ge1-In1-Te3 | 5407.565 |
| no_kp | 1 | Sb1 | 8978.231 | False | Sb1 | 7845.492 |
| no_kp | 2 | Pb1-Se1 | 8302.989 | False | Pb1-Se1 | 7684.928 |
| no_kp | 3 | Al1-Ge1-Te3 | 6963.659 | False | Bi1-H1-O6-S2 | 6835.721 |
| no_kp | 4 | Bi1-H1-O6-S2 | 6955.316 | False | Al1-Ge1-Te3 | 6681.355 |
| no_kp | 5 | P1-Sb1 | 6340.921 | False | Ge1-P1-Te3 | 5892.409 |
| no_kp | 6 | Ge1-P1-Te3 | 6134.21 | False | P1-Sb1 | 5747.696 |
| no_kp | 7 | Bi1-F1-Te1 | 6081.034 | False | In1-Se1-Si1 | 5519.4 |
| no_kp | 8 | Ga1-In1-Te2 | 5957.647 | False | Ge1-In1-Te3 | 5407.565 |
| no_kp | 9 | Cl1-N1-Ti1 | 5879.887 | False | Al1-In1-Se3 | 5344.047 |
| no_kp | 10 | As2-Si1 | 5866.603 | False | Ge1-Pb1-S1-Se1 | 5339.586 |
| no_kp_barrier | 1 | Sb1 | 8978.231 | False | Sb1 | 7845.492 |
| no_kp_barrier | 2 | Pb1-Se1 | 8302.989 | False | Pb1-Se1 | 7684.928 |
| no_kp_barrier | 3 | Al1-Ge1-Te3 | 6963.659 | False | Bi1-H1-O6-S2 | 6835.721 |
| no_kp_barrier | 4 | Bi1-H1-O6-S2 | 6955.316 | False | Al1-Ge1-Te3 | 6681.355 |
| no_kp_barrier | 5 | P1-Sb1 | 6340.921 | False | Ge1-P1-Te3 | 5892.409 |
| no_kp_barrier | 6 | Ge1-P1-Te3 | 6134.21 | False | P1-Sb1 | 5747.696 |
| no_kp_barrier | 7 | Bi1-F1-Te1 | 6081.034 | False | In1-Se1-Si1 | 5519.4 |
| no_kp_barrier | 8 | Ga1-In1-Te2 | 5957.647 | False | Ge1-In1-Te3 | 5407.565 |
| no_kp_barrier | 9 | Cl1-N1-Ti1 | 5879.887 | False | Al1-In1-Se3 | 5344.047 |
| no_kp_barrier | 10 | As2-Si1 | 5866.603 | False | Cl1-N1-Ti1 | 5321.876 |
| strict | 1 | Sb1 | 8978.231 | False | Sb1 | 7845.492 |
| strict | 2 | Pb1-Se1 | 8302.989 | False | Pb1-Se1 | 7684.928 |
| strict | 3 | Al1-Ge1-Te3 | 6963.659 | False | Al1-Ge1-Te3 | 6681.355 |
| strict | 4 | P1-Sb1 | 6340.921 | False | Ge1-P1-Te3 | 5892.409 |
| strict | 5 | Ge1-P1-Te3 | 6134.21 | False | P1-Sb1 | 5747.696 |
| strict | 6 | Bi1-F1-Te1 | 6081.034 | False | In1-Se1-Si1 | 5519.4 |
| strict | 7 | Ga1-In1-Te2 | 5957.647 | False | Ge1-In1-Te3 | 5407.565 |
| strict | 8 | Cl1-N1-Ti1 | 5879.887 | False | Al1-In1-Se3 | 5344.047 |
| strict | 9 | In1-Se1-Si1 | 5824.843 | False | Cl1-N1-Ti1 | 5321.876 |
| strict | 10 | Ge1-Se1 | 5794.169 | True | Bi1-F1-Te1 | 5313.432 |

## Top-tier spread vs model discrepancy (s09, r1.3.2)

Top 30 by posterior mean I_ON (feasible rule, 754 materials): ln range 0.730, SD 0.171, largest adjacent gap 0.232; top 10 ln range 0.622. SD of ln I_ON over the 731 materials with P(meets spec) >= 0.5: 0.393.

| basis | sigma_delta | adjacent_gaps_below |
|---|---|---|
| s08 bootstrap 90% CI, low | 0.161 | 28 |
| net of all parameter spread (lower bound) | 0.21 | 28 |
| net of code-to-code mass spread (primary) | 0.224 | 28 |
| s08 total (Klinkert residual) | 0.235 | 29 |
| s08 bootstrap 90% CI, high | 0.307 | 29 |

## Verification tags (latest run of each stage)

| stage | completed | PASS | WARN | FAIL |
|---|---|---|---|---|
| s00_reproduce_and_check | True | 7 | 0 | 0 |
| s01_feasibility_rank_stability | True | 1 | 4 | 0 |
| s03_sigma_sweep | True | 5 | 0 | 0 |
| s04_transport_scattering | True | 3 | 5 | 0 |
| s05_sobol_revised | True | 3 | 1 | 0 |
| s06_validation_ablation | True | 5 | 6 | 0 |
| s07_valley_degeneracy | True | 1 | 3 | 0 |
| s08_fullband_benchmark | True | 5 | 4 | 0 |
| s09_model_form | True | 10 | 13 | 0 |
| s12_band_edge_reliability | True | 3 | 2 | 0 |
| s14_publication_figures | True | 10 | 0 | 0 |

Every [WARN] and [FAIL]:

- s01 [WARN] 21 of 754 materials CANNOT reach I_OFF = 100 nA/um at central values (ambipolar leakage); the submitted ranking still scored them by I_ON
- s01 [WARN] 3 of the submitted central top 10 do NOT meet the off-current spec: ['As1-Ir1-Te3', 'Pt1-Te2', 'I1-Pt1']
- s01 [WARN] feasible rule: ranks 10 and 11 are a NEAR-TIE (separation 0.34% vs median per-material sigma 10.57%); top-10 retention partly measures this tie, report top-20 retention or the dominance probabilities alongside it
- s01 [WARN] feasible-rule shortlists contain no extrapolated material (Mahalanobis or bounding box)
- s04 [WARN] robust SD exceeds plain SD: the ln A distribution is bimodal, the MAD is not a good scale estimate here; the plain SD is used as primary
- s04 [WARN] sigma_A = (0.5, 0.5): tau falls to 0.730 (drop 0.066) in the diffusive limit; the invariance claim does NOT hold once scattering is material-specific
- s04 [WARN] sigma_A = (1, 1): tau falls to 0.643 (drop 0.152) in the diffusive limit; the invariance claim does NOT hold once scattering is material-specific
- s04 [WARN] sigma_A = (1.25, 1.25): tau falls to 0.612 (drop 0.183) in the diffusive limit; the invariance claim does NOT hold once scattering is material-specific
- s04 [WARN] sigma_A = (1.9, 1.9): tau falls to 0.561 (drop 0.234) in the diffusive limit; the invariance claim does NOT hold once scattering is material-specific
- s05 [WARN] 9 'feasible'-indicator rows rest on fewer than 10 materials (n = [2, 5]), with ST confidence up to 0.12: do not report them; in the saturated regime the feasibility indicator is almost constant
- s06 [WARN] WSe2_DFT_p_7nm: reference SS = 53 mV/dec is below the 300 K thermionic limit 59.5 mV/dec. The source attributes such values to source-to-drain tunneling in sub-10 nm channels; the top-of-barrier model has no tunneling, so the row is excluded from the SS comparison (I_ON is still compared)
- s06 [WARN] WSe2_DFT_p_9nm: reference SS = 41 mV/dec is below the 300 K thermionic limit 59.5 mV/dec. The source attributes such values to source-to-drain tunneling in sub-10 nm channels; the top-of-barrier model has no tunneling, so the row is excluded from the SS comparison (I_ON is still compared)
- s06 [WARN] MoS2_DFT_10nm, MoS2_DFT_8nm, MoS2_DFT_6nm: metal-contact (Schottky-barrier) devices; the model assumes doped, ideal source/drain, so contact resistance is outside the model and inflates model/published
- s06 [WARN] MoS2_EMA_6nm: reference current includes phonon scattering (dissipative); a ballistic upper-bound model should exceed it, so it tests the bound, not the value
- s06 [WARN] MoS2_EMA_8nm: reference current includes phonon scattering (dissipative); a ballistic upper-bound model should exceed it, so it tests the bound, not the value
- s06 [WARN] DFT-NEGF MoS2 (Ni 2016) offset: model/published = 3.5x submitted, 9.4x with the matching DG geometry. These references are Ti-contact Schottky-barrier FETs, the model has ideal doped contacts; state the offset as a known bias of an ideal-contact upper bound, not as agreement
- s07 [WARN] 70 materials have g_eff > 6 (a band count, not a valley count); capped at 6, and capped at 4 as a sensitivity
- s07 [WARN] primary valley model vs g_v = 2: top-10 overlap 5/10, tau 0.889; a constant g_v = 2 is not neutral for the shortlist
- s07 [WARN] primary top 10 vs fallback fixed at 1 / 2 / 3: overlap 9 / 8 / 7 of 10; 2 of the primary top 10 use the electron fallback
- s08 [WARN] material-specific model error (0.23) vs between-material spread of the reference I_ON (0.19): the model error is LARGER than the differences it is asked to rank
- s08 [WARN] range restriction: every Klinkert reference lies between 3.2 and 5.4 mA/um (SG); these are pre-selected top performers, so tau here is attenuated and sigma_delta is estimated on a narrow, favourable subset
- s08 [WARN] corner n-SG: model ordering vs Klinkert, tau = 0.39, p = 0.18 (n = 9); NOT distinguishable from no ordering at n = 9
- s08 [WARN] corner p-SG: model ordering vs Klinkert, tau = 0.28, p = 0.36 (n = 9); NOT distinguishable from no ordering at n = 9
- s09 [WARN] g_v = 2 (all, as submitted): top-10 overlap 5/10, tau 0.893, material-specific SD of ln I_ON 0.093
- s09 [WARN] g_v = 1 (all): top-10 overlap 4/10, tau 0.914, material-specific SD of ln I_ON 0.083
- s09 [WARN] g_v = 4 (all): top-10 overlap 5/10, tau 0.889, material-specific SD of ln I_ON 0.136
- s09 [WARN] eps_ch static (ionic included): top-10 overlap 7/10, tau 0.815, material-specific SD of ln I_ON 0.472
- s09 [WARN] sigma_delta = 0.100: tau 0.718 (drop 0.071 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.161: tau 0.656 (drop 0.134 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.200: tau 0.617 (drop 0.173 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.210: tau 0.607 (drop 0.182 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.224: tau 0.594 (drop 0.196 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.235: tau 0.583 (drop 0.206 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.300: tau 0.527 (drop 0.262 from the parameter-only value 0.789)
- s09 [WARN] sigma_delta = 0.307: tau 0.522 (drop 0.268 from the parameter-only value 0.789)
- s09 [WARN] top tier: 28 of 29 adjacent top-30 gaps are smaller than the net model discrepancy 0.224; the exception(s): rank 1 Br1-Tl1 -> rank 2 Sb1 (gap 0.232). Only these steps exceed sigma_delta; the order within each block between them is not resolved
- s12 [WARN] 3 of the central top 10 have a conduction mass too light for their gap (E_P > 40 eV): Br1-Tl1 (rank 1, m_c 0.0165, E_P 186 eV); Ga1-Te1 (rank 5, m_c 0.0086, E_P 172 eV, barrier); Bi1-O4-P1 (rank 6, m_c 0.0405, E_P 79 eV, barrier)
- s12 [WARN] rank-stability statistics without the 3 kp-flagged materials: top-10 retention 76.2 -> 66.9%, resolved(0.95) 29.9 -> 22.3%, tau 0.789 -> 0.789: the full-set statistics are carried partly by leaders whose masses fail the test
