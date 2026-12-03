# Stage P4 Zero-Tuning Halide Perovskite Continuum Closure & Grand Unification (`MOOSE v19`)

## 1. Zero-Tuning Parameter Injection (`Stages P1–P3 -> UniversalShearingUO`)

Without modifying any source code or binary in `/home/bm/opt/moose-coating` (`v19` SHA-256 `0f619939578a...`), atomistic observables at $T_{\mathrm{ref}} = 328.15\,\mathrm{K}$ ($55\,^\circ\mathrm{C}$) map directly into the 5-component arbitrary-$m$-fold Chebyshev phase-field solver (`symmetry_fold = 4`):

| Continuum Parameter | Physical Meaning | Atomistic Source (`Stages P1–P3`) |
| :--- | :--- | :--- |
| `dH_vap_over_R_K` | Cosolvent enthalpy of vaporization $\Delta H_{\mathrm{vap}}/R$ | Stage P1A (`NPT` + gas-phase energy) |
| `D_solute_ref_um2_s` | Solvated iodoplumbate diffusivity $D_{\mathrm{Pb}}^{\mathrm{cal}}(55\,^\circ\mathrm{C})$ | Stage P1C (Yeh–Hummer + $\eta$-calibrated) |
| `E_adduct_over_R_K` | Adduct desolvation barrier $\Delta G_{\mathrm{desolv}}^\ddagger / R$ | Stage P2A (`Pb²⁺···O_solv` radial PMF) |
| `adduct_init_frac` | Fraction of $\mathrm{Pb^{2+}}$ bound in `DMSO` solvate adduct | Stage P2A (`K_inner` spherical partition integral) |
| `precursor_aspect_r` | Iodoplumbate precursor aspect ratio $r_p^{\mathrm{MD}}$ | Stage P3A (`[Pb_s I_k O_m]` gyration tensor) |
| `precursor_Dr_ref_s` | Mesoscopic precursor rotational diffusivity $D_r$ | Stage P3A (`P2(t)` + Perrin $R^{-3}$ scaling) |
| `capillary_stick_slip` | De-wetting stick–slip amplitude on `≡Si–OCH₃` | Stage P1B (`LJPME` $\gamma_{\mathrm{LV}}$) + Stage P2B (`SiO₂` PMF) |

---

## 2. Intrinsic 4-Fold Single-Crystal Order Metric

For a 4-fold crystal (`m = 4`), `order_S4x` ($\langle \cos 4\theta \rangle$) measures alignment strictly along the laboratory $x/[100]$ axis, whereas a true single crystal nucleated inside a geometric necking funnel at an arbitrary azimuth $\theta_0$ has uniform $\theta(\mathbf{x}) \equiv \theta_0$. We therefore also evaluate the rotation-invariant 4-fold domain coherence:

$$|S_{4,\mathrm{dom}}| = \left|\frac{1}{|\Omega_{\mathrm{cryst}}|} \int_{\eta \ge 0.5} e^{i 4\theta(\mathbf{x})}\,d\mathbf{x}\right| \in [0, 1],$$

which equals $1.0$ for a defect-free single crystal and decays as $\sim N_{\mathrm{grains}}^{-1/2}$ in a random mosaic.
