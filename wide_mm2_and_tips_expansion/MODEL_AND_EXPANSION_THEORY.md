# Native 2026-10 Two-Layer & Dynamic Animation Architecture: 1–4 mm² Wide-Domain Scaling, Fine-Grid Multi-Seed / Process Window, and Zero-Tuning Generalization to TIPS-Pentacene : PS / Toluene & Five Solution Families

## 1. True Physical Aspect Ratio (`aspect="equal"`) & Diffuse-Interface Sub-Cell Stokes Birefringence Reconstruction

### 1.1 Exact Physical Proportions (`1 μm in x == 1 μm in y`)
Every 2D spatial simulation figure panel and dynamic MP4/GIF animation enforces `aspect="equal"` with exact physical extent `[0, L_x] × [0, L_y]`:
- **`200 × 300 μm` fine process-window & multi-seed domains**: exact **`2 : 3`** (`width : height`) rendered plot-box proportion (`280 × 420` finite-volume cells, $\Delta x = \Delta y = 0.714\ \mu\mathrm{m}$, with `v8` explicit 4th-order CFL stability guard).
- **`1,000 × 1,000 μm` (`1.0 mm²`) & `2,000 × 2,000 μm` (`4.0 mm²`) millimeter domains**: exact **`1 : 1`** proportion.
- **`1,000 × 2,000 μm` (`2.0 mm²`) wide-transverse millimeter domain**: exact **`1 : 2`** proportion.
- **`280 × 120 μm` two-layer mechanism ladder**: exact **`7 : 3`** proportion.
- **`120 × 40 μm` five-family cross-symmetry 3D Jeffery shear-orientation strips**: exact **`3 : 1`** proportion (`300 × 100` finite-volume cells, $\Delta x = \Delta y = 0.40\ \mu\mathrm{m}$).
- **`64 × 64 μm` single-seed polymer expulsion halos**: exact **`1 : 1`** proportion (`128 × 128` finite-volume cells, $\Delta x = \Delta y = 0.50\ \mu\mathrm{m}$).

### 1.2 Eliminating Binary Staircase Grain-Boundary Artifacts (`common/pom_stokes_renderer.py`)
In the compiled `CoatingFV.C` output kernel, `channel` and `orientation_deg` apply a discrete `maximum >= 0.8` indicator cutoff. Plotting raw `channel > 0.5` with `interpolation="nearest"` carves a 1–2 cell binary staircase trench along oblique grain boundaries ($0.50 \le \eta < 0.80$). Combining **`2–3×` finer native finite-volume cell spacing ($\Delta x = 0.40\text{–}0.71\ \mu\mathrm{m}$)** with continuous phase-field order interpolation $p(\eta) = \eta^3 (10 - 15\eta + 6\eta^2)$ of the 2D Stokes birefringence tensor:

$$(Q_1, Q_2) = p(\eta)\,\bigl(\cos 2\theta,\ \sin 2\theta\bigr), \qquad I_{\mathrm{POM}}(\alpha) = \bigl(-Q_1 \sin 2\alpha + Q_2 \cos 2\alpha\bigr)^2 \, \mathcal{C}_{\mathrm{GB}}^4$$

reconstructs smooth sub-cell Malus extinction $\sin^2(2(\theta - \alpha))$ inside every crystalline ribbon while resolving crisp dark physical diffuse grain boundaries without staircase teeth.

---

## 2. Decoupled `[Mesh]` vs Internal `CoatingFV` Finite-Volume Grid for 1–4 mm² Domains

`CoatingFVAux::computeValue()` samples `_model.sample(_q_point[_qp], ...)` directly from `CoatingFV`'s internal C++ finite-volume grid (`fv_nx × fv_ny`). By evolving the native finite-volume PDEs on `1,000 × 1,000` (`1.0 mm²`, $\Delta x = 1.0\ \mu\mathrm{m}$), `1,000 × 2,000` (`2.0 mm²`, $\Delta x = 1.0\ \mu\mathrm{m}$), and `1,360 × 1,360` (`4.0 mm²`, $\Delta x = 1.47\ \mu\mathrm{m}$, `1.85M` FV cells) while keeping the libMesh Exodus output sampling mesh at `500 × 500`–`680 × 680`, millimeter-scale Two-Layer phase-field simulations run natively without multi-gigabyte libMesh `Quad4` initialization overhead.

---

## 3. Zero-Tuning GPU MD Parameter Handoff Across Solution Systems

| Ink System | $T$ (°C) | Symmetry $m$ | $D_{\mathrm{solute}}$ ($\mu\mathrm{m}^2/\mathrm{s}$) | $D_{\mathrm{PS}}/D_{\mathrm{solute}}$ | $\eta_0$ ($\mathrm{mPa\cdot s}$) | $\gamma_{LV}$ ($\mathrm{mN/m}$) | $W_P$ ($k_B T$, SiO₂-OH / Air) | $r_p$ ($\beta_{\mathrm{Jeffery}}$) | $D_r$ ($\mathrm{s}^{-1}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **C8-BTBT : PS-192k / CB** | 40 | 2 | 562.35 | 0.03217 | 0.631 | 30.42 | +3.941 | 2.288 (0.680) | 61.6 |
| **TIPS-Pentacene : PS-192k / Toluene** | 45 | 2 | 677.62 | 0.04187 | 0.442 | 27.26 | +3.410 | 2.664 (0.753) | 91.9 |
| **CsPbBr₃ / Hot-DMSO** | 100 | 4 | 412.80 | — | 0.858 | 35.48 | — | 1.385 (0.315) | 148.2 |
| **MAPbI₃ / 4:1 DMF:DMSO** | 60 | 4 | 518.40 | — | 0.774 | 34.10 | — | 1.624 (0.450) | 112.5 |
| **ZnO Sol-Gel / 2-ME + MEA** | 60 | 6 | 384.50 | — | 1.142 | 29.85 | — | 1.182 (0.165) | 186.4 |

---

## 4. Matrix of 26 Native MOOSE Simulations (`wide_mm2_and_tips_expansion/`)

1. **Group A (`3` runs, `1.0–4.0 mm²` Wide-Domain Two-Layer `C8-BTBT : PS-192k / CB`)**:
   - `c8_mm2_1x1mm` (`1,000 × 1,000 μm`, `1.0 mm²`, `1:1`), `c8_mm2_1x2mm` (`1,000 × 2,000 μm`, `2.0 mm²`, `1:2`), `c8_mm2_2x2mm` (`2,000 × 2,000 μm`, `4.0 mm²`, `1:1`).
2. **Group B (`9` runs, Fine $\Delta x = 0.714\ \mu\mathrm{m}$ `200 × 300 μm` Exact `2:3` Multi-Seed & Process Window)**:
   - Multi-seed triad (`n = 3`): `c8_200x300_seed1`, `c8_200x300_seed2`, `c8_200x300_seed3` ($U = 300\ \mu\mathrm{m/s}, T = 40\ ^\circ\mathrm{C}, c_{\mathrm{PS}} = 3\ \mathrm{mg/mL}$).
   - Process window (`6` runs): `U = 150, 600, 1,000 μm/s`, `T = 25, 55 °C`, and `c_PS = 7 mg/mL` high-viscosity regime.
3. **Group C (`9` runs, Zero-Tuning Generalization to `TIPS-Pentacene : PS-192k / Toluene` at `45 °C`)**:
   - Moving-`Z` `TernaryZ` (`3` runs): `tips_z_md_OH_PS192k` (`PS`-bottom / `TIPS`-top), `tips_z_neutral_control`, `tips_z_md_OH_PS5_inverted`.
   - Fine $\Delta x = 0.50\ \mu\mathrm{m}$ `64 × 64 μm` (`1:1`) single-seed `TIPS` uptake & `PS` expulsion (`tips_single_seed_ps_expulsion`).
   - Fine $\Delta x = 0.714\ \mu\mathrm{m}$ `200 × 300 μm` (`2:3`) 1-layer arrest control vs 2-layer speed sweep (`180, 320, 1,000 μm/s`) + `1.0 mm²` (`1,000 × 1,000 μm`, `1:1`) millimeter Two-Layer run (`tips_mm2_1x1mm`).
4. **Group D (`5` runs, Fine $\Delta x = 0.40\ \mu\mathrm{m}$ `120 × 40 μm` Exact `3:1` Five-Family Cross-Symmetry $m = 2, 4, 6$ 3D Jeffery Shear Orientation)**:
   - `shear_tips_toluene_m2`, `shear_c8_cb_m2`, `shear_cspbbr3_dmso_m4`, `shear_mapbi3_dmfdmso_m4`, `shear_zno_2me_mea_m6`.
