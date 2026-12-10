# Publication Figure QA & Integrity Record (`oct_fig1` – `oct_fig5`)

## Backend & Four-Gate Automated QA Summary
- **Exclusive Plotting Backend**: Python (`matplotlib`, `plot_oct2026_figures.py`), `180.0 mm` (`7.087 in`) double-column width, `600 dpi` lossless `.png`/`.tiff` + editable-text `.pdf`/`.svg` (`pdf.fonttype = 42`, `svg.fonttype = 'none'`).
- **Gate 1 — Static Preflight (`validate_figure.py --strict`)**: `21 pass, 0 warn, 0 fail | READY FOR VISUAL QA`.
- **Gate 2 — Render-Time Panel Alignment (`require_matplotlib_panel_alignment`, `1.5 pt` strict tolerance)**: `5/5 PASS` (`0.00 pt` shared-edge & width/height deviation across all `2 × 2` panel grids; dedicated horizontal colorbars excluded via `exclude_axes`).
- **Gate 3 — PDF Glyph-Size Floor (`audit_pdf_text.py --min-pt 5`)**: `5/5 PASS` (`minimum found: 5.8–6.1 pt >= 5.0 pt`).
- **Gate 4 — Rendered Vector/Text Collision Audit (`audit_figure_collisions.py --strict`)**: `5/5 PASS` (**`0 fail, 0 warn`** across all five exported PDFs).

## Five-Point Contracts & Panel Provenance
1. **`oct_fig1_crystal_growth_animations_atlas` (`image plate + quant`)**:
   - **Claim**: Native MOOSE `2026-10` crystal-growth models driven by zero-tuning MD transport & Jeffery shear parameters reproduce `92.9%` space-filling competitive single-crystal ribbons (`a`), `3.09×` single-seed faceted `C8-BTBT` uptake with radial `PS-192k` expulsion (`b`), 3D Jeffery shear alignment (`c`), and 1-layer lateral `PS` arrest (`d`).
   - **Source data**: `profiles/anim1_ribbon_500x500_final.npz`, `profiles/anim2_single_seed_snapshots.npz`, `profiles/anim4_jeffery_shear_final.npz`, `oct2026_summary.json`.
2. **`oct_fig2_ternary_z_ps_bottom_c8_top_separation` (`quantitative grid`)**:
   - **Claim**: Injecting Stage-2 MD interfacial wetting ($w_{\mathrm{sym}} = +1.9715\ k_BT$) and Stage-1 Zimm diffusivity ratio ($D_{\mathrm{PS}}/D_{\mathrm{C8}} = 0.03219$) into the 1D moving-boundary `TernaryZ` solver reverses neutral-wall kinetic top-skinning and drives `PS-192k` to the bottom `Z = 0` `SiO₂` substrate (`<Z>/H = 0.093`) while enriching `C8-BTBT` at the top air surface (`<Z>/H = 0.797`).
   - **Source data**: `profiles/ternary_z_all_cases.npz` (`t = 0.45 s, 1.825 s, 2.20 s` snapshots and full `89`-step `<Z>/H(t)` trajectories).
3. **`oct_fig3_two_layer_ladder_pom_and_bottom_ps` (`image plate + quant`)**:
   - **Claim**: Without vertical phase separation, 1-layer lateral `PS` walls choke ribbon growth (`0.0%` coverage, `a–b`), whereas Two-Layer MD `PS`-bottom / `C8`-top partitioning (`100.0%` `PS` in `3.40 nm` bottom `SiO₂` layer, `d`) unlocks edge-to-edge horizontal `(001)` `C8-BTBT` ribbons (`86.7%` whole-box / `88.4%` coated-zone coverage, `c`).
   - **Source data**: `profiles/two_layer_all_cases.npz` (`tl_B_PS3_one_layer` vs `tl_B2_PS3_MD_twolayer`).
4. **`oct_fig4_crossed_polarizer_four_panel_pom` (`image plate + quant`)**:
   - **Claim**: Four-panel polarized-light and bilayer thickness verification of `tl_B2_PS3_MD_twolayer` (`40 °C, 300 μm/s`), demonstrating complementary birefringence extinction inversion between `POM 0°/90°` (`a`) and `POM 45°/135°` (`b`, $S_2 = 0.47$) atop the stratified `10.57 nm` top `(001)` `C8-BTBT` layer (`c`) and `3.40 nm` bottom `SiO₂`-side `PS` layer (`d`).
   - **Source data**: `profiles/two_layer_all_cases.npz` (`tl_B2_PS3_MD_twolayer`).
5. **`oct_fig5_speed_front_lag_and_competitive_selection` (`asymmetric mixed-modality figure`)**:
   - **Claim**: At `U = 300 μm/s`, crystal tips track behind the moving drying gate at a steady `~80–90 μm` lag (`a`) and coarsen via Van der Drift competitive elimination (`b`), whereas `U = 1,000 μm/s` outruns crystal tips (`230` embryos, polycrystalline breakup, `c`) and `7 mg/mL` high-`PS` viscosity overload arrests growth (`3.6%` coverage, `d`).
   - **Source data**: `profiles/two_layer_all_cases.npz` and `oct2026_summary.json`.

## Image-Integrity Record
- All spatial maps (`280 × 120 μm`, `500 × 500 μm`, `64 × 64 μm`, `100 × 30 μm`) are direct uncropped cell-centered native MOOSE finite-volume outputs (`interpolation='nearest'` on POM intensity maps $I = \sin^2(2(\theta - P))$, calibrated linear colormaps `gray` `[0, 1]`, `viridis` `[0, 16 nm]`, `Purples` `[0, 7–10 nm]`, `magma` `[0, 0.28]`, with calibrated physical scale bars on every spatial panel).
