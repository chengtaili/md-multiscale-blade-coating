# Publication Figure & True-Aspect Spatial QA Notes (`wide_mm2_and_tips_expansion`)

## 1. Five-Point Figure Contract
- **Core scientific conclusion**: Zero-tuning GPU MD parameters transferred into the native `2026-10` Two-Layer (`PS`-bottom / organic-semiconductor-top) and `TernaryZ` continuum solver robustly scale across `1.0–4.0 mm²` millimeter domains (`99.9–100.0%` space-filling ribbons), reproduce across independent random nucleation seeds (`91.6 ± 1.5%`, `n = 3` on exact `2:3` `200 × 300 μm` fine meshes), and generalize without tuning to `TIPS-Pentacene : PS-192k / Toluene` (`87.4%` at `320 μm/s`, `98.0%` on `1.0 mm²` vs `0.0%` 1-layer arrest) and across five crystal-symmetry families ($m = 2, 4, 6$).
- **Archetypes**: `image plate + quant` (`wide_fig1`–`wide_fig5`), exclusive Python (`matplotlib`) backend.
- **Physical aspect ratio (`aspect="equal"`)**: Every 2D `(x, y)` panel renders `1 μm` in `x` equal to `1 μm` in `y` (`200 × 300 μm` -> `2:3`; `1,000 × 1,000` & `2,000 × 2,000 μm` -> `1:1`; `1,000 × 2,000 μm` -> `1:2`; `120 × 40 μm` -> `3:1`; `64 × 64 μm` -> `1:1`).
- **Diffuse-interface anti-aliasing (`common/pom_stokes_renderer.py`)**: Continuous phase-field order interpolation $p(\eta) = \eta^3(10-15\eta+6\eta^2)$ of the 2D Stokes birefringence tensor $(Q_1, Q_2) = p(\eta)(\cos 2\theta, \sin 2\theta)$ eliminates discrete `maximum >= 0.8` staircase teeth while preserving physical Malus extinction and crisp diffuse grain boundaries.

## 2. Statistics & Image-Integrity Record
- **Multi-seed uncertainty (`wide_fig3` Panels e, f)**: `n = 3` independent random nucleation seeds (`2026102301`, `2026102302`, `2026102303`) on identical `280 × 420` (`Δx = Δy = 0.714 μm`) `200 × 300 μm` (`2:3`) meshes at `U = 300 μm/s, T = 40 °C, c_PS = 3 mg/mL`; error bars represent `mean ± 1 SD`. Single-condition process-window sweeps (`U = 150, 600, 1,000 μm/s`, `T = 25, 55 °C`, `PS = 7 mg/mL`) report exact full-domain deterministic realizations (`SD = 0` shown cleanly).
- **Data exclusions**: None (`0` rows, cells, or runs excluded).
- **Scale calibration**: Every 2D spatial panel carries an in-axes calibrated physical scale bar (`15 μm`, `25 μm`, `50 μm`, `250 μm`, or `500 μm`).

## 3. Four-Gate Automated & Visual QA Summary
| Figure | `validate_figure.py --strict` | `audit_panel_alignment.py` (`1.5 pt`) | `audit_pdf_text.py` (`≥ 5 pt`) | `audit_figure_collisions.py --strict` | Final-size Visual Inspection |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `wide_fig1_c8_millimeter_1_to_4_mm2_atlas` | `21/21 PASS` | `PASS` | `PASS (min 5.9 pt)` | `PASS (0 fail, 0 warn)` | `PASS (1:1 & 1:2 exact)` |
| `wide_fig2_c8_fine_200x300_2to3_four_panel_pom` | `21/21 PASS` | `PASS` | `PASS (min 5.9 pt)` | `PASS (0 fail, 0 warn)` | `PASS (2:3 exact, zero锯齿)` |
| `wide_fig3_c8_multiseed_and_process_window` | `21/21 PASS` | `PASS` | `PASS (min 5.8 pt)` | `PASS (0 fail, 0 warn)` | `PASS (2:3 exact + error bars)` |
| `wide_fig4_tips_pentacene_ps_toluene_twolayer_and_z` | `21/21 PASS` | `PASS` | `PASS (min 5.8 pt)` | `PASS (0 fail, 0 warn)` | `PASS (2:3 & 1:1 exact)` |
| `wide_fig5_five_family_cross_symmetry_shear_and_seed` | `21/21 PASS` | `PASS` | `PASS (min 5.9 pt)` | `PASS (0 fail, 0 warn)` | `PASS (3:1 & 1:1 exact)` |
