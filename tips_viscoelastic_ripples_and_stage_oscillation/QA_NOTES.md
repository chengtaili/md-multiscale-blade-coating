# Publication Figure QA & Provenance Notes (`tips_viscoelastic_ripples_and_stage_oscillation`)

## 1. Five-Point Figure Contract & Backend Exclusivity
- **Selected Plotting Backend**: Exclusive Python (`matplotlib`) track across all plotting scripts, alignment measurements, `.svg` / `.pdf` / `.png` / `.tiff` (600-dpi LZW lossless) exports, and visual QA inspections.
- **Physical Aspect Ratio Enforcement**:
  - `200 × 300 μm` domain (`280 × 420` ultra-fine FV grid, $\Delta x = 0.7143\ \mu\mathrm{m}$, and `200 × 300` fine FV grid, $\Delta x = 1.00\ \mu\mathrm{m}$): rendered strictly with `aspect="equal"` (`extent=[0, 200, 0, 300]`, exact `2:3` portrait physical aspect ratio) and calibrated `50 μm` scale bars.
  - `4.0 mm²` (`2,000 × 2,000 μm` domain, `640 × 640` FV grid, $\Delta x = 3.125\ \mu\mathrm{m}$): rendered strictly with `aspect="equal"` (`extent=[0, 2000, 0, 2000]`, exact `1:1` square physical aspect ratio) and calibrated `500 μm` scale bars.
- **Anti-Aliased Pure-Malus Optical & Scalar Rendering**: All crossed-polarizer POM images (`0°/90°` and `45°/135°`) use pure crystallographic Malus orientation birefringence with continuous diffuse-interface Stokes vector averaging (`common/pom_stokes_renderer.py`: $I = p(\eta)\sin^2(2(\theta - \alpha))$), yielding uniform, ripple-free optical domain contrast across 2D brickwork `TIPS-Pentacene` single-crystal ribbons, while nanometric viscoelastic meniscus ripples are resolved directly in the top `(001)` `TIPS-Pentacene` and bottom `SiO₂`-adsorbed `PS` layer thickness maps.

## 2. Four-Gate Automated & Visual QA Results

| Figure | Source Preflight (`validate_figure.py --strict`) | Render-Time Panel Alignment (`1.5 pt` strict) | PDF Glyph Floor (`audit_pdf_text.py --min-pt 5`) | Rendered PDF Collision Audit (`audit_figure_collisions.py --strict`) | Final-Size Visual Audit |
| --- | --- | --- | --- | --- | --- |
| `tips_osc_fig1_mechanism_controls_and_c8_cross_system` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `tips_osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `tips_osc_fig3_stage_oscillation_phase_diagram_and_ps4p5_smoothing` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `tips_osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |

## 3. Statistics Legend Minimum (`tips_osc_fig1d`)
- **`n` definition**: `n = 3` paired independent stochastic Classical Nucleation Theory (CNT) & noisy-Jeffery precursor random seeds (`2026102301`, `2026102302`, `2026102303`) evaluated on identical `280 × 420` ($\Delta x = 0.7143\ \mu\mathrm{m}$, `200 × 300 μm` `2:3`) domains for `TIPS-Pentacene : PS-192k / Toluene` (`45 °C, U = 320 μm/s`, `A_osc = 0` vs `16 μm / 80 Hz`) compared side-by-side against `C8-BTBT : PS-192k / Chlorobenzene` (`40 °C, U = 300 μm/s`, `A_osc = 0` vs `14 μm / 80 Hz`).
- **Center statistic**: Arithmetic mean across `n = 3` seeds.
- **Spread / interval**: One sample standard deviation (`mean ± SD`, `ddof = 1`).
- **Paired effect (`TIPS-Pentacene : PS-192k / Toluene` @ `45 °C, U = 320 μm/s`)**: Spatial FFT peak ripple power spectral density (PSD) drops from `0.809 ± 0.069 nm²` (steady, `λ = 8.452 μm`) to `0.0265 ± 0.0111 nm²` (`16 μm / 80 Hz` stage oscillation), yielding a paired spectral suppression of **`96.66 ± 1.52%`** (matching `C8-BTBT : PS / CB` `97.25 ± 1.91%`); top `(001)` `TIPS-Pentacene` ripple RMS drops from `0.3015 ± 0.0057 nm` to `0.1669 ± 0.0270 nm` (grain-boundary background floor), buried bottom `PS` (`3.34 nm`) ripple RMS drops from `0.0533 ± 0.0019 nm` to `0.0130 ± 0.0023 nm` (`75.6%` reduction), and coated-zone 2D brickwork single-crystal ribbon coverage remains preserved (`88.88 ± 0.60%` steady vs `88.50 ± 0.47%` oscillating). Across `4.0 mm²` (`2,000 × 2,000 μm`, `640 × 640`, `1:1`), `30 μm / 80 Hz` stage oscillation suppresses peak ripple PSD by **`98.33%`** (`7.3719 → 0.1234 nm²`, ripple RMS `0.4808 → 0.0730 nm`, `-84.8%`) while maintaining `99.99%` (`100%`) continuous `2-mm` brickwork ribbon coverage (`S2 = 0.74–0.80`, bottom `PS = 3.365 nm`).
- **Source-data file**: `source_data/all_17_tips_runs_quantitative_metrics.csv`, `tips_viscoelastic_osc_summary.json`, and `../viscoelastic_ripples_and_stage_oscillation/viscoelastic_osc_summary.json` (zero excluded observations or seeds).

## 4. Image-Integrity & Provenance Minimum (`tips_osc_fig2`, `tips_osc_fig3`, `tips_osc_fig4`)
- **Raw simulation outputs**: Native MOOSE C++ Exodus II (`result.e`) and postprocessor tables (`result.csv`) produced by `moose_viscoelastic_osc_app/coating-opt` under `runs/`.
- **Processed arrays**: `profiles/tips_osc_200x300_maps_and_spectra.npz` and `profiles/tips_osc_4mm2_maps_and_spectra.npz`.
- **Crop**: None; full simulated physical domains (`[0, 200] × [0, 300] μm` and `[0, 2000] × [0, 2000] μm`) are displayed.
- **Brightness / contrast / pseudo-color**: Identical linear physical scales across paired steady and oscillating rows (`[0, 1]` grayscale for crossed-polarizer POM transmission, `[0, 16.0] nm` perceptually uniform `viridis` for top `(001)` `TIPS-Pentacene` thickness, and `[0, 7.0] nm` `Purples` for bottom `SiO₂`-adsorbed `PS` layer thickness).
- **Scale calibration**: Physical axes in `μm` with `aspect="equal"` plus explicit calibrated `50 μm` (`200 × 300 μm` panels) and `500 μm` (`2,000 × 2,000 μm` panels) scale bars.
- **Stitching**: None; every `200 × 300 μm` and `2,000 × 2,000 μm` (`4.0 mm²`) panel is a single monolithic native MOOSE C++ PDE domain.
