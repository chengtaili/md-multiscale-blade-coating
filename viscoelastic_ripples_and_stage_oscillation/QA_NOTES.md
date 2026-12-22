# Publication Figure QA & Provenance Notes (`viscoelastic_ripples_and_stage_oscillation`)

## 1. Five-Point Figure Contract & Backend Exclusivity
- **Selected Plotting Backend**: Exclusive Python (`matplotlib`) track across all plotting scripts, alignment measurements, `.svg` / `.pdf` / `.png` / `.tiff` (600-dpi LZW lossless) exports, and visual QA inspections.
- **Physical Aspect Ratio Enforcement**:
  - `200 × 300 μm` domain (`280 × 420` ultra-fine FV grid, $\Delta x = 0.7143\ \mu\mathrm{m}$, and `200 × 300` fine FV grid, $\Delta x = 1.00\ \mu\mathrm{m}$): rendered strictly with `aspect="equal"` (`extent=[0, 200, 0, 300]`, exact `2:3` portrait physical aspect ratio) and calibrated `50 μm` scale bars.
  - `4.0 mm²` (`2,000 × 2,000 μm` domain, `640 × 640` FV grid, $\Delta x = 3.125\ \mu\mathrm{m}$): rendered strictly with `aspect="equal"` (`extent=[0, 2000, 0, 2000]`, exact `1:1` square physical aspect ratio) and calibrated `500 μm` scale bars.
- **Anti-Aliased Pure-Malus Optical & Scalar Rendering**: All crossed-polarizer POM images (`0°/90°` and `45°/135°`) use pure crystallographic Malus orientation birefringence with continuous diffuse-interface Stokes vector averaging (`common/pom_stokes_renderer.py`: $I = p(\eta)\sin^2(2(\theta - \alpha))$), yielding uniform, ripple-free optical domain contrast consistent with experimental POM and `Expansion Figure 2a, b`, while nanometric viscoelastic meniscus ripples are resolved directly in the top `(001)` `C8-BTBT` and bottom `SiO₂`-adsorbed `PS` layer thickness maps.

## 2. Four-Gate Automated & Visual QA Results

| Figure | Source Preflight (`validate_figure.py --strict`) | Render-Time Panel Alignment (`1.5 pt` strict) | PDF Glyph Floor (`audit_pdf_text.py --min-pt 5`) | Rendered PDF Collision Audit (`audit_figure_collisions.py --strict`) | Final-Size Visual Audit |
| --- | --- | --- | --- | --- | --- |
| `osc_fig1_viscoelastic_stickslip_mechanism_and_controls` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `osc_fig3_stage_oscillation_phase_diagram_and_u150_rescue` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |
| `osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas` | `21 pass, 0 warn, 0 fail` | `PASS` (`<= 1.5 pt`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) | `PASS` |

## 3. Statistics Legend Minimum (`osc_fig1d`)
- **`n` definition**: `n = 3` paired independent stochastic Classical Nucleation Theory (CNT) & noisy-Jeffery precursor random seeds (`2026102301`, `2026102302`, `2026102303`) evaluated on identical `280 × 420` ($\Delta x = 0.7143\ \mu\mathrm{m}$, `200 × 300 μm` `2:3`) domains under steady (`A_osc = 0`) vs oscillating (`A_osc = 14 μm, f_osc = 80 Hz`) stage translation.
- **Center statistic**: Arithmetic mean across `n = 3` seeds.
- **Spread / interval**: One sample standard deviation (`mean ± SD`, `ddof = 1`).
- **Paired effect**: Spatial FFT peak ripple power spectral density (PSD) drops from `0.455 ± 0.045 nm²` (steady) to `0.012 ± 0.007 nm²` (oscillating), yielding a paired spectral suppression of `97.25 ± 1.91%`; top `(001)` `C8-BTBT` ripple RMS drops from `0.179 ± 0.015 nm` to `0.111 ± 0.012 nm` (grain-boundary background floor), bottom `PS` ripple RMS drops from `0.0378 ± 0.0026 nm` to `0.0071 ± 0.0004 nm` (`81.2%` reduction), and coated-zone space-filling crystalline ribbon coverage remains preserved (`91.85 ± 0.61%` steady vs `92.54 ± 1.08%` oscillating).
- **Source-data file**: `source_data/all_17_runs_quantitative_metrics.csv` and `viscoelastic_osc_summary.json` (zero excluded observations or seeds).

## 4. Image-Integrity & Provenance Minimum (`osc_fig2`, `osc_fig3`, `osc_fig4`)
- **Raw simulation outputs**: Native MOOSE C++ Exodus II (`result.e`) and postprocessor tables (`result.csv`) produced by `moose_viscoelastic_osc_app/coating-opt` under `runs/`.
- **Processed arrays**: `profiles/osc_200x300_maps_and_spectra.npz` and `profiles/osc_4mm2_maps_and_spectra.npz`.
- **Crop**: None; full simulated physical domains (`[0, 200] × [0, 300] μm` and `[0, 2000] × [0, 2000] μm`) are displayed.
- **Brightness / contrast / pseudo-color**: Identical linear physical scales across paired steady and oscillating rows (`[0, 1]` grayscale for crossed-polarizer POM transmission, `[0, 16.0] nm` perceptually uniform `viridis` for top `C8-BTBT` thickness, and `[0, 7.0] nm` `Purples` for bottom `SiO₂`-adsorbed `PS` layer thickness).
- **Scale calibration**: Physical axes in `μm` with `aspect="equal"` plus explicit calibrated `50 μm` (`200 × 300 μm` panels) and `500 μm` (`2,000 × 2,000 μm` panels) scale bars.
- **Stitching**: None; every `200 × 300 μm` and `2,000 × 2,000 μm` (`4.0 mm²`) panel is a single monolithic native MOOSE C++ PDE domain.
