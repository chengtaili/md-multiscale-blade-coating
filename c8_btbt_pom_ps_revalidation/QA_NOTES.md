# Publication Figure QA Notes — Zero-Tuning `C8-BTBT : PS-192k` Bilayer (`PS` Bottom / `C8-BTBT` Top) & Crossed-Polarizer POM Verification

## 1. Plotting Track & Journal Export Contract
- **Selected Backend**: Exclusive Python (`matplotlib` 3.x), `180.0 mm` (`7.087 in`) double-column journal width, `600 dpi` raster (`PNG`, `TIFF`) and editable vector (`SVG` with `svg.fonttype = 'none'`, `PDF` with `pdf.fonttype = 42`).
- **Source Data Traceability**: Every quantitative curve, bar, heatmap cell, and 2D optical micrograph is rendered directly from deterministic first-principles outputs (`c8_pom_ps_summary.json` and `profiles/*.npz`), driven **100% zero-tuning** by all-atom GPU MD parameters (`stage1_summary.json`, `stage2_summary.json`, `stage3_summary.json`) coupled through sealed `MOOSE` executables `v16 -> v17 -> v18`.
- **Data-Integrity & Seed-Aggregation Record**: Zero observations, grid points, concentrations, gaps, or seeds were excluded (`38 v16 + 46 v17 + 42 v18 = 126` runs preserved in `c8_pom_ps_summary.json`). At the `40 °C, 300 μm/s` and `40 °C, 250 μm/s` single-crystal window nodes, `n = 3` independent stochastic nucleation seeds (`20261127, 20261201, 20261210`) were simulated; ensemble mean ± 1 SD (`Sx = +0.700 ± 0.084` at `300 μm/s`; `Sx = +0.811 ± 0.025` at `250 μm/s`) is reported on quantitative titles and phase maps, while aligned seed `s3` (`20261210`, `L_max = 174.5 μm`, `4.39×` domain / `18.27×` `[100]`-core extinction) is displayed as the representative `40 °C, 300 μm/s` 2D micrograph in Figures 2 and 3.

## 2. Four-Gate Automated Audit Summary

| Figure Asset | `validate_figure.py --strict` | `audit_panel_alignment.py` (`1.5 pt`) | `audit_pdf_text.py --min-pt 5` | `audit_figure_collisions.py --strict` |
|---|---|---|---|---|
| `c8_fig1_ps_bottom_c8_top_stratification` | `21 pass, 0 warn, 0 fail` | `PASS` (`0 fail, 0 warn`) | `PASS` (`min = 5.9 pt`) | `PASS` (`0 fail, 0 warn`) |
| `c8_fig2_pom_extinction_and_underlayer` | `21 pass, 0 warn, 0 fail` | `PASS` (`0 fail, 0 warn`) | `PASS` (`min = 6.2 pt`) | `PASS` (`0 fail, 0 warn`) |
| `c8_fig3_process_window_pom_regimes` | `21 pass, 0 warn, 0 fail` | `PASS` (`0 fail, 0 warn`) | `PASS` (`min = 6.2 pt`) | `PASS` (`0 fail, 0 warn`) |
| `c8_fig4_ps_blend_and_gap_pom` | `21 pass, 0 warn, 0 fail` | `PASS` (`0 fail, 0 warn`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) |
| `c8_fig5_tu_phase_map_and_ps_continuity` | `21 pass, 0 warn, 0 fail` | `PASS` (`0 fail, 0 warn`) | `PASS` (`min = 5.8 pt`) | `PASS` (`0 fail, 0 warn`) |

## 3. Statistics & Image-Integrity Minimums

### Quantitative Panels (`c8_fig1 a–d`, `c8_fig4 a`, `c8_fig5 a–d`)
- **Replicate unit**: Deterministic 1D/vertical PDE solutions (`v16`, `v17`, `Nz = 16–96`, `< 0.08%` discretization error between `Nz = 32` and `Nz = 64`) and `n = 3` stochastic 2D CNT nucleation seeds (`v18`, `400 × 200` finite-volume cells over `200 × 100 μm`).
- **Center & spread**: Exact PDE steady/dry-state value for 1D runs; arithmetic mean ± 1 sample SD (`ddof = 1`, `n = 3` seeds) for 2D ensemble alignment metrics.
- **Source-data files**: `c8_pom_ps_summary.json`, `profiles/v17_baseline_OH_z_and_traj.npz`, `profiles/v17_abl_*.npz`.

### Simulated Optical / Orientation Image Plates (`c8_fig2 a–d`, `c8_fig3 a–d`, `c8_fig4 b–d`)
- **Raw / processed files**: `profiles/v18_2d_*.npz` extracted directly from `MOOSE v18` Exodus element fields (`f_theta_deg`, `f_pom_0deg`, `f_pom_45deg`, `f_eta`, `f_grain_id`, `f_bottom_PS_nm`).
- **Crop**: None — full `200 × 100 μm` (`400 × 200` mesh) physical simulation domain displayed in every panel.
- **Brightness / contrast / gamma**: Strictly linear (`gamma = 1.0`), shared upper intensity bound `vmax` across all comparable POM panels within each figure so `0°/90°` extinction vs `45°/135°` birefringence is physically comparable without per-panel auto-scaling.
- **Pseudo-color**: Perceptually uniform `inferno` for crossed-polarizer POM intensity (`0` to `vmax`); diverging `coolwarm` (`-35°` to `+35°`, wrapped modulo `180°` under 2-fold nematic symmetry with uncovered `η < 0.5` masked dark `#15171C`) for `[100]` orientation angle `θ`.
- **Scale calibration**: Calibrated `30 μm` physical scale bar (`x = 0.5 μm/cell`, `y = 0.5 μm/cell`) in every 2D micrograph.
