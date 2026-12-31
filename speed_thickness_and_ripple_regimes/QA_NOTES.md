# Publication Figure QA & Provenance Notes (`speed_thickness_and_ripple_regimes`)

## 1. Five-Point Figure Contract Summary

- **Exclusive Plotting Backend**: `python` (`matplotlib`, 180-mm double-column width `7.087 in`, 600 DPI raster `.png`/`.tiff` + editable-text `.svg`/`.pdf` with `svg.fonttype = 'none'` and `pdf.fonttype = 42`).
- **Source Data Integrity**: All `34 / 34` native-MOOSE C++ production simulations (`28` full `200 × 300 μm` Exact `2:3` two-layer + capillary flow + 3D Jeffery + viscoelastic meniscus runs across `U = 60` to `5,000 μm/s`, plus `6` `360 × 4.8 μm`, $\Delta x = 0.40\ \mu\mathrm{m}$ 4th-order free-surface `blade_reservoir` Landau–Levich runs) are included without row exclusion or subsampling. Traceable CSV tables are exported in `source_data/all_28_speed_regime_runs_metrics.csv` and `source_data/all_6_landau_levich_reservoir_runs.csv`.
- **Automated Four-Gate Verification**:
  1. `validate_figure.py --strict plot_speed_thickness_ripple_figures.py`: **`21 pass, 0 warn, 0 fail` (`READY FOR VISUAL QA`)**.
  2. `require_matplotlib_panel_alignment(..., tolerance_pt=1.5, strict=True)`: **`PASS`** across all four multi-panel figures (`.alignment.json` and `.alignment.svg` preserved in `figures/`).
  3. `audit_pdf_text.py --min-pt 5`: **`PASS`** across all four exported PDFs (`minimum found: 5.8 pt`, `below minimum: 0`).
  4. `audit_figure_collisions.py --strict`: **`0 fail, 0 warn` (`PASS`)** across all four exported PDFs (`.collision-audit.json` preserved in `figures/`).

---

## 2. Figure-by-Figure Claim & Panel-by-Panel Audit

### `speed_fig1_michels_v_curve_thickness_and_landau_levich_hydrodynamics` (`Quantitative Grid`, `2 × 2`)
- **Core Claim**: Both MD-parameterized semiconductor:PS blends obey the unified V-shaped Evaporative ($U^{-1}$) $\to$ Transition Minimum ($U^*$) $\to$ Landau–Levich ($\mathrm{Ca}^{2/3}$) film-thickness law of Michels et al. (*Nat. Mater.* 2021, *20*, 68–75, `DOI: 10.1038/s41563-020-0760-2`), with Toluene's lower viscosity shifting $U^*$ upward from `1,034 μm/s` (`C8-BTBT / CB`) to `1,220 μm/s` (`TIPS-Pentacene / Toluene`) and verified independently by 4th-order free-surface blade-reservoir hydrodynamics.
- **Panel Audit**:
  - `a`: Log–log dry bilayer thickness $h_{\mathrm{dry}}(U)$ (`60–5,000 μm/s`, `10` speeds per ink) vs analytical V-curves and $U^{-1}$ / $U^{2/3}$ asymptotes (`PASS`).
  - `b`: Top semiconductor crystal vs buried bottom-`PS` dielectric thickness partitioning across `60–5,000 μm/s` (`PASS`).
  - `c`: Direct 4th-order PETSc/MUMPS free-surface `blade_reservoir` pullout $h_{\mathrm{wet}}/g$ vs $\mathrm{Ca}$ (`U = 8, 15, 25 mm/s`, $g = 50\ \mu\mathrm{m}$, $\Delta x = 0.40\ \mu\mathrm{m}$) verifying $0.67\,\mathrm{Ca}^{2/3}$ (`PASS`).
  - `d`: Crystal grain density (`10³ mm⁻²`) across `60–5,000 μm/s` showing the `6–11×` homogeneous nucleation surge across $U^*$ (`PASS`).

### `speed_fig2_c8_and_tips_morphology_transition_across_speeds_2to3` (`Image Plate`, `2 × 4` Exact `2:3`)
- **Core Claim**: Increasing coating velocity across $U^*$ drives a universal morphological transition from millimeter-aligned single-crystal ribbons (`U = 100` and `300/320 μm/s`, Michels Scenario I–II) through stretched transition domains (`U = 1,000 μm/s`, Scenario III) to isotropically impinged Voronoi polycrystalline domains (`U = 3,500 μm/s`, Scenario IV).
- **Image Integrity**: Pure-Malus crossed-polarizer Stokes transmittance (`0°/90°`, linear `[0, 1]` grayscale without local selective contrast manipulation), exact physical `2:3` aspect ratio (`200 × 300 μm`, `aspect='equal'`), calibrated `50 μm` scale bar on every panel (`a–h`, `PASS`).

### `speed_fig3_coating_speed_effect_on_viscoelastic_ripples_2to3` (`Image Plate`, `2 × 4` Exact `2:3`)
- **Core Claim**: Periodic viscoelastic meniscus thickness ripples are strongest in the slow thick-film evaporative window (`U = 60–320 μm/s`, $\lambda_{\mathrm{ripple}}$ compressing from `14.5 μm` at `60 μm/s` to `8.7–9.7 μm` at `240–320 μm/s`) and self-attenuate near $U^*$ (`1,000 μm/s`, `RMS = 0.01 nm`) as intrinsic meniscus shear-thinning lowers $\Theta_{\mathrm{CY}}$.
- **Image Integrity**: Global 1D longitudinal Gaussian macro-trend normalization $d_{\mathrm{top}}(x, y) / d_{\mathrm{macro}}(x)$ ($\sigma_x = 18\ \mu\mathrm{m}$, uniform `[0.72, 1.28]` `viridis` colormap across all 8 panels `a–h`, exact `2:3` `200 × 300 μm`, calibrated `50 μm` scale bars, `PASS`).

### `speed_fig4_speed_ripple_phase_diagram_and_stage_oscillation_window` (`Quantitative Grid`, `2 × 2`)
- **Core Claim**: Periodic `80 Hz` longitudinal stage oscillation (`14 μm` for `C8-BTBT`, `16 μm` for `TIPS-Pentacene`) breaks the steady-state speed dilemma by shear-thinning and unpinning the meniscus contact line inside the `100–600 μm/s` evaporative aligned-ribbon window, eliminating `99.37–99.98%` (`C8-BTBT`, `100–300 μm/s`) and `99.51–99.87%` (`TIPS-Pentacene`, `100–320 μm/s`) of periodic ripple PSD without increasing grain nucleation density.
- **Panel Audit**: `a` (Peak ripple PSD vs $U$), `b` (Intrinsic vs `80 Hz` Carreau–Yasuda factor $\Theta_{\mathrm{CY}}$ vs $U$), `c` (Grain count vs ripple RMS Pareto trajectory), `d` (Slow thick-film `U = 100 μm/s` detrended longitudinal ripple waveforms across interior steady zone `55–142 μm`) — all `PASS` (`0 fail, 0 warn`).
