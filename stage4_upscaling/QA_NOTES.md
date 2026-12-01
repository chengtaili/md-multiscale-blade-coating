# Stage 4 Figure & Data QA Notes (`md_stage4_zero_tuning_closure`)

## 1. Five-Point Figure Contract
- **Core Claim**: Injecting first-principles atomistic MD outputs (`Stages 1–3`) into the sealed continuum solvers (`coating_stratified_z_v17` and `coating_universal_v19`) with **zero fitted parameters** quantitatively reproduces vertical bilayer self-stratification on `O₂`-plasma `≡Si–OH` (`10.30 nm` top `C8-BTBT` crystal / `92.6%` pure bottom `PS-192k` layer), predicts complete stratification collapse for oligomeric `PS-5` (`24.5%` bottom `PS` purity, `0.00 nm` top crystal) and degraded order/coverage on methylated `≡Si–OCH₃`, and resolves the experimental non-monotonic blade-speed single-crystal window peaking at $U = 200{-}250\,\mathrm{\mu m/s}$ ($S_{2x} = 0.881$).
- **Archetype**: `asymmetric mixed-modality figure` (`2 × 2` aligned layout combining 1D depth profiles, ablation bar chart, 2D speed-window trend curve, and calibrated `200 × 100 μm` POM birefringence micrograph).
- **Backend**: Exclusive Python (`matplotlib`) track.
- **Panel Roles**:
  - **a** (*Vertical Self-Stratification*): `v17` depth profiles $\phi_{\mathrm{PS}}(z)$ comparing zero-tuning `PS-192k (≡Si–OH)`, Stage 2 continuum prior, `PS-192k (≡Si–OCH₃)` control, and oligomeric `PS-5 (≡Si–OH)`.
  - **b** (*Molecular-Weight & Substrate Ablation*): Bottom `PS` purity and crystallized `C8-BTBT` fraction across the four `v17` physical regimes.
  - **c** (*Hero — Zero-Tuning 2D Blade-Speed Window*): Wide-domain (`200 × 100 μm`) `v19` uniaxial orientation order $S_{2x}(U)$ and crystal coverage across $U \in \{100, 200, 250, 300, 500\}\,\mathrm{\mu m/s}$, recovering the non-monotonic single-crystal optimum at $U = 200{-}250\,\mathrm{\mu m/s}$.
  - **d** (*Simulated Crossed-Polarizer POM Micrograph*): Zero-tuning `v19` diagonal POM intensity map at $U = 300\,\mathrm{\mu m/s}$ (`inferno` perceptually uniform colormap, calibrated `30 μm` scale bar).
- **Image Integrity & Provenance (Panel d)**:
  - Raw source: `runs/v19_md_OH_U300/result.e` (`f_pom_diag` element field on `400 × 200` mesh covering `200 × 100 μm`), archived in `profiles/stage4_v19_maps_U300.npz`.
  - Crop: None (full `200 × 100 μm` physical simulation domain).
  - Contrast/pseudo-color: Linear mapping `[0, P99.5]` with perceptually uniform `inferno` colormap; calibrated `30 μm` scale bar drawn in physical data coordinates `[158, 188] μm`.
- **Data Integrity**: All `5` `v17` and `11` `v19` MOOSE continuum runs included in full; mass conservation error $< 10^{-12}$ across every case; sealed `/home/bm/opt/moose-coating` SHA-256 hashes and `/home/bm/opt/moose-coating-github` git status verified clean before and after execution.
