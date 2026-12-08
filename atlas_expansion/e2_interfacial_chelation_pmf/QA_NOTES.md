# Stage E2 QA Notes — 351-Window Cross-Symmetry Coordination, Chelation & Interfacial PMFs

## 1. Statistical Mechanics & MBAR Gate Audit (`e2_summary.json`)
- **Overall Gate Verdict**: `all_gates_passed = true` (`351` explicit-solvent GPU umbrella simulations across `6` reaction-coordinate tracks × `n = 3` Packmol replicas; `8,089.7 s` cumulative CUDA walltime on `RTX 4090`).
- **MBAR Overlap & Uncertainty Gates**:
  - `min_adjacent_overlap` across all 6 tracks: `0.1115 – 0.1716` (`> 0.10` gate passed on every track via stiff transition-state crest windows up to `9,000 – 14,000 kJ/mol/nm²`).
  - `mean_adjacent_overlap`: `0.1546 – 0.2232` (`> 0.15` gate passed).
  - `median_pmf_sd_kJ_mol`: `0.295 – 0.626 kJ/mol` (`<= 1.20 kJ/mol` gate passed).
- **Key Physical Findings & Upscaled Parameters**:
  - **Family B (`CsPbBr₃` in 100% `DMSO`, `55 °C`)**: `Pb²⁺···O(DMSO)` inner-sphere minimum at `r_min = 0.236 nm` (`W_min = -1.53 kT`) with single-ligand exit barrier `ΔG‡ = 19.55 kJ/mol` (`E_single/R = 2,350.9 K` vs `16.86 kJ/mol` in `MAPbI₃/4:1 DMF:DMSO`), yielding 3-site octahedral solvate dissociation `E_adduct/R = 7,052.7 K` (`> 6,084.9 K` for `MAPbI₃`, explaining the `125 °C` vs `100 °C` hot-casting threshold); `Pb²⁺···Br⁻` contact pairing peaks at `r_min = 0.303 nm` (`ΔG‡ = 15.44 kJ/mol`).
  - **Family C (`ZnO` Sol-Gel in `2-ME + MEA`, `55 °C`)**: `Zn²⁺···N(MEA)` chelation displays a deep inner-sphere well (`r_min = 0.180 nm`, `W_min = -13.52 kT`, `ΔG‡ = 39.44 kJ/mol`), yielding bidentate `N,O`-chelate ring-opening activation scale `E_adduct/R = 7,115.5 K` (`59.2 kJ/mol`, matching experimental `Zn(OAc)₂–MEA` sol-gel condensation kinetics); hydrophilic `≡Si–OH` `SiO₂` gives neutral solvated approach (`W_ads,min = +0.16 kT` at `ξ = 1.33 nm`, `ov_min = 0.139`).
  - **Family A (`TIPS-Pentacene` in `Toluene`, `45 °C`)**: Mild meniscus affinity (`W_meniscus,min = -0.22 kT` at `ξ = 1.47 nm`, `ov_min = 0.134`) combined with steric `TIPS` exclusion from hydrophilic `≡Si–OH` `SiO₂` (`W_ads,min = +0.80 kT`, `ov_min = 0.172`) yields zero-tuning wetting contrast `w_top = +0.917 kT` and `w_sub,OH = +2.493 kT`.

## 2. Publication Figure Audit (`figures/md_e2_cross_symmetry_pmfs.{svg,pdf,png,tiff}`)
- `validate_figure.py plot_e2_figures.py --strict`: **21 pass, 0 warn, 0 fail** (`READY FOR VISUAL QA`).
- `require_matplotlib_panel_alignment`: **PASS** (`<= 1.5 pt` tolerance).
- `audit_pdf_text.py --min-pt 5`: **PASS** (`minimum found: 5.9 pt`, `0` below minimum).
- `audit_figure_collisions.py`: **PASS** (`0 fail, 0 warn`, `85` visible text boxes, `97` stroke paths).
- **Final-Size Visual Inspection (`md_e2_cross_symmetry_pmfs.png`)**: Verified clean separation of all curves and `±SD` bands from legends across panels `a–d`, cross-family barrier comparison bar chart from zero baseline, and consistent Okabe–Ito color encoding.
