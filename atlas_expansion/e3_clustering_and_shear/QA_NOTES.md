# Stage E3 QA Notes — Cross-Symmetry Concentrated Self-Assembly & Profile-Unbiased Couette Shear (`m = 2, 4, 6`)

## 1. Scientific & Numerical Gate Audit (`e3_summary.json`)
- **Overall Gate Verdict**: `all_gates_passed = true` (`5,663.3 s` cumulative CUDA walltime on `RTX 4090`).
- **Concentrated Precursor Self-Assembly (`E3A`, `3` families × `n = 3` independent `4.0 ns` replicas)**:
  - **`TIPS-Pentacene` in `Toluene` (`45 °C`, `m = 2`)**: Full mass-weighted 3D hydrodynamic gyration aspect ratio `r_p = 2.66 ± 0.01` (`β_Jeffery = +0.7530`, `τ₂ = 265.7 ± 38.2 ps`, Perrin `D_r(75 nm) = 91.9 s⁻¹`), with principal inertia axis collinear with the `1.72 nm` `6,13-bis-TIPS` axis (`|e₀ · u_Si| = 0.9996`) and brickwork core–core RDF peak `g(1.05 nm) = 3.90`.
  - **`CsPbBr₃` in `DMSO` (`55 °C`, `m = 4`)**: Octahedral coordination `CN = 6.053 ± 0.015`, near-isotropic polyhedral aspect ratio `r_p = 1.165 ± 0.013` (`β_Jeffery = +0.1515`), `g_PbBr` peak `36.5`.
  - **`Zn(OAc)₂ + MEA` in `2-ME` (`55 °C`, `m = 6`)**: Hexacoordinated chelate `CN = 5.978 ± 0.010`, near-isotropic `r_p = 1.128 ± 0.004` (`β_Jeffery = +0.1200`), syn–syn acetate-bridged `Zn···Zn` peak `g_ZnZn(0.55 nm) = 1.32` (`4.2%` bridged oligomer fraction).
- **Profile-Unbiased Transverse `(y, z)` BAOAB + Polar Grooved `SiO₂` Couette Shear (`E3B`, `γ̇` up to `20 ns⁻¹`)**:
  - Linear interior Couette velocity profiles across all three ink families: `R² = 0.9810` (`TIPS/Toluene`), `0.9823` (`CsPbBr₃/DMSO`), and `0.9561` (`ZnO/2-ME`), all passing `R² > 0.93`.
  - Cross-symmetry orientational response at `20 ns⁻¹`: `TIPS-Pentacene` reaches `S₂x = +0.0970 ± 0.0628` across `n = 3` independent Couette replicas (`48` molecules total), matching the exact analytical 2D brickwork monomer Jeffery integral `(a − b)/(a + b) = +0.0982` (`1.2%` discrepancy), whereas `CsPbBr₃` (`S₄x = +0.0157 ± 0.0217`) and `ZnO` Sol-Gel (`S₆x = +0.0088 ± 0.0139`) exhibit zero hydrodynamic alignment.

## 2. Publication Figure Audit (`figures/md_e3_cross_symmetry_shear.{svg,pdf,png,tiff}`)
- `validate_figure.py plot_e3_figures.py --strict`: **21 pass, 0 warn, 0 fail** (`READY FOR VISUAL QA`).
- `require_matplotlib_panel_alignment`: **PASS** (`<= 1.5 pt` tolerance).
- `audit_pdf_text.py --min-pt 5`: **PASS** (`minimum found: 5.9 pt`, `0` below minimum).
- `audit_figure_collisions.py`: **PASS** (`0 fail, 0 warn`, `80` visible text boxes, `159` stroke paths).
- **Final-Size Visual Inspection (`md_e3_cross_symmetry_shear.png`)**: Verified clean `g(r)` lower-bound clipping above `0.02`, clear 5-system `β_Jeffery` split in Panel `b`, linear normalized Couette velocity overlay in Panel `c`, and 4-family orientational hierarchy in Panel `d`.
