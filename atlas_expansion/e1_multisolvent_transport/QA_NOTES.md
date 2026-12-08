# Stage E1 QA Notes — Expansion Solvents (`Toluene`, `2-ME`, `2-ME + MEA`, Hot `DMSO`), LJPME Meniscus Tension & Cross-Symmetry Transport

## 1. Scientific & Numerical Gate Audit (`e1_summary.json`)
- **Overall Gate Verdict**: `all_gates_passed = true` (`6,886.7 s` cumulative CUDA walltime on `NVIDIA GeForce RTX 4090`).
- **Bulk Liquid Densities & `NVE TCAF` Viscosities (`E1A`, `n = 3` replicas per state)**:
  - `Toluene` (`45 °C` / `80 °C`): $\rho = 0.8287\,\mathrm{g/cm^3}$ (`-1.70%` vs `0.843` exp) / $0.7925\,\mathrm{g/cm^3}$ (`-2.16%` vs `0.810` exp); $\eta_0 = 0.355 \pm 0.019$ / $0.306 \pm 0.016\,\mathrm{mPa\cdot s}$ (`-2.0%` vs `0.312` exp at `80 °C`).
  - `2-Methoxyethanol` (`2-ME`, `55 °C` / `95 °C`): $\rho = 0.9304\,\mathrm{g/cm^3}$ (`-1.02%` vs `0.940` exp) / $0.8825\,\mathrm{g/cm^3}$ (`-2.16%` vs `0.902` exp); $\eta_0 = 0.764 \pm 0.010$ / $0.477 \pm 0.047\,\mathrm{mPa\cdot s}$.
  - `9:1 2-ME : MEA` (`55 °C` / `95 °C`): $\rho = 0.9410\,\mathrm{g/cm^3}$ (`-0.53%` vs `0.946` exp); hydrogen-bonded aminoalcohol chelation raises bulk viscosity to $\eta_0 = 0.825 \pm 0.013 > 0.764\,\mathrm{mPa\cdot s}$ (`+8.0%`) and $\Delta H_{\mathrm{vap}} = 47.93 > 45.65\,\mathrm{kJ/mol}$.
  - Hot-casting `DMSO` (`125 °C`): $\rho = 0.9241\,\mathrm{g/cm^3}$ (`-7.13%`, continuing the documented fixed-charge `S(IV)=O` sulfoxide offset from Stage P1), $\eta_0 = 0.376 \pm 0.025\,\mathrm{mPa\cdot s}$.
- **Exact `LJPME` Liquid–Vapor Surface Tension (`E1B`)**:
  - `Toluene` (`45 °C` $\to$ `80 °C`): $\gamma_{\mathrm{LV}} = 27.26 \pm 1.75 \to 23.27 \pm 2.66\,\mathrm{mN/m}$ ($\partial\gamma/\partial T < 0$, positive thermal Marangoni closure).
  - `2-ME` (`55 °C` $\to$ `95 °C`): $\gamma_{\mathrm{LV}} = 35.11 \pm 3.81 \to 31.61 \pm 4.77\,\mathrm{mN/m}$; `9:1 2-ME:MEA` (`55 °C`): $37.27 \pm 3.26\,\mathrm{mN/m}$.
- **Yeh–Hummer & Stokes–Einstein Calibrated Solute/Polymer Transport (`E1C`, all MSD $R^2 \in [0.9719, 0.9992]$)**:
  - `TIPS-Pentacene` in `Toluene` (`45 °C`): $D^{\mathrm{cal}} = 677.6 \pm 129.0\,\mathrm{\mu m^2/s}$ ($R_h = 0.778\,\mathrm{nm}$, $R^2 = 0.9992$).
  - `PS-5 / PS-10 / PS-20` in `Toluene` (`45 °C`): $D^{\mathrm{cal}} = 839.2, 543.6, 405.6\,\mathrm{\mu m^2/s}$ ($R_{g,20} = 0.886\,\mathrm{nm}$), giving good-solvent Zimm ($\nu = 0.588$) extrapolation $D_{\mathrm{PS\text{-}192k}}^{\mathrm{cal}} = 28.37\,\mathrm{\mu m^2/s}$ (`23.9×` diffusivity asymmetry vs `TIPS-Pentacene`) and $R_g(\mathrm{PS\text{-}192k}) = 12.66\,\mathrm{nm}$.
  - `CsPbBr₃` in `DMSO`: $D_{\mathrm{Pb}}^{\mathrm{cal}} = 469.2 \pm 43.5\,\mathrm{\mu m^2/s}$ (`55 °C`) $\to 1126.0 \pm 342.5\,\mathrm{\mu m^2/s}$ (`125 °C`, `2.40×` hot-casting acceleration).
  - `Zn(OAc)₂ + MEA` in `2-ME`: $D_{\mathrm{Zn}}^{\mathrm{cal}} = 275.8 \pm 54.3\,\mathrm{\mu m^2/s}$ (`55 °C`) $\to 787.1 \pm 390.7\,\mathrm{\mu m^2/s}$ (`95 °C`, `2.85×` thermal acceleration).

## 2. Publication Figure Audit (`figures/md_e1_expansion_solvents_and_transport.{svg,pdf,png,tiff}`)
- `validate_figure.py plot_e1_figures.py --strict`: **21 pass, 0 warn, 0 fail** (`READY FOR VISUAL QA`).
- `require_matplotlib_panel_alignment`: **PASS** (`<= 1.5 pt` tolerance, saved `.alignment.json` and `.alignment.svg`).
- `audit_pdf_text.py --min-pt 5`: **PASS** (`minimum found: 5.8 pt`, `0` below minimum).
- `audit_figure_collisions.py`: **PASS** (`0 fail, 0 warn`, `88` visible text boxes, `108` stroke paths).
- **Final-Size Visual Inspection (`md_e1_expansion_solvents_and_transport.png`)**: Verified clean 2×2 multi-panel hierarchy (`a–d`), zero bar baseline clipping, crisp Okabe–Ito colorblind-safe contrast across aromatic (`Toluene`), alkoxyethanol (`2-ME` / `2-ME+MEA`), and sulfoxide (`DMSO`) inks, and legible uncertainty error bars.
