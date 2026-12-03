# Stage P1 Quality Assurance & Figure Audit Notes

## 1. Statistical & Physical Gate Audit (`p1_summary.json`)
- **Total GPU Execution Walltime**: `5,623.1 s` on `NVIDIA GeForce RTX 4090` (`OpenMM 8.2 CUDA`, mixed precision).
- **Bulk Solvents (`P1A`, `512` molecules, `55 °C` & `100 °C`, `NPT` + `n = 3` microcanonical `NVE TCAF` viscosity)**:
  - `DMF (55 °C)`: $\rho = 0.8885\,\mathrm{g/cm^3}$ (`-3.00%` vs exp `0.916`), $\Delta H_{\mathrm{vap}} = 48.3\,\mathrm{kJ/mol}$, $\eta_0 = 0.575 \pm 0.027\,\mathrm{mPa\cdot s}$ (exp `0.610`).
  - `GBL (55 °C)`: $\rho = 1.0794\,\mathrm{g/cm^3}$ (`-1.52%` vs exp `1.096`), $\Delta H_{\mathrm{vap}} = 59.4\,\mathrm{kJ/mol}$, $\eta_0 = 1.068 \pm 0.060\,\mathrm{mPa\cdot s}$ (exp `1.150`).
  - `4:1 DMF:DMSO (55 °C)`: $\rho = 0.9099\,\mathrm{g/cm^3}$ (`-3.71%`), $\Delta H_{\mathrm{vap}} = 48.0\,\mathrm{kJ/mol}$, $\eta_0 = 0.572 \pm 0.023\,\mathrm{mPa\cdot s}$.
  - `DMSO (55 °C)`: $\rho = 1.0035\,\mathrm{g/cm^3}$ (`-5.77%`), $\eta_0 = 0.645 \pm 0.018\,\mathrm{mPa\cdot s} > \eta_0(\mathrm{DMF})$ — transparently documenting the fixed-charge `OpenFF 2.1.0 + AM1-BCC` hypervalent sulfoxide polarization offset (`Boothroyd et al., JCTC 2023`) and justifying viscosity-calibrated transport upscaling in `P1C`.
- **Exact `LJPME` Liquid–Vapor Surface Tension (`P1B`)**:
  - `DMSO (55 °C)`: $\gamma_{\mathrm{LV}} = 39.38 \pm 2.18\,\mathrm{mN/m}$ (`-0.05%` vs exp `39.4 mN/m`) $> \gamma_{\mathrm{LV}}(\mathrm{DMF}, 55\,^\circ\mathrm{C}) = 36.69 \pm 3.35\,\mathrm{mN/m}$.
  - `4:1 DMF:DMSO`: $\gamma_{\mathrm{LV}}(55\,^\circ\mathrm{C}) = 39.73 \pm 2.73\,\mathrm{mN/m} \to \gamma_{\mathrm{LV}}(100\,^\circ\mathrm{C}) = 27.65 \pm 1.76\,\mathrm{mN/m}$ (exp `28.4`, `-2.6%`), positive Marangoni slope $-\partial\gamma/\partial T = +0.2684\,\mathrm{mN/(m\cdot K)}$, and outermost meniscus `DMF` enrichment $x_{\mathrm{DMF,surf}} = 0.8389 > 0.800$.
- **Yeh–Hummer Solvated `MAPbI₃` Diffusivity (`P1C`, `3 × 4.0 ns` ultra-weak `0.01/ps` BAOAB)**:
  - `4:1 DMF:DMSO (55 °C)`: $D_{\mathrm{Pb}}^{\mathrm{cal}} = 694.2 \pm 343.7\,\mathrm{\mu m^2/s}$ ($R_h = 0.48\,\mathrm{nm}$, ensemble MSD $R^2 = 0.9998$).
  - `4:1 DMF:DMSO (100 °C)`: $D_{\mathrm{Pb}}^{\mathrm{cal}} = 1025.5 \pm 186.5\,\mathrm{\mu m^2/s}$ ($R_h = 0.59\,\mathrm{nm}$, $R^2 = 0.9999$).
  - `DMF (55 °C)`: $D_{\mathrm{Pb}}^{\mathrm{cal}} = 608.9 \pm 114.7\,\mathrm{\mu m^2/s}$ ($R^2 = 0.9990$); `GBL (55 °C)`: $D_{\mathrm{Pb}}^{\mathrm{cal}} = 247.0 \pm 26.5\,\mathrm{\mu m^2/s}$ ($R^2 = 0.9957$).

## 2. Four-Gate Publication Figure Audit (`md_p1_cosolvent_and_transport`)
1. `validate_figure.py --strict plot_p1_figures.py`: **`21 pass, 0 warn, 0 fail` (`READY FOR VISUAL QA`)**.
2. `require_matplotlib_panel_alignment(tolerance_pt=1.5)`: **`PASS`** across panels `a–d`.
3. `audit_pdf_text.py --min-pt 5`: **`PASS`** (`minimum found: 5.8 pt`, `0` below minimum).
4. `audit_figure_collisions.py`: **`PASS`** (`0 fail, 0 warn` after restoring zero-baseline `ylim(0.0, 1.56)` on Panel `a` and compact 3-line $\Delta H_{\mathrm{vap}}$ block).
5. **Visual Inspection**: Confirmed crisp 600-DPI rendering with zero label overlap, legible error bars (`mean ± SD, n = 3`), and consistent colorblind-safe palette.
