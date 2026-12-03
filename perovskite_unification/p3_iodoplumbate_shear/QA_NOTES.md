# Stage P3 Quality Assurance & Figure Audit Notes

## 1. Statistical & Physical Gate Audit (`p3_summary.json`)
- **Total GPU Execution Walltime**: `1,505.7 s` on `NVIDIA GeForce RTX 4090`, **`all_gates_passed = True`**.
- **Concentrated Iodoplumbate Self-Assembly (`P3A`, `0.38 M` / `236 mg/mL`, `3 × 5.0 ns` replicas)**:
  - Octahedral coordination number $\langle \mathrm{CN}_{\mathrm{tot}} \rangle = 6.55 \pm 0.02$; solvent-separated ion-pair halo peak $g_{\mathrm{PbI}}(0.65\,\mathrm{nm}) = 2.56 \pm 0.03$ (matching Stage P2 `PyMBAR` SSIP well $-1.01\,k_B T$).
  - Coordination-polyhedron gyration aspect ratio $r_p^{\mathrm{MD}} = 1.15 \pm 0.00 \implies \beta_{\mathrm{Jeffery}}^{\mathrm{MD}} = 0.139$ (vs $r_p = 2.29, \beta_{\mathrm{Jeffery}} = 0.680$ for organic `C8-BTBT`), rotational correlation time $\tau_2 = 18.0\,\mathrm{ps}$.
- **Profile-Unbiased Grooved-Wall Couette Shear NEMD (`P3B`, `H = 3.32 nm`, transverse `(y, z)` BAOAB + co-moving polar grooved `SiO₂` walls)**:
  - Linear laminar Couette velocity profile verified up to imposed $\dot{\gamma} = 20\,\mathrm{ns^{-1}}$ (measured bulk interior $\dot{\gamma} = 16.5\,\mathrm{ns^{-1}}$, $R^2 = 0.9549$).
  - Across $\dot{\gamma} \in \{0, 3, 9, 20\}\,\mathrm{ns^{-1}}$, both 2-fold nematic alignment ($S_{2x} = -0.013 \pm 0.020$, $\Delta S_{2x} = -0.010$) and 4-fold Chebyshev bond order ($S_{4x} = +0.004 \pm 0.020$) remain zero within thermal noise, contrasting starkly with rod/plate `C8-BTBT` ($\Delta S_{2x} = +0.403$).

## 2. Four-Gate Publication Figure Audit (`md_p3_iodoplumbate_and_shear`)
1. `validate_figure.py --strict plot_p3_figures.py`: **`21 pass, 0 warn, 0 fail` (`READY FOR VISUAL QA`)**.
2. `require_matplotlib_panel_alignment(tolerance_pt=1.5)`: **`PASS`** across panels `a–d`.
3. `audit_pdf_text.py --min-pt 5`: **`PASS`** (`minimum found: 5.9 pt`, `0` below minimum).
4. `audit_figure_collisions.py`: **`PASS`** (`0 fail, 0 warn` after expanding Panel `d` lower y-limit to `-0.28` for error-bar clearance).
5. **Visual Inspection**: Confirmed crisp 600-DPI rendering, clear Couette velocity fan in Panel `c`, and stark organic-vs-perovskite alignment bifurcation in Panel `d`.
