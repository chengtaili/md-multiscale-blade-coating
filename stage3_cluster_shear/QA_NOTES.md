# Stage 3 Figure & Data QA Notes (`md_stage3_clusters_and_shear`)

## 1. Five-Point Figure Contract
- **Core Claim**: Supersaturated explicit-solvent `C8-BTBT` trajectories ($c \approx 131\,\mathrm{mg/mL}$ in chlorobenzene at $40\,^\circ\mathrm{C}$, `n = 3` independent `6.0 ns` replicas) resolve reversible herringbone pre-nucleation oligomerization (`19.2 ± 2.1%` mass in $s \ge 2$ dimers/trimers/tetramers with chalcogen $\mathrm{S\cdots S}$ contact at $0.39\,\mathrm{nm}$ and core–core enrichment at $0.55{-}0.71\,\mathrm{nm}$), quantifying the Jeffery shape parameter ($r_p = 2.29 \pm 0.07$, $\beta_{\mathrm{Jeffery}} = 0.680$), Perrin crossover radius ($R_{\mathrm{Pe=1}} = 55.8\,\mathrm{nm}$), and explicit-wall Couette shear axial alignment ($\Delta S_x = +0.40$).
- **Archetype**: `quantitative grid` (`2 × 2` aligned layout with Panel d as non-equilibrium shear-alignment hero panel).
- **Backend**: Exclusive Python (`matplotlib`) track.
- **Panel Roles**:
  - **a** (*Herringbone & Chalcogen Packing*): BTBT aromatic core–core $g(r)$ and intermolecular $\mathrm{S\cdots S}$ $g(r)$ (`mean ± SD`, `n = 3` replicas), showing the $0.39\,\mathrm{nm}$ chalcogen peak and $0.55{-}0.71\,\mathrm{nm}$ herringbone first shell.
  - **b** (*Pre-Nucleation Population & Shape*): Mass-weighted cluster aggregation distribution $w(s)$ (`mean ± SD`, `n = 3`) and gyration-tensor Jeffery aspect ratio ($r_p = 2.29 \pm 0.07$, $\beta_{\mathrm{Jeffery}} = 0.680$, $R_{\mathrm{Pe=1}} = 55.8\,\mathrm{nm}$).
  - **c** (*Laminar Couette Flow Verification*): Explicit-wall chlorobenzene velocity profiles $v_x(z)$ across imposed wall shear rates $\dot{\gamma}_{\mathrm{wall}} \in \{0, 3, 9, 20\}\,\mathrm{ns^{-1}}$ alongside measured interior fluid shear rates.
  - **d** (*Hero — Shear-Induced Axial Alignment*): Steady-state in-plane nematic alignment order $S_x = \langle\cos 2\theta\rangle \pm \mathrm{SEM}$ across `5`-block non-equilibrium trajectories (`1.2 ns` per shear rate).
- **Data Integrity**: Zero frames, replicas, or shear-rate points excluded; `r_nm` display range `[0.28, 1.92] nm` excludes empty steric core `r < 0.28 nm` where $g(r) \equiv 0$ identically.
- **Automated & Visual QA**:
  - `validate_figure.py --strict`: `21/21 PASS` (`0 warn, 0 fail`).
  - `require_matplotlib_panel_alignment`: `PASS` (`tolerance_pt = 1.5 pt`).
  - `audit_pdf_text.py --min-pt 5`: `PASS` (`minimum glyph 6.1 pt >= 5.0 pt`).
  - `audit_figure_collisions.py`: `PASS` (`0 fail, 0 warn`) + human visual inspection verified distinct legend entries in Panel c and strictly monotonic x-axis spacing in Panel d.
