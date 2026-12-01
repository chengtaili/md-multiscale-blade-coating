# Stage 1 Figure & Data QA Notes (`md_stage1_bulk_and_zimm`)

## 1. Five-Point Figure Contract
- **Core Claim**: Parameter-free explicit-solvent GPU MD (`OpenFF 2.1.0 + AM1-BCC`) accurately reproduces chlorobenzene bulk density ($\le 0.82\%$ error across $30{-}60\,^\circ\mathrm{C}$), vaporization enthalpy ($41.3\,\mathrm{kJ/mol}$), and `LJPME` liquid–vapor surface tension ($29.5 \pm 2.0\,\mathrm{mN/m}$ at $40\,^\circ\mathrm{C}$), establishing rigorous Yeh–Hummer solute transport, two-regime sub-Kuhn-to-Zimm polymer scaling ($D_{\mathrm{PS,192k}} = 19.8 \pm 3.4\,\mathrm{\mu m^2/s}$), and concentrated crowding exponents ($\alpha_B^{\mathrm{MD}} = 6.23, \alpha_{P,\mathrm{seg}}^{\mathrm{MD}} = 5.98$).
- **Panel Roles**:
  - **a** (*Interfacial & Bulk Density Benchmark*): `512`-CB slab density profiles $\rho(z)$ at $40\,^\circ\mathrm{C}$ and $60\,^\circ\mathrm{C}$ + `LJPME` Kirkwood–Buff $\gamma_{\mathrm{LV}}$.
  - **b** (*Solvent Shear Viscosity*): Microcanonical `NVE` transverse-current autocorrelation viscosity $\eta_0(T)$ (`n = 3` seeds, `mean ± SD`) vs CRC reference.
  - **c** (*Hero — Polymer Hydrodynamic Scaling*): Raw PBC vs Yeh–Hummer + $\eta$-calibrated diffusivity across `C8-BTBT` and `PS-5/10/20`, resolving sub-Kuhn oligomeric stiffness ($N \le 20, \nu = 0.36$) and asymptotic good-solvent Zimm scaling ($N \ge 20, \nu = 0.588$) to $M_w = 192\mathrm{k}$ ($N = 1844$).
  - **d** (*Evaporative Crowding Damping*): Normalized diffusivity $D/D_0$ across concentrated `C8-BTBT` and `PS-10` ternary mixtures (`n = 2` seeds).
- **Data Integrity**: Zero observations or replicates excluded; all `13` GPU simulation checkpoints (`~100 ns` cumulative explicit-solvent PME/LJPME trajectories on `RTX 4090`) included in full.
- **Automated & Visual QA**:
  - `validate_figure.py`: `21/21 PASS` (`0 warn, 0 fail`).
  - `require_matplotlib_panel_alignment`: `PASS` (`tolerance_pt = 1.5 pt`).
  - `audit_pdf_text.py`: `PASS` (`minimum glyph 6.1 pt >= 5.0 pt`).
  - `audit_figure_collisions.py` + human visual inspection: verified zero text–text or text–stroke overlaps after adjusting Panel a `ylim` (`1.58 g/cm³`) and Panel b caption placement.
