# Stage 2 Figure & Data QA Notes (`md_stage2_interfacial_pmfs`)

## 1. Five-Point Figure Contract
- **Core Claim**: Multi-replica explicit-solvent umbrella sampling (`288` simulations across `6` interfaces, `>100 ns` cumulative trajectory) proves that isolated `C8-BTBT` monomers H-bond to polar `O₂`-plasma `≡Si–OH` ($-1.13\,k_B T$) slightly more strongly than oligomeric `PS-5` ($-0.88\,k_B T$, explaining why low-`MW` oligomeric `PS` fails to stratify), whereas macromolecular `PS-192k` ($N_{\mathrm{Kuhn}} = 249$) multi-train retention plus `(001)` octyl-shielded `C8-BTBT` stacking inverts selectivity ($w_{\mathrm{top}} = +2.21\,k_B T$, $w_{\mathrm{sub,OH}} = +1.73\,k_B T$ vs $w_{\mathrm{sub,Me}} = +0.34\,k_B T$, $\ell_w = 3.59\,\mathrm{nm}$).
- **Archetype**: `quantitative grid` (`2 × 2` aligned layout with Panel d as synthesis/closure hero panel).
- **Backend**: Exclusive Python (`matplotlib`) track.
- **Panel Roles**:
  - **a** (*Top Meniscus Free Surface*): `C8-BTBT` and `PS-5` Gaussian-kernel `PyMBAR` PMFs ($W \pm \mathrm{SD}$, `n = 3` independent replicas) across the chlorobenzene–vapor Gibbs dividing surface, plus homeotropic `C8-BTBT` orientation $\langle|\cos\theta_z|\rangle_{\mathrm{LV}} = 0.71$.
  - **b** (*Hydrophilic Substrate*): Solid–liquid PMFs on `O₂`-plasma `≡Si–OH` (`4.54 OH/nm²`), resolving `C8-BTBT` core–silanol H-bonding at $\xi = 0.93\,\mathrm{nm}$ vs `PS-5` adsorption at $\xi = 1.13\,\mathrm{nm}$.
  - **c** (*Hydrophobic Control*): Solid–liquid PMFs on methylated `≡Si–OCH₃`, demonstrating complete abolition of `C8-BTBT` silanol attraction upon capping `-OH` groups.
  - **d** (*Hero — Macromolecular vs Oligomeric Closure*): First-principles selective wetting couplings comparing macromolecular `PS-192k` (`N = 1844`) on `≡Si–OH` vs `≡Si–OCH₃` and oligomeric `PS-5` (`N = 5`) against the Stage 2 continuum prior (`2.5 k_B T`).
- **Data Integrity**: Zero windows or replicas excluded; all `288` umbrella simulations (`6` tracks $\times$ `3` independent randomized Packmol seeds $\times$ `16` windows) included in full (`min_adjacent_overlap = 0.130–0.157`, `mean_adjacent_overlap = 0.184–0.209`, accessible MBAR SD `0.60–0.82 kJ/mol`, MBAR-vs-UI RMSD `< 1.0 kJ/mol`).
- **Automated & Visual QA**:
  - `validate_figure.py --strict`: `21/21 PASS` (`0 warn, 0 fail`).
  - `require_matplotlib_panel_alignment`: `PASS` (`tolerance_pt = 1.5 pt`).
  - `audit_pdf_text.py --min-pt 5`: `PASS` (`minimum glyph 6.1 pt >= 5.0 pt`).
  - `audit_figure_collisions.py`: `PASS` (`0 fail, 0 warn`) + human panel-by-panel PNG inspection verified clean label, legend, and error-band clearance.
