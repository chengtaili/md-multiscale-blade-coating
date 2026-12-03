# Stage P4 Quality Assurance & Figure Audit Notes

## 1. Sealed Continuum Archive & Numerical Conservation Audit (`p4_summary.json`)
- **Immutable Archive Verification (Pre & Post)**:
  - `coating_stratified_z_v17/coating-opt`: SHA-256 `69c500243fbc58f67c2e0c01e9f30142a0740bf0af22f9b2aeca1e5f98ecd3f6` (`UNCHANGED`).
  - `coating_universal_v19/coating-opt`: SHA-256 `0f619939578aa4d008df6e01c459c718b38de9c578bdffbb26cd1e5f8136f3d8` (`UNCHANGED`).
  - `/home/bm/opt/moose-coating-github`: `HEAD = 5625782`, `git status --porcelain` clean (`moose_repo_git_clean = True`).
- **Five-Component Mass Conservation**: Maximum relative mass balance error across all 11 wide-domain (`200 × 100 μm`, `400 × 200` mesh) runs $< 4 \times 10^{-13}$ (`all_gates_passed = True`).
- **Zero-Tuning Mechanistic Validation**:
  - **Thermal Adduct Pinhole Suppression**: `p4_md_mix_T55_flat` (`55 °C`, `pinhole = 0.1025`, within `4.3%` of phenomenological prior `0.1071`) drops **`2.29×`** to `0.0448` at `100 °C` and **`2.68×`** to `0.0382` at `115 °C`; pure `DMF` at `55 °C` gives `0.0512` (`2.0×` lower than `4:1 DMF:DMSO` due to weaker adduct binding).
  - **4-Fold Geometric Single-Crystal Selection**: Under flat blade at `100 °C`, near-isotropic iodoplumbate precursors ($r_p^{\mathrm{MD}} = 1.15$) nucleate multi-grain mosaics (`grains = 2`; `Me-SiO₂` control degrades $|S_{4,\mathrm{dom}}|$ to `0.270`), whereas the `40 μm` lyophilic/lyophobic necking funnel (`guide_mode = 2`) selects **a single continuous crystal domain (`nucleated_grains == 1`, `coverage = 100.0%`, `|S4_dom| = 1.000`, `|S4x| = 0.995`)**.

## 2. Four-Gate Publication Figure Audit (`md_p4_perovskite_and_unification`)
1. `validate_figure.py --strict plot_p4_figures.py`: **`21 pass, 0 warn, 0 fail` (`READY FOR VISUAL QA`)**.
2. `require_matplotlib_panel_alignment(tolerance_pt=1.5)`: **`PASS`** across panels `a–d`.
3. `audit_pdf_text.py --min-pt 5`: **`PASS`** (`minimum found: 5.6 pt`, `0` below minimum).
4. `audit_figure_collisions.py`: **`PASS`** (`0 fail, 0 warn` after capping regime shading below upper legend headroom in Panels `a` & `c`).
5. **Visual Inspection**: Confirmed crisp 600-DPI split micrograph in Panel `d` clearly contrasting the flat-blade grain boundary (`top`) against the grain-boundary-free `40 μm` necking single-crystal ribbon (`bottom`).
