# Stage P2 Quality Assurance & Figure Audit Notes

## 1. Statistical & Physical Gate Audit (`p2_summary.json`)
- **Total Explicit-Solvent Umbrella Windows**: `288` GPU simulations (`3 × 17` bridged inner-sphere windows on `DMSO`, `DMF`, `I⁻` + `3 × 15` windows on `GBL`, `≡Si–OH`, and `≡Si–OCH₃`), **`all_gates_passed = True`**.
- **Adjacent-Window Overlap & PyMBAR Precision**:
  - `coord_DMSO`: `min_adjacent_overlap = 0.115`, `median_pmf_sd = 0.33 kJ/mol`, $r_{\min} = 0.236\,\mathrm{nm}$ (exp EXAFS `0.242 nm`), $W_{\min} = -3.38\,k_B T$, single-site $\Delta G^\ddagger = 16.9\,\mathrm{kJ/mol}$ ($3\text{-site octahedral } E_{\mathrm{adduct}}/R = 6084\,\mathrm{K}$ vs `6200 K` literature prior, `-1.9%`).
  - `coord_DMF`: `min_adjacent_overlap = 0.144`, `median_pmf_sd = 0.37 kJ/mol`, $r_{\min} = 0.236\,\mathrm{nm}$, $W_{\min} = -2.90\,k_B T$, $\Delta G^\ddagger = 15.7\,\mathrm{kJ/mol}$.
  - `coord_GBL`: `min_adjacent_overlap = 0.125`, `median_pmf_sd = 0.33 kJ/mol`, $r_{\min} = 0.236\,\mathrm{nm}$, $\Delta G^\ddagger = 12.9\,\mathrm{kJ/mol}$.
  - `coord_Iodide`: `min_adjacent_overlap = 0.132`, `median_pmf_sd = 0.34 kJ/mol`, $r_{\min} = 0.323\,\mathrm{nm}$ (exp EXAFS `0.318 nm`), $\Delta G^\ddagger = 7.3\,\mathrm{kJ/mol}$.
  - `sio2_oh_PbI3` vs `sio2_me_PbI3`: `min_adjacent_overlap = 0.167` / `0.123`; hydrophilic `≡Si–OH` binds precursor ($-0.32\,k_B T$) whereas hydrophobic `≡Si–OCH₃` repels precursor ($+1.33\,k_B T$, $\Delta W = -1.65\,k_B T$).

## 2. Four-Gate Publication Figure Audit (`md_p2_adduct_and_sio2_pmfs`)
1. `validate_figure.py --strict plot_p2_figures.py`: **`21 pass, 0 warn, 0 fail` (`READY FOR VISUAL QA`)**.
2. `require_matplotlib_panel_alignment(tolerance_pt=1.5)`: **`PASS`** across panels `a–d`.
3. `audit_pdf_text.py --min-pt 5`: **`PASS`** (`minimum found: 6.1 pt`, `0` below minimum).
4. `audit_figure_collisions.py`: **`PASS`** (`0 fail, 0 warn`).
5. **Visual Inspection**: Confirmed crisp 600-DPI rendering, smooth `PyMBAR ± SD` bootstrap uncertainty bands, zero text/curve collisions, and clear monotonic activation barrier staircase (`DMSO > DMF > GBL > I⁻`).
