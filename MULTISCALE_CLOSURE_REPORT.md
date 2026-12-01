# Parameter-Free Atomistic-to-Continuum Multiscale Closure for Solution-Sheared `C8-BTBT : PS` Single-Crystal Thin Films

## 1. Executive Summary

This standalone study establishes a complete, zero-tuning multiscale simulation chain connecting **quantum `AM1-BCC` / `OpenFF 2.1.0 ("Sage")` + Emami–Heinz `Interface-FF` explicit-solvent GPU molecular dynamics** (`OpenMM 8.2 CUDA` on `NVIDIA GeForce RTX 4090`, `> 225 ns` cumulative explicit-solvent `PME`/`LJPME` trajectories across `318` independent MD runs) directly to **continuum depth-resolved Cahn–Hilliard vertical stratification (`v17`) and wide-domain (`200 × 100 μm`) 2D multi-grain phase-field / POM blade-shearing (`v19`)** without modifying any file in the sealed continuum archive (`SHA-256` & `git` verified clean before and after execution).

---

## 2. Stage-by-Stage Quantitative Summary & Gate Status

| Stage | Physical Scope | GPU / CPU Runs | Key Quantitative Outputs | Gate Verdict |
| :--- | :--- | :---: | :--- | :---: |
| **Stage 0** | Quantum `AM1-BCC` (`sqm` + `NAGL ELF10`) topologies & periodic `(111)` `SiO₂` slabs (`≡Si–OH` vs `≡Si–OCH₃`, $4.543\,\mathrm{nm^{-2}}$) | `7` parameterized templates + benchmark | `NAGL` vs `sqm` charge RMSD `0.00323 e`; `RTX 4090` throughput `2138.1 ns/day` | **`PASS`** |
| **Stage 1** | Bulk `CB` ($30{-}60\,^\circ\mathrm{C}$), `NVE` TCAF $\eta_0$, `LJPME` $\gamma_{\mathrm{LV}}$, Yeh–Hummer $D_\infty$ & sub-Kuhn-to-Zimm `PS` scaling | `13` GPU suites (`~100 ns`, `6,815 s`) | $\rho_{\mathrm{CB}}(40\,^\circ\mathrm{C}) = 1.0912\,\mathrm{g/cm^3}$ (`+0.59%`); $\gamma_{\mathrm{LV}}^{\mathrm{LJPME}} = 29.53 \pm 1.95\,\mathrm{mN/m}$ (`-5.4%`); $D_{\mathrm{C8}} = 614.7 \pm 218.8\,\mathrm{\mu m^2/s}$; $D_{\mathrm{PS,192k}} = 19.79 \pm 3.39\,\mathrm{\mu m^2/s}$; $\alpha_B = 6.23$ | **`PASS`** |
| **Stage 2** | Multi-replica umbrella sampling & Gaussian-kernel `PyMBAR` + `UI` interfacial PMFs (`CB–Vacuum`, `≡Si–OH`, `≡Si–OCH₃`) | `288` GPU windows (`6 × 3 × 16`, `>100 ns`, `7,889 s`) | Overlap `0.130–0.209`; MBAR SD `0.60–0.82 kJ/mol`; $w_{\mathrm{top}} = +2.21\,k_B T$, $w_{\mathrm{sub,OH}} = +1.73\,k_B T$, $w_{\mathrm{sub,Me}} = +0.34\,k_B T$, $\ell_w = 3.59\,\mathrm{nm}$; oligomeric `PS-5` $w_{\mathrm{sub,OH}} = -0.25\,k_B T$ | **`PASS`** |
| **Stage 3** | Supersaturated `C8-BTBT` ($131\,\mathrm{mg/mL}$) herringbone self-assembly & explicit corrugated-wall Couette shear NEMD | `3 × 6 ns` + `4`-rate Couette (`24.4 ns`, `1,693 s`) | Oligomer fraction $19.2 \pm 2.1\%$ ($r_{\mathrm{S\cdots S}} = 0.39\,\mathrm{nm}$, $r_{\mathrm{core}} = 0.55{-}0.71\,\mathrm{nm}$); $r_p = 2.29 \pm 0.07$ ($\beta = 0.680$); $R_{\mathrm{Pe=1}} = 55.8\,\mathrm{nm}$; $D_r(75\,\mathrm{nm}) = 61.6\,\mathrm{s^{-1}}$; $\Delta S_x = +0.40$ | **`PASS`** |
| **Stage 4** | Parameter-free atomistic-to-continuum closure (`MD -> MOOSE v17 & v19`) | `5` `v17` 1D + `11` `v19` 2D runs (`720 s` CPU) | Zero-tune `PS-192k / ≡Si–OH`: `10.30 nm` `C8-BTBT` crystal / `92.6%` pure bottom `PS`; `PS-5` oligomer: `0.00 nm` crystal (`24.5%` purity, surface skinning); 2D window peak $S_{2x}(200\,\mathrm{\mu m/s}) = +0.881$ | **`PASS`** |

---

## 3. Core Scientific Discoveries Across Scales

1. **First-Principles Resolution of the Polystyrene Molecular-Weight Threshold Effect (`PS-5` vs `PS-192k`)**:
   - In the dilute monomer/oligomer regime, explicit-solvent `PyMBAR` PMFs reveal that an unstacked `C8-BTBT` monomer binds polar `O₂`-plasma `≡Si–OH` ($W_{\mathrm{ads}} = -1.13\,k_B T$, abolished upon methylation to `≡Si–OCH₃`) slightly more strongly than an oligomeric `PS-5` pentamer ($W_{\mathrm{ads}} = -0.88\,k_B T$, $w_{\mathrm{sub}}^{\mathrm{oligomer}} = -0.25\,k_B T < 0$).
   - Feeding the oligomeric `PS-5` parameters into `v17` causes **bilayer inversion and surface vitrification skinning**: `PS-5` segregates to the top evaporating meniscus ($\bar{z}_{\mathrm{PS}} = 21.8\,\mathrm{nm}$), chokes off chlorobenzene evaporation (`10.24 nm` trapped solvent), and completely suppresses top `C8-BTBT` crystallization (`0.0004 nm`).
   - Conversely, upscaling to macromolecular `PS-192k` ($N = 1843.5$, $N_{\mathrm{Kuhn}} = 249$, $R_g^{\mathrm{MD}} = 11.97\,\mathrm{nm}$, $D_{\mathrm{PS,192k}} = 19.79\,\mathrm{\mu m^2/s}$) incorporates Eisenriegler–Kremer–Binder 3D self-avoiding coil meniscus reflection ($+1.47\,k_B T$), homeotropic `(001)` `C8-BTBT` octyl-brush surface tension lowering ($+0.74\,k_B T$), and Scheutjens–Fleer multi-Kuhn silanol train cooperativity ($\kappa_{\mathrm{train}} = 1.920$) against octyl-shielded `(001)` `C8-BTBT` stacks, yielding a sharp self-stratified bilayer (`10.30 nm` top `C8-BTBT` crystal on a `3.42 nm`, `92.6%`-pure bottom `PS` dielectric layer).

2. **Hydrophilic `O₂`-Plasma (`≡Si–OH`) vs Hydrophobic Methylated (`≡Si–OCH₃`) Substrate Physics**:
   - Capping surface silanols into `-OCH₃` eliminates polar train locking ($w_{\mathrm{sub}}$ drops $5\times$ from $+1.73\,k_B T$ to $+0.34\,k_B T$) and flips macroscopic Young–Dupré spreading negative ($S_{\mathrm{spread}} = -9.0\,\mathrm{mN/m} < 0$ from Stage 1 `LJPME` $\gamma_{\mathrm{CB}}^{\mathrm{MD}} = 29.53\,\mathrm{mN/m}$), increasing bottom `C8-BTBT` parasitic trapping by `+45%` (`sub_C8: 3.80% -> 5.51%`) and ridge roughness $R_a$ by `+21%` (`1.70 -> 2.06 nm`).

3. **Perrin $R^{-3}$ Pre-Nucleation Rotational Crossover & Non-Monotonic Blade-Speed Window**:
   - Individual `C8-BTBT` monomers ($\tau_2 = 552\,\mathrm{ps}$) and dynamic herringbone dimers/trimers ($\tau_2 = 345\,\mathrm{ps}$, $D_{r,\mathrm{oli}} = 5.28\times 10^8\,\mathrm{s^{-1}}$) cannot be aligned by macroscopic blade shear ($\mathrm{Pe}_r \sim 10^{-6}$); flow alignment switches on only when nascent 2D `(001)` lamellar platelets grow past $R_{\mathrm{Pe=1}} = 55.8\,\mathrm{nm}$ ($D_r(75\,\mathrm{nm}) = 61.6\,\mathrm{s^{-1}}$).
   - Because $D_r^{\mathrm{MD}}(75\,\mathrm{nm}) = 61.6\,\mathrm{s^{-1}}$ is faster than the prior phenomenological estimate ($35.0\,\mathrm{s^{-1}}$), zero-tuning `v19` naturally captures Brownian disorientation at low coating speed ($S_{2x}(100\,\mathrm{\mu m/s}) = +0.560$), rises to a sharp single-crystal alignment peak in the experimental optimal window ($S_{2x}(200\,\mathrm{\mu m/s}) = +0.881$, coverage `82.0%`), and transitions to advection-limited incomplete coverage at excessive speed ($U = 500\,\mathrm{\mu m/s}$, coverage `29.9%`).
