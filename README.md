# Parameter-Free Atomistic-to-Continuum Grand Unification Across Six Solution-Sheared Single-Crystal Thin-Film Ink Families (`m = 2, 4, 6`)

**All-Atom Explicit-Solvent GPU Molecular Dynamics (`OpenMM 8.2 CUDA` + `OpenFF 2.1.0` + `AM1-BCC / NAGL` + `ECC` + `Interface-FF SiO₂`) $\longrightarrow$ Zero-Tuning Phase-Field & Cahn–Hilliard Continuum Closure (`MOOSE v16, v17, v18 & v19`)**

---

## Overview

This repository contains the complete code, quantum-charge molecular & periodic surface topologies, statistical-mechanical post-processing pipelines, **39 publication-grade multi-panel figures (true `aspect='equal'` physical proportions & diffuse-interface Stokes anti-aliasing)**, **25 native-MOOSE dynamic animations (`.gif` + `.mp4`)**, **18 live-executed Jupyter notebooks**, and zero-tuning continuum verification decks unifying **all six canonical solution-shearing single-crystal ink families across 2-fold, 4-fold, and 6-fold crystal symmetries** (`> 1,050` explicit-solvent GPU MD runs & `> 780 ns` cumulative `PME`/`LJPME` trajectories on `NVIDIA GeForce RTX 4090` + `259` native `MOOSE` continuum runs up to `4.0 mm²`):

1. **Phase I — 1D Herringbone Organic Blend (`C8-BTBT : PS : Chlorobenzene`, `m = 2`, `Stages 0–4` & `c8_btbt_oct2026_animations_and_ps_separation/`)**:
   - Explains vertical **`PS`-bottom / `(001)` `C8-BTBT`-top** bilayer self-stratification (`10.30 nm` top `(001)` `C8-BTBT` single crystal over `3.70 nm` bottom vitrified `PS-192k` with `92.6%` bottom `PS` purity; `2D PS under C8 = 3.43–3.47 nm` vs oligomeric `PS-5` surface-skinning inversion) and crossed-polarizer POM birefringence (`0°/90°` dark extinction with `18.3×` `[100]`-core extinction contrast vs `45°/135°` bright ribbons across the 25-point `(T, U)` window, `PS` blend series `0.25–7.0 mg/mL`, and blade gaps `g = 5–50 μm`).
   - Detailed reports: [`MULTISCALE_CLOSURE_REPORT.md`](MULTISCALE_CLOSURE_REPORT.md) and [`c8_btbt_oct2026_animations_and_ps_separation/MODEL_AND_DERIVATION.md`](c8_btbt_oct2026_animations_and_ps_separation/MODEL_AND_DERIVATION.md).
2. **Phase II — Hybrid Halide Perovskite (`MAPbI₃` in `DMF`, `DMSO`, `4:1 DMF:DMSO`, and `GBL` ITC, `m = 4`, `Stages P0–P4`)**:
   - Explains competitive `Pb²⁺···O=S(DMSO)` inner-sphere adduct trapping ($\Delta G_{\mathrm{desolv}}^\ddagger$: `DMSO 16.9 > DMF 15.7 > GBL 12.9 kJ/mol`; 3-site octahedral $E_{\mathrm{adduct}}/R = 6084.9\,\mathrm{K}$), why near-isotropic `[Pb(solv/I)₆]` octahedra ($r_p = 1.15, \beta_{\mathrm{Jeffery}} = 0.138$) resist flat-blade shear ($\Delta S_{2x} = -0.010$), and how hot-casting (`100–115 °C`, `2.3–2.7×` pinhole drop) + a `40 μm` lyophilic necking funnel select **1 single-crystal domain (`nucleated_grains == 1, |S4,dom| == 1.000`)**.
   - Detailed report: [`perovskite_unification/ORGANIC_INORGANIC_UNIFICATION_REPORT.md`](perovskite_unification/ORGANIC_INORGANIC_UNIFICATION_REPORT.md).
3. **Phase III — Cross-Symmetry Atlas Expansion (`TIPS-Pentacene : PS / Toluene` `m = 2`, All-Inorganic `CsPbBr₃ / DMSO` `m = 4`, and Hexagonal `ZnO` Sol-Gel `Zn(OAc)₂ + MEA / 2-ME` `m = 6`, `Stages E0–E4`)**:
   - Unifies 2D brickwork acenes (`6,13-bis-TIPS` hydrodynamic axis $r_p = 2.66, \beta_{\mathrm{Jeffery}} = 0.753$, bottom `PS` purity `84.8%`, Toluene volatility shifting optimal flat-blade speed upward to `240–320 μm/s` with $S_{2x} = +0.850$), all-inorganic bromoplumbate solvates ($E_{\mathrm{adduct}}/R = 7052.7\,\mathrm{K} > 6084.9\,\mathrm{K}$, requiring `125 °C` hot-casting for `4.46×` pinhole suppression + `40 μm` single-crystal funnel), and hexagonal `m = 6` oxide sol-gel chelates (`Zn²⁺···N(MEA)` $\Delta G^\ddagger = 39.4\,\mathrm{kJ/mol}$, $E_{\mathrm{adduct}}/R = 7115.5\,\mathrm{K}$, `95 °C` de-chelation for `2.78×` pinhole drop + `40 μm` funnel selecting **1 hexagonal `m = 6` single crystal, `|S6,dom| == 1.000`**).
   - Detailed report & JSON atlas: [`atlas_expansion/SIX_FAMILY_ATLAS_EXPANSION_REPORT.md`](atlas_expansion/SIX_FAMILY_ATLAS_EXPANSION_REPORT.md) and [`atlas_expansion/six_family_master_atlas.json`](atlas_expansion/six_family_master_atlas.json).

Companion continuum solver repository: [`chengtaili/single-crystal-blade-coating`](https://github.com/chengtaili/single-crystal-blade-coating).

---

## Six-Family Master Unification Table (`MD -> Zero-Tuning MOOSE v16, v17, v18 & v19`)

| # | Ink Family | Symmetry `m` | `β_Jeffery` (MD) | `E_adduct / R` (K, MD) | `D_solute` (`μm²/s`, MD) | Zero-Tuning Continuum Closure |
|---|---|---:|---:|---:|---:|---|
| 1 | `C8-BTBT + PS-192k / CB` | `2` | **`0.6799`** | `0.0` | `614.7` | `40 °C, 200–300 μm/s`: `10.3 nm` top `(001)` `C8-BTBT` over `3.7 nm` bottom `PS` (`92.6%` purity), `Sx = +0.81` (`250 μm/s`), `18.3×` `[100]`-core POM extinction |
| 2 | `TIPS-Pentacene + PS-192k / Toluene` | `2` | **`0.7530`** | `0.0` | `677.6` | `45 °C` flat blade (`U = 320 μm/s`): `S2x = +0.850`, `84.8%` bottom `PS` |
| 3 | `MAPbI₃ / 4:1 DMF:DMSO` | `4` | **`0.1377`** | **`6084.9`** | `694.2` | `100 °C` hot-cast (`2.29×` pinhole drop) + `40 μm` funnel: `1` grain, `|S4,dom| = 1.000` |
| 4 | `MAPbI₃ / GBL (ITC)` | `4` | **`0.1377`** | **`4652.4`** | `247.0` | `115 °C` ITC (`2.68×` pinhole drop): `|S4,dom| = 0.844` |
| 5 | `CsPbBr₃ / Pure DMSO` | `4` | **`0.1515`** | **`7052.7`** | `469.2` | `125 °C` hot-cast (`4.46×` pinhole drop) + `40 μm` funnel: `1` grain, `|S4,dom| = 1.000` |
| 6 | `Zn(OAc)₂ + MEA / 2-ME` | `6` | **`0.1200`** | **`7115.5`** | `275.8` | `95 °C` de-chelation (`2.78×` pinhole drop) + `40 μm` funnel: `1` grain, `|S6,dom| = 1.000` |

---

## Native `MOOSE` (`2026-10` Architecture) Crystal-Growth Animations & Zero-Tuning MD `PS`-Bottom / `C8-BTBT`-Top Phase Separation (`c8_btbt_oct2026_animations_and_ps_separation/`)

### Part A — Crystal-Growth Animations (`2026-10` Native `CoatingFV` + Zero-Tuning MD Transport & 3D Jeffery Shear)

1. **`500 × 500 μm` Competitive Ribbon Orientation Evolution (`U = 300 μm/s, 40 °C`, `92.9%` Space-Filling Single-Crystal Ribbons, [`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim1_wide_ribbon_orientation.mp4))**:
   ![Wide-Domain Competitive Ribbon POM Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim1_wide_ribbon_orientation.gif)
2. **Controlled Single-Seed `(001)` Growth — `C8-BTBT` Uptake (`40.1% → 78.5%`) & `PS-192k` Expulsion Halo (`9.0% → 2.6%`, `3.09×` Area, MD $D_{\mathrm{PS}}/D_{\mathrm{C8}} = 0.03219$, [`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim2_single_seed_ps_expulsion.mp4))**:
   ![Single Seed PS Expulsion Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim2_single_seed_ps_expulsion.gif)
3. **1-Layer Depth-Averaged Ternary Trial (`400 × 30 μm`, `10 μm` Gap, AFM `14.0 nm` Loading — Lateral `PS` Arrest Control, [`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim3_one_layer_ternary_gap10.mp4))**:
   ![One-Layer Ternary Gap10 Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim3_one_layer_ternary_gap10.gif)
4. **3D Noisy-Jeffery Precursor Shear-Orientation Trial (`100 × 30 μm`, Brownian $S_x = +0.0006$ vs MD $r_p = 2.2907, D_r = 61.6\ \mathrm{s}^{-1} \implies S_x = +0.1130$ vs $D_r = 1.0\ \mathrm{s}^{-1} \implies S_x = +0.2891$, [`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim4_jeffery_shear_30x100.mp4))**:
   ![3D Jeffery Shear Orientation Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim4_jeffery_shear_30x100.gif)

### Part B — `PS`-Bottom / `C8-BTBT`-Top Phase-Separation Animations & Main Figures (`2026-10` `TernaryZ` & `CoatingTwoLayer`)

5. **1D Moving-Boundary Thickness (`Z`) `TernaryZ` Evolution (`H₀ = 1,198.8 nm → 40.1 nm`, MD $w_{\mathrm{sym}} = +1.9715\ k_BT$ Driving `PS-192k` to Bottom `SiO₂` `Z = 0` & `C8-BTBT` to Top Air Surface, [`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim5_ternary_z_ps_bottom_c8_top.mp4))**:
   ![1D Moving-Z TernaryZ PS-Bottom C8-Top Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim5_ternary_z_ps_bottom_c8_top.gif)
6. **2D Two-Layer `XY` + Capillary Flow `PS`-Bottom (`3.40 nm`, `100.0%` Partitioned to `SiO₂`) / `C8-BTBT`-Top (`10.57 nm` Space-Filling Single-Crystal Ribbons) Growth ([`MP4`](c8_btbt_oct2026_animations_and_ps_separation/animations/anim6_two_layer_ps_bottom_c8_top_ribbons.mp4))**:
   ![2D Two-Layer PS-Bottom C8-Top Ribbon Animation](c8_btbt_oct2026_animations_and_ps_separation/animations/anim6_two_layer_ps_bottom_c8_top_ribbons.gif)

### Main Figure 1 — Four `2026-10` Crystal-Growth Animation Models Coupled with Zero-Tuning MD Inputs
![Oct2026 Figure 1 Crystal Growth Animations Atlas](c8_btbt_oct2026_animations_and_ps_separation/figures/oct_fig1_crystal_growth_animations_atlas.png)

### Main Figure 2 — 1D Moving-Domain Thickness (`Z`) Phase Separation (`PS` Bottom / `C8-BTBT` Top vs Neutral & Oligomer Controls)
![Oct2026 Figure 2 TernaryZ PS-Bottom C8-Top Separation](c8_btbt_oct2026_animations_and_ps_separation/figures/oct_fig2_ternary_z_ps_bottom_c8_top_separation.png)

### Main Figure 3 — 1-Layer Lateral `PS` Arrest (`0.0%`) vs 2-Layer `PS`-Bottom (`3.40 nm`) / `C8-BTBT`-Top Space-Filling Ribbons (`86.7%`)
![Oct2026 Figure 3 Two-Layer Ladder POM and Bottom PS](c8_btbt_oct2026_animations_and_ps_separation/figures/oct_fig3_two_layer_ladder_pom_and_bottom_ps.png)

### Main Figure 4 — Four-Panel Crossed-Polarizer POM (`0°/90°` vs `45°/135°` Extinction Inversion) & Top-`C8` / Bottom-`PS` Bilayer
![Oct2026 Figure 4 Crossed-Polarizer Four-Panel POM](c8_btbt_oct2026_animations_and_ps_separation/figures/oct_fig4_crossed_polarizer_four_panel_pom.png)

### Main Figure 5 — Drying-Gate Front Lag, Van der Drift Competitive Grain Elimination & High-Speed / High-`PS` Regimes
![Oct2026 Figure 5 Speed Front Lag and Competitive Selection](c8_btbt_oct2026_animations_and_ps_separation/figures/oct_fig5_speed_front_lag_and_competitive_selection.png)

---

## Millimeter-Scale (`1–4 mm²`), True-Aspect (`2:3` `200 × 300 μm`) Fine-Grid Multi-Seed / Window & `TIPS-Pentacene : PS` / Five-Family Expansion (`wide_mm2_and_tips_expansion/`)

All 2D `(x, y)` simulation figures and dynamic animations enforce **exact physical `Lx : Ly` proportions (`aspect="equal"`, `1 μm` in `x` == `1 μm` in `y`)** and **variation-diminishing sub-cell diffuse-interface Stokes birefringence tensor reconstruction (`common/pom_stokes_renderer.py`)** on refined native finite-volume meshes (`Δx = 0.40–0.714 μm`), completely eliminating discrete staircase grain-boundary artifacts:

### Dynamic Expansion Animations (`anim_w1`–`anim_w7`, Decoded `.gif` & `.mp4`)
1. **`1.0 mm²` (`1,000 × 1,000 μm`, Exact `1:1`) `C8-BTBT : PS-192k / CB` Two-Layer Millimeter Ribbon Growth (`99.94%` Coated Coverage, `3.425 nm` Bottom `PS`, [`MP4`](wide_mm2_and_tips_expansion/animations/anim_w1_c8_twolayer_1mm2.mp4))**:
   ![1 mm2 C8-BTBT Two-Layer Animation](wide_mm2_and_tips_expansion/animations/anim_w1_c8_twolayer_1mm2.gif)
2. **`4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`) `C8-BTBT : PS-192k / CB` Ultra-Wide Two-Layer Growth (`99.99%` Coated Coverage, `S2 = 0.747`, [`MP4`](wide_mm2_and_tips_expansion/animations/anim_w2_c8_twolayer_4mm2.mp4))**:
   ![4 mm2 C8-BTBT Two-Layer Animation](wide_mm2_and_tips_expansion/animations/anim_w2_c8_twolayer_4mm2.gif)
3. **Fine-Grid (`280 × 420`, `Δx = 0.714 μm`) `200 × 300 μm` (Exact `2:3` Portrait) `C8-BTBT : PS` Two-Layer + Capillary Flow + 3D Jeffery Growth (`91.6 ± 1.5%`, `n = 3` Seeds, [`MP4`](wide_mm2_and_tips_expansion/animations/anim_w3_c8_fine_200x300_2to3.mp4))**:
   ![200x300 2:3 Fine-Grid C8-BTBT Animation](wide_mm2_and_tips_expansion/animations/anim_w3_c8_fine_200x300_2to3.gif)
4. **1D Moving-`Z` `TernaryZ` `TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, MD $w_{\mathrm{sym}} = +1.705\ k_BT$ Driving `PS-192k` to Bottom `SiO₂` $z/H = 0.097$ & `TIPS` to Top Air Surface $z/H = 0.792$, [`MP4`](wide_mm2_and_tips_expansion/animations/anim_w4_tips_ternary_z_ps_bottom_tips_top.mp4))**:
   ![TIPS-Pentacene TernaryZ PS-Bottom TIPS-Top Animation](wide_mm2_and_tips_expansion/animations/anim_w4_tips_ternary_z_ps_bottom_tips_top.gif)
5. **Fine-Grid (`128 × 128`, `Δx = 0.50 μm`, `64 × 64 μm` `1:1`) Single-Seed `TIPS-Pentacene` Brickwork Growth & `PS-192k` Expulsion Halo in Toluene ([`MP4`](wide_mm2_and_tips_expansion/animations/anim_w5_tips_single_seed_ps_expulsion.mp4))**:
   ![TIPS-Pentacene Single Seed PS Expulsion Animation](wide_mm2_and_tips_expansion/animations/anim_w5_tips_single_seed_ps_expulsion.gif)
6. **Fine-Grid (`280 × 420`, `Δx = 0.714 μm`) `200 × 300 μm` (Exact `2:3` Portrait) `TIPS-Pentacene : PS-192k / Toluene` Two-Layer Brickwork Ribbon Growth (`320 μm/s`, `87.4%` vs `0.0%` 1-Layer Arrest, [`MP4`](wide_mm2_and_tips_expansion/animations/anim_w6_tips_twolayer_200x300_2to3.mp4))**:
   ![TIPS-Pentacene 200x300 2:3 Two-Layer Animation](wide_mm2_and_tips_expansion/animations/anim_w6_tips_twolayer_200x300_2to3.gif)
7. **Five-Family Cross-Symmetry (`m = 2, 4, 6`) Fine-Grid (`300 × 100`, `Δx = 0.40 μm`, `120 × 40 μm` Exact `3:1`) 3D Jeffery Shear-Orientation Comparison ([`MP4`](wide_mm2_and_tips_expansion/animations/anim_w7_five_family_jeffery_shear_3to1.mp4))**:
   ![Five-Family 3:1 Jeffery Shear Animation](wide_mm2_and_tips_expansion/animations/anim_w7_five_family_jeffery_shear_3to1.gif)

### Expansion Figure 1 — Millimeter-Scale (`1.0 mm²`, `2.0 mm²` `1:2`, and `4.0 mm²` `1:1`) `C8-BTBT : PS` Two-Layer POM & Bottom `PS` Atlas
![Wide Figure 1 Millimeter Atlas](wide_mm2_and_tips_expansion/figures/wide_fig1_c8_millimeter_1_to_4_mm2_atlas.png)

### Expansion Figure 2 — Exact `2:3` (`200 × 300 μm`, `Δx = 0.71 μm`) Anti-Aliased Four-Panel Crossed-Polarizer POM & Top-`C8` / Bottom-`PS` Bilayer
![Wide Figure 2 Fine 200x300 2:3 Four-Panel POM](wide_mm2_and_tips_expansion/figures/wide_fig2_c8_fine_200x300_2to3_four_panel_pom.png)

### Expansion Figure 3 — Multi-Seed (`n = 3`) Reproducibility & `(U, T, c_PS)` Process Window on Exact `2:3` (`200 × 300 μm`) Fine Grids
![Wide Figure 3 Multi-Seed and Process Window](wide_mm2_and_tips_expansion/figures/wide_fig3_c8_multiseed_and_process_window.png)

### Expansion Figure 4 — Zero-Tuning Generalization of `2026-10` `Two-Layer` & `TernaryZ` Architecture to `TIPS-Pentacene : PS-192k / Toluene` (`2:3` & `1.0 mm²`)
![Wide Figure 4 TIPS-Pentacene PS Toluene Generalization](wide_mm2_and_tips_expansion/figures/wide_fig4_tips_pentacene_ps_toluene_twolayer_and_z.png)

### Expansion Figure 5 — Five-Family Cross-Symmetry (`m = 2, 4, 6`) Fine-Grid (`3:1`, `Δx = 0.40 μm`) 3D Jeffery Shear & `1:1` `TIPS` Single-Seed Expulsion
![Wide Figure 5 Five-Family Shear and TIPS Seed](wide_mm2_and_tips_expansion/figures/wide_fig5_five_family_cross_symmetry_shear_and_seed.png)

---

## Phase III Visual Highlights — Cross-Symmetry Six-Family Expansion (`m = 2, 4, 6`)

### Stage E1 — Aromatic, Alkoxyethanol & Hot-DMSO Transport and Exact `LJPME` Meniscus Tension
![Stage E1 Solvents and Transport](atlas_expansion/e1_multisolvent_transport/figures/md_e1_expansion_solvents_and_transport.png)

### Stage E2 — `351`-Window Bromoplumbate Desolvation, `Zn–MEA` Chelation & `TIPS-Pentacene` Interfacial PMFs
![Stage E2 Cross-Symmetry PMFs](atlas_expansion/e2_interfacial_chelation_pmf/figures/md_e2_cross_symmetry_pmfs.png)

### Stage E3 — Brickwork `π`-Stacking, `Zn–OAc–Zn` Bridges & Profile-Unbiased Grooved Couette Shear
![Stage E3 Cross-Symmetry Shear](atlas_expansion/e3_clustering_and_shear/figures/md_e3_cross_symmetry_shear.png)

### Stage E4 — Complete Six-Family Grand Atlas & Zero-Tuning `m = 6` Hexagonal `ZnO` Single Crystal
![Stage E4 Six-Family Grand Atlas](atlas_expansion/e4_six_family_closure/figures/md_e4_six_family_grand_atlas.png)

---

## Phase II Visual Highlights — Hybrid Perovskite `MAPbI₃` Unification (`m = 4`)

### Stage P1 — Cosolvent Thermodynamics, Exact `LJPME` Meniscus Tension & Solvated `Pb` Transport
![Stage P1 Cosolvent and Transport](perovskite_unification/p1_cosolvent_transport/figures/md_p1_cosolvent_and_transport.png)

### Stage P2 — `288`-Window Inner-Sphere Adduct Desolvation & `SiO₂` Wetting PMFs
![Stage P2 Adduct and SiO2 PMFs](perovskite_unification/p2_adduct_interfacial_pmf/figures/md_p2_adduct_and_sio2_pmfs.png)

### Stage P3 — Concentrated Iodoplumbate Coordination & Profile-Unbiased Couette Shear
![Stage P3 Iodoplumbate and Shear](perovskite_unification/p3_iodoplumbate_shear/figures/md_p3_iodoplumbate_and_shear.png)

### Stage P4 — Zero-Tuning `MAPbI₃` Hot-Casting, `40 μm` Necking Single Crystal & Unification Map
![Stage P4 Perovskite Unification](perovskite_unification/p4_perovskite_closure/figures/md_p4_perovskite_and_unification.png)

---

## Phase I Visual Highlights — Organic `C8-BTBT : PS : CB` (`m = 2`)

### Stage 1 — Bulk Chlorobenzene, `LJPME` Surface Tension & Yeh–Hummer / Zimm Transport
![Stage 1 Bulk and Zimm Scaling](stage1_bulk_transport/figures/md_stage1_bulk_and_zimm.png)

### Stage 2 — Multi-Replica Umbrella Sampling (`288` Windows) & Macromolecular Wetting Closure
![Stage 2 Interfacial PMFs](stage2_interfacial_pmf/figures/md_stage2_interfacial_pmfs.png)

### Stage 3 — Supersaturated `C8-BTBT` Herringbone Pre-Nucleation & Explicit-Wall Couette Shear
![Stage 3 Clusters and Shear](stage3_cluster_shear/figures/md_stage3_clusters_and_shear.png)

### Stage 4 — Zero-Tuning Organic Continuum Closure (`MD -> MOOSE v17 & v19`)
![Stage 4 Zero-Tuning Closure](stage4_upscaling/figures/md_stage4_zero_tuning_closure.png)

---

## Viscoelastic Meniscus Periodic Ripples, Periodic Stage Oscillation Elimination & Full `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`) Two-Layer + Capillary Flow + 3D Jeffery Growth (`viscoelastic_ripples_and_stage_oscillation/` & `moose_viscoelastic_osc_app/`)

Grounded in experimental solution-shearing meniscus-instability mitigation from the Zhenan Bao collaboration lineage — **Teixeira da Rocha, C.; Qu, G.; Yang, X.; Shivhare, R.; Hambsch, M.; Diao, Y.; Mannsfeld, S. C. B.** (*ACS Appl. Mater. Interfaces* **2019**, *11*, 30079–30088, `DOI: 10.1021/acsami.9b07832`), alongside foundational Stanford solution-shearing studies (**Giri et al., Z. Bao**, *Nature* **2011**, *480*, 504, `DOI: 10.1038/nature10683`; **Diao et al., S. C. B. Mannsfeld, Z. Bao**, *Nat. Mater.* **2013**, *12*, 665, `DOI: 10.1038/nmat3650`; **Gu, Shaw, Gu, Toney, Z. Bao**, *Nat. Commun.* **2018**, *9*, 534, `DOI: 10.1038/s41467-018-02833-9`) — the standalone native MOOSE C++ application (`moose_viscoelastic_osc_app/coating-opt`) couples continuous-time Maxwell–Bingham / Carreau–Yasuda semidilute `PS-192k` meniscus viscoelasticity and periodic stage translation oscillation $x_{\mathrm{stage}}(t) = x_{eb} + U_0 t + A_{\mathrm{osc}}\sin(2\pi f_{\mathrm{osc}} t)$ directly into the 4th-order thin-film lubrication + two-layer Flory–Huggins + 3D noisy-Jeffery phase-field solver (`17` native MOOSE production runs; theory & derivations in [`viscoelastic_ripples_and_stage_oscillation/LITERATURE_AND_VISCOELASTIC_THEORY.md`](viscoelastic_ripples_and_stage_oscillation/LITERATURE_AND_VISCOELASTIC_THEORY.md)):

| Regime / Control | Domain & Exact Aspect | FV Mesh ($\Delta x$) | Stage Oscillation | Coated Coverage | Top `C8-BTBT` Ripple RMS | Peak Ripple FFT PSD | Physical Finding |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| Ultra-Fine Steady (`n = 3` seeds) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `A = 0` (Steady) | `91.9 ± 0.6%` | `0.179 ± 0.015 nm` | `0.455 ± 0.045 nm²` | Pure-Malus ripple-free POM ribbons + `8.45–8.95 μm` viscoelastic meniscus thickness ripples (`PS` bottom `3.42 nm`) |
| Ultra-Fine Stage Oscillation (`n = 3` seeds) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `14 μm, 80 Hz` | `92.5 ± 1.1%` | `0.111 ± 0.012 nm` | `0.012 ± 0.007 nm²` | **`97.25 ± 1.91%`** paired spectral ripple elimination (`81.2%` bottom-`PS` ripple RMS drop); smooth bilayer preserved |
| Polymer-Free Newtonian Control (`PS = 0`) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `A = 0` (`PS = 0`) | `92.9%` | `0.103 nm` | `0.0157 nm²` | **`96.1%`** lower PSD than `PS-192k` Steady seed 1, confirming polymer viscoelastic origin |
| Timestep Invariance (`dt = 2 ms` vs `1 ms`) | `200 × 300 μm` (`2:3`) | `200 × 300` (`1.00 μm`) | `A = 0` | `90.9%` / `90.0%` | `0.155` / `0.178 nm` | `0.229` / `0.312 nm²` | Identical **`8.444 μm`** ripple wavelength upon halving `flow_step_s` (not operator splitting) |
| Elevated-`PS` Buried Dielectric (`4.5 mg/mL`) | `200 × 300 μm` (`2:3`) | `200 × 300` (`1.00 μm`) | `A = 0` vs `18 μm, 80 Hz` | `82.2%` / `81.6%` | `0.267 → 0.222 nm` | `0.138 → 0.086 nm²` | Bottom `SiO₂/PS` (`5.02 nm`) ripple RMS drops `0.0457 → 0.0181 nm` (**`-60.4%`**) at `240 μm/s` |
| Full `4.0 mm²` Steady Flow + 3D Jeffery | `2,000 × 2,000 μm` (`1:1`) | `640 × 640` (`3.125 μm`) | `A = 0` (Steady) | `100.0%` | `0.333 nm` | `5.170 nm²` | Continuous `2 mm` single-crystal ribbons (`S2 = 0.72`, `PS` `3.425 nm`) with `31.6 μm` periodic thickness ripples |
| Full `4.0 mm²` Stage-Oscillated Flow + 3D Jeffery | `2,000 × 2,000 μm` (`1:1`) | `640 × 640` (`3.125 μm`) | `28 μm, 80 Hz` | `100.0%` | `0.057 nm` | `0.0172 nm²` | **`99.67%`** PSD drop (`82.8%` RMS drop), `2 mm`-long ripple-free single-crystal ribbons (`S2 = 0.72`, `PS` `3.425 nm`) |

### Dynamic Viscoelastic Ripple & `4.0 mm²` Stage-Oscillation Animations (`anim_v1`–`anim_v4`, Decoded `.gif` & `.mp4`)

1. **`200 × 300 μm` (Exact `2:3`, `280 × 420`, `Δx = 0.714 μm`) Pure-Malus Ripple-Free POM & Steady Viscoelastic Meniscus Ripples (`λ = 8.45 μm`, `RMS = 0.162 nm`) vs `14 μm / 80 Hz` Stage Oscillation (`97.25 ± 1.91%` PSD Elimination, [`MP4`](viscoelastic_ripples_and_stage_oscillation/animations/anim_v1_200x300_2to3_steady_ripples_vs_stage_osc.mp4))**:
   ![200x300 2:3 Steady Ripples vs Stage Oscillation](viscoelastic_ripples_and_stage_oscillation/animations/anim_v1_200x300_2to3_steady_ripples_vs_stage_osc.gif)
2. **Elevated-`PS` (`4.5 mg/mL`, `U = 240 μm/s`, `5.02 nm` Bottom `SiO₂/PS`) Viscoelastic Ripples vs `18 μm / 80 Hz` Stage Oscillation Buried-Dielectric Smoothing (`60.4%` Bottom-`PS` Ripple RMS Reduction, [`MP4`](viscoelastic_ripples_and_stage_oscillation/animations/anim_v2_200x300_2to3_U150_stickslip_osc_rescue.mp4))**:
   ![Elevated-PS 240 um/s Viscoelastic Ripples vs Stage Oscillation](viscoelastic_ripples_and_stage_oscillation/animations/anim_v2_200x300_2to3_U150_stickslip_osc_rescue.gif)
3. **Full `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`, `640 × 640`) Two-Layer + Viscoelastic Capillary Flow + 3D Jeffery — Steady Stage Continuous `2 mm` Ribbons (`100.0%` Coverage, `S2 = 0.72`) with Periodic Meniscus Ripples (`λ = 31.6 μm`, `RMS = 0.333 nm`, [`MP4`](viscoelastic_ripples_and_stage_oscillation/animations/anim_v3_4mm2_1to1_full_flow_jeffery_steady_ripples.mp4))**:
   ![4.0 mm2 Full Flow Jeffery Steady Viscoelastic Ripples](viscoelastic_ripples_and_stage_oscillation/animations/anim_v3_4mm2_1to1_full_flow_jeffery_steady_ripples.gif)
4. **Full `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`, `640 × 640`) Two-Layer + Viscoelastic Capillary Flow + 3D Jeffery — `28 μm / 80 Hz` Stage Oscillation Ripple-Free `2 mm` Single-Crystal Ribbons (`99.67%` PSD Drop, `RMS = 0.057 nm`, `100.0%` Coverage, `S2 = 0.72`, [`MP4`](viscoelastic_ripples_and_stage_oscillation/animations/anim_v4_4mm2_1to1_full_flow_jeffery_stage_osc_smooth.mp4))**:
   ![4.0 mm2 Full Flow Jeffery Stage Oscillation Smooth](viscoelastic_ripples_and_stage_oscillation/animations/anim_v4_4mm2_1to1_full_flow_jeffery_stage_osc_smooth.gif)

### Viscoelastic Figure 1 — Maxwell–Bingham Meniscus Stretch Mechanism, Halved-Timestep & `PS = 0` Controls, Spatial FFT & Paired `n = 3` Reproducibility
![Oscillation Figure 1 Viscoelastic Mechanism and Controls](viscoelastic_ripples_and_stage_oscillation/figures/osc_fig1_viscoelastic_stickslip_mechanism_and_controls.png)

### Viscoelastic Figure 2 — Ultra-Fine `200 × 300 μm` (Exact `2:3`, `Δx = 0.714 μm`) Pure-Malus POM & Steady Periodic Ripples vs `80 Hz` Stage-Oscillated Smooth Bilayer
![Oscillation Figure 2 200x300 2:3 Steady vs Oscillating POM and Bilayer](viscoelastic_ripples_and_stage_oscillation/figures/osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer.png)

### Viscoelastic Figure 3 — Parametric `(A_osc, f_osc)` Shear-Thinning Threshold Curve (`2πfA`) & Elevated-`PS` (`4.5 mg/mL`, `240 μm/s`) Buried `SiO₂/PS` Dielectric Ripple Smoothing
![Oscillation Figure 3 Stage Oscillation Phase Diagram and Buried PS Smoothing](viscoelastic_ripples_and_stage_oscillation/figures/osc_fig3_stage_oscillation_phase_diagram_and_u150_rescue.png)

### Viscoelastic Figure 4 — Monolithic `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`) Two-Layer + Viscoelastic Flow + 3D Jeffery Steady vs Stage-Oscillated Atlas
![Oscillation Figure 4 4.0 mm2 Full Flow Jeffery Steady vs Oscillating Atlas](viscoelastic_ripples_and_stage_oscillation/figures/osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas.png)

---

## Zero-Tuning Generalization of Viscoelastic Meniscus Ripples & Periodic Stage Oscillation Defect Elimination to `TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, `tips_viscoelastic_ripples_and_stage_oscillation/`)

Directly transferring our Stages `E1–E3` explicit-solvent GPU MD transport ($D_{\mathrm{TIPS}} = 677.62\ \mu\mathrm{m}^2/\mathrm{s}$, $D_{\mathrm{PS-192k}} = 28.37\ \mu\mathrm{m}^2/\mathrm{s}$, $\eta_0 = 0.442\ \mathrm{mPa\cdot s}$, $\gamma_{LV} = 27.26\ \mathrm{mN/m}$), interfacial `SiO₂-OH` / air wetting ($W_P = +3.410\ k_B T$), and 2D brickwork precursor hydrodynamic anisotropy ($r_p = 2.6643, \beta_{\mathrm{Jeffery}} = 0.7530, D_r = 91.9\ \mathrm{s}^{-1}$) into `moose_viscoelastic_osc_app/coating-opt` generalizes the calibrated viscoelastic meniscus ripple and periodic stage-oscillation (*piezoshearing*) framework to **`TIPS-Pentacene : PS` in Toluene** — the exact experimental benchmark system of **Teixeira da Rocha, Qu, Diao, Mannsfeld et al.** (*ACS Appl. Mater. Interfaces* **2019**, *11*, 30079, `DOI: 10.1021/acsami.9b07832`) and **Giri / Diao / Bao** (*Nature* **2011**, *480*, 504; *Nat. Mater.* **2013**, *12*, 665; `17` native MOOSE production runs; theory in [`tips_viscoelastic_ripples_and_stage_oscillation/LITERATURE_AND_TIPS_VISCOELASTIC_THEORY.md`](tips_viscoelastic_ripples_and_stage_oscillation/LITERATURE_AND_TIPS_VISCOELASTIC_THEORY.md)):

| Regime / Control (`TIPS-Pentacene : PS / Toluene` @ `45 °C`) | Domain & Exact Aspect | FV Mesh ($\Delta x$) | Stage Oscillation | Coated Coverage | Top `TIPS` Ripple RMS | Peak Ripple FFT PSD | Physical Finding |
| --- | --- | --- | --- | ---: | ---: | ---: | --- |
| Ultra-Fine Steady (`n = 3` seeds, `320 μm/s`) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `A = 0` (Steady) | `88.9 ± 0.6%` | `0.302 ± 0.006 nm` | `0.809 ± 0.069 nm²` | Pure-Malus 2D brickwork ribbons + `8.45 μm` viscoelastic meniscus ripples (`PS` bottom `3.34 nm`) |
| Ultra-Fine Stage Oscillation (`n = 3` seeds, `320 μm/s`) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `16 μm, 80 Hz` | `88.5 ± 0.5%` | `0.167 ± 0.027 nm` | `0.027 ± 0.011 nm²` | **`96.66 ± 1.52%`** paired spectral ripple elimination (`75.6%` bottom-`PS` ripple RMS drop); `S2` rises `0.33 → 0.55` |
| Polymer-Free Newtonian Control (`PS = 0`) | `200 × 300 μm` (`2:3`) | `280 × 420` (`0.714 μm`) | `A = 0` (`PS = 0`) | `93.9%` | `0.111 nm` | `0.0110 nm²` | **`98.5%`** lower PSD than `PS-192k` Steady seed 1, confirming polymer viscoelastic origin in toluene |
| Timestep Invariance (`dt = 2 ms` vs `1 ms`) | `200 × 300 μm` (`2:3`) | `200 × 300` (`1.00 μm`) | `A = 0` | `87.8%` / `87.3%` | `0.227` / `0.258 nm` | `0.542` / `0.613 nm²` | Identical **`8.444 μm`** ripple wavelength upon halving `flow_step_s` |
| Elevated-`PS` Buried Dielectric (`4.5 mg/mL`, `260 μm/s`) | `200 × 300 μm` (`2:3`) | `200 × 300` (`1.00 μm`) | `A = 0` vs `18 μm, 80 Hz` | `74.5%` / `74.4%` | `0.306 → 0.373 nm` | `0.166 → 0.0266 nm²` | **`84.0%`** PSD drop & bottom `SiO₂/PS` (`4.81 nm`) ripple RMS drops `0.0578 → 0.0365 nm` (**`-36.8%`**) |
| Full `4.0 mm²` Steady Flow + 3D Jeffery (`320 μm/s`) | `2,000 × 2,000 μm` (`1:1`) | `640 × 640` (`3.125 μm`) | `A = 0` (Steady) | `99.99%` | `0.481 nm` | `7.372 nm²` | Continuous `2 mm` 2D brickwork ribbons (`S2 = 0.80`, `PS` `3.365 nm`) with `32.3 μm` periodic thickness ripples |
| Full `4.0 mm²` Stage-Oscillated Flow + 3D Jeffery (`320 μm/s`) | `2,000 × 2,000 μm` (`1:1`) | `640 × 640` (`3.125 μm`) | `30 μm, 80 Hz` | `99.99%` | `0.073 nm` | `0.123 nm²` | **`98.33%`** PSD drop (`84.8%` RMS drop), `2 mm`-long ripple-free 2D brickwork single-crystal ribbons (`S2 = 0.74`) |

### `TIPS-Pentacene : PS / Toluene` Dynamic Viscoelastic Ripple & `4.0 mm²` Stage-Oscillation Animations (`anim_t1`–`anim_t4`, Decoded `.gif` & `.mp4`)

1. **`200 × 300 μm` (Exact `2:3`, `280 × 420`, `Δx = 0.714 μm`) `TIPS-Pentacene : PS / Toluene` Pure-Malus Brickwork POM & Steady Viscoelastic Ripples (`λ = 8.45 μm`) vs `16 μm / 80 Hz` Stage Oscillation (`96.66 ± 1.52%` PSD Elimination, [`MP4`](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t1_tips_200x300_2to3_steady_ripples_vs_stage_osc.mp4))**:
   ![TIPS 200x300 2:3 Steady Ripples vs Stage Oscillation](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t1_tips_200x300_2to3_steady_ripples_vs_stage_osc.gif)
2. **Elevated-`PS` (`4.5 mg/mL`, `U = 260 μm/s`, `4.81 nm` Bottom `SiO₂/PS`) `TIPS-Pentacene : PS` Viscoelastic Ripples vs `18 μm / 80 Hz` Stage Oscillation (`84.0%` PSD Drop & `-36.8%` Bottom-`PS` Ripple RMS, [`MP4`](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t2_tips_200x300_2to3_PS4p5_steady_vs_stage_osc.mp4))**:
   ![TIPS Elevated-PS 260 um/s Viscoelastic Ripples vs Stage Oscillation](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t2_tips_200x300_2to3_PS4p5_steady_vs_stage_osc.gif)
3. **Full `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`, `640 × 640`) `TIPS-Pentacene : PS` Two-Layer + Viscoelastic Capillary Flow + 3D Jeffery — Steady Stage Continuous `2 mm` Brickwork Ribbons (`100%` Coverage, `S2 = 0.80`) with Periodic Meniscus Ripples (`λ = 32.3 μm`, `RMS = 0.481 nm`, [`MP4`](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t3_tips_4mm2_1to1_full_flow_jeffery_steady_ripples.mp4))**:
   ![TIPS 4.0 mm2 Full Flow Jeffery Steady Viscoelastic Ripples](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t3_tips_4mm2_1to1_full_flow_jeffery_steady_ripples.gif)
4. **Full `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`, `640 × 640`) `TIPS-Pentacene : PS` Two-Layer + Viscoelastic Capillary Flow + 3D Jeffery — `30 μm / 80 Hz` Stage Oscillation Ripple-Free `2 mm` Brickwork Ribbons (`98.33%` PSD Drop, `RMS = 0.073 nm`, `100%` Coverage, `S2 = 0.74`, [`MP4`](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t4_tips_4mm2_1to1_full_flow_jeffery_stage_osc_smooth.mp4))**:
   ![TIPS 4.0 mm2 Full Flow Jeffery Stage Oscillation Smooth](tips_viscoelastic_ripples_and_stage_oscillation/animations/anim_t4_tips_4mm2_1to1_full_flow_jeffery_stage_osc_smooth.gif)

### `TIPS-Pentacene : PS` Viscoelastic Figure 1 — Contact-Line Stretch, Timestep & `PS = 0` Controls, Spatial FFT & Cross-System `n = 3` Comparison vs `C8-BTBT : PS`
![TIPS Oscillation Figure 1 Mechanism Controls and Cross-System Comparison](tips_viscoelastic_ripples_and_stage_oscillation/figures/tips_osc_fig1_mechanism_controls_and_c8_cross_system.png)

### `TIPS-Pentacene : PS` Viscoelastic Figure 2 — Ultra-Fine `200 × 300 μm` (Exact `2:3`, `Δx = 0.714 μm`) Pure-Malus Brickwork POM & Steady Ripples vs `80 Hz` Stage-Oscillated Smooth Bilayer
![TIPS Oscillation Figure 2 200x300 2:3 Steady vs Oscillating POM and Bilayer](tips_viscoelastic_ripples_and_stage_oscillation/figures/tips_osc_fig2_200x300_2to3_steady_vs_oscillating_pom_and_bilayer.png)

### `TIPS-Pentacene : PS` Viscoelastic Figure 3 — Universal `2πfA` Shear-Thinning Threshold (`TIPS` vs `C8-BTBT`) & Elevated-`PS` (`4.5 mg/mL`) Buried `SiO₂/PS` Smoothing
![TIPS Oscillation Figure 3 Phase Diagram and Buried PS Smoothing](tips_viscoelastic_ripples_and_stage_oscillation/figures/tips_osc_fig3_stage_oscillation_phase_diagram_and_ps4p5_smoothing.png)

### `TIPS-Pentacene : PS` Viscoelastic Figure 4 — Monolithic `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`) Two-Layer + Viscoelastic Flow + 3D Jeffery Steady vs Stage-Oscillated Brickwork Atlas
![TIPS Oscillation Figure 4 4.0 mm2 Full Flow Jeffery Steady vs Oscillating Atlas](tips_viscoelastic_ripples_and_stage_oscillation/figures/tips_osc_fig4_4mm2_1to1_full_flow_jeffery_steady_vs_oscillating_atlas.png)

---

## Coating-Velocity Scaling of Film Thickness, Crystal Morphology, Viscoelastic Meniscus Ripples & Periodic Stage Oscillation (`speed_thickness_and_ripple_regimes/`)

Unifying our MD-parameterized two-layer viscoelastic coating solver (`moose_viscoelastic_osc_app/coating-opt`) with the meniscus-guided coating theory of **Michels, J. J. et al.** (*Nat. Mater.* **2021**, *20*, 68–75, `DOI: 10.1038/s41563-020-0760-2`), this **34-run native-MOOSE production suite** sweeps coating speed $U$ across **two orders of magnitude (`60` to `5,000 μm/s`)** on Exact `2:3` (`200 × 300 μm`, `200 × 300` FV cells, $\Delta x = 1.00\ \mu\mathrm{m}$, `1,024` continuous grain channels) for both **`C8-BTBT : PS-192k / Chlorobenzene` (`40 °C`, `10 : 3 mg/mL`)** and **`TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, `10 : 3 mg/mL`)**, explicitly bridging `240 / 260 μm/s` and the standard `300 / 320 μm/s` baselines alongside 6 direct 4th-order free-surface `blade_reservoir` Landau–Levich pullout runs ($g = 50\ \mu\mathrm{m}$, $\Delta x = 0.40\ \mu\mathrm{m}$, theory & derivations in [`speed_thickness_and_ripple_regimes/THEORY_MICHELS2021_SPEED_THICKNESS_AND_RIPPLES.md`](speed_thickness_and_ripple_regimes/THEORY_MICHELS2021_SPEED_THICKNESS_AND_RIPPLES.md)):

| Speed Regime (`200 × 300 μm`, Exact `2:3`, `10 : 3 mg/mL`) | `C8-BTBT : PS / CB` (`40 °C`, $U^* = 1,034\ \mu\mathrm{m/s}$) | `TIPS-Pentacene : PS / Toluene` (`45 °C`, $U^* = 1,220\ \mu\mathrm{m/s}$) | Physical & Morphological Finding (Michels *Nat. Mater.* 2021 + Viscoelastic Ripples) |
| --- | --- | --- | --- |
| Slow Evaporative (`U = 60, 100 μm/s`) | `h = 57.6, 35.2 nm` (`N = 37, 32` grains; `PSD = 0.275, 0.348 nm²`) | `h = 64.1, 39.0 nm` (`N = 32, 49` grains; `PSD = 1.861, 0.749 nm²`) | $h_{\mathrm{dry}} \propto U^{-1}$ thick aligned ribbons (Scenario I–II), severe unthinned ($\Theta_{\mathrm{CY}} \ge 0.994$) stick–slip ripples (`λ = 10.9–14.5 μm`) |
| Intermediate & Optimal Baselines (`180, 240/260, 300/320 μm/s`) | `h = 20.4, 16.0, 13.4 nm` (`cov = 90.8–91.1%`; `PSD = 0.357, 0.380, 0.153 nm²`) | `h = 22.4, 16.2, 13.7 nm` (`cov = 85.7–90.4%`; `PSD = 0.400, 0.436, 0.385 nm²`) | `240/260 μm/s` sits `+19%` thicker & higher-ripple on the same $U^{-1}$ curve as the optimal `300/320 μm/s` baselines (`λ = 8.7–9.7 μm`) |
| Transition Minimum ($U \approx 600\text{–}1,000\ \mu\mathrm{m/s}$) | `h_min = 8.11 nm` @ `1,000 μm/s` (`N = 232` grains; `PSD = 0.00094 nm²`) | `h_min = 7.76 nm` @ `1,000 μm/s` (`N = 173` grains; `PSD = 0.00100 nm²`) | Intrinsic shear-thinning ($\Theta_{\mathrm{CY}} = 0.70\text{–}0.80$) self-attenuates ripples (`RMS = 0.01 nm`), while front lag initiates stretched Scenario III nucleation |
| Fast Landau–Levich (`2,000, 3,500, 5,000 μm/s`) | `h = 9.25 → 12.0 → 14.7 nm` (`N = 434–441` grains; `cov = 72.6–73.0%`) | `h = 8.26 → 10.4 → 12.6 nm` (`N = 377–393` grains; `cov = 74.7–75.4%`) | $h_{\mathrm{dry}} \propto \mathrm{Ca}^{2/3} \propto U^{2/3}$ rebound; homogeneous wet-film drying triggers `6–11×` nucleation surge into isotropic polycrystalline Voronoi domains (Scenario IV) |
| Direct Free-Surface `blade_reservoir` (`U = 8, 15, 25 mm/s`) | `h_wet = 0.110, 0.160, 0.221 μm` (`93.6–99.6%` of $0.67 g \mathrm{Ca}^{2/3}$) | `h_wet = 0.095, 0.137, 0.187 μm` (`95.4–103.6%` of $0.67 g \mathrm{Ca}^{2/3}$) | First-principles 4th-order PETSc/MUMPS free-surface pullout ($g = 50\ \mu\mathrm{m}$, $\Delta x = 0.40\ \mu\mathrm{m}$) verifies $h_{\mathrm{wet}}/g = 0.67\,\mathrm{Ca}^{2/3}$ across both solvents |
| `80 Hz` Periodic Stage Oscillation (`U = 100–600 μm/s`) | `14 μm, 80 Hz`: **`99.37–99.98%`** PSD drop (`100–300 μm/s`), `RMS = 0.016–0.046 nm` | `16 μm, 80 Hz`: **`99.51–99.87%`** PSD drop (`100–320 μm/s`), `RMS = 0.014–0.038 nm` | Breaks the steady speed dilemma: eliminates viscoelastic ripples inside the slow/intermediate Evaporative window while preserving aligned single-crystal ribbons (`N = 39–85`) |

### Dynamic Speed-Regime & Slow Thick-Film Stage-Oscillation Animations (`anim_s1`–`anim_s4`, Decoded `.gif` & `.mp4`)

1. **`C8-BTBT : PS / CB` Four-Regime Coating-Velocity Evolution (`U = 100` Evaporative `35.2 nm` Ribbons $\to$ `300` Optimal `13.4 nm` $\to$ `1,000` Transition Minimum `8.1 nm` $\to$ `3,500 μm/s` Landau–Levich `12.0 nm` Isotropic Grains, Exact `2:3`, [`MP4`](speed_thickness_and_ripple_regimes/animations/anim_s1_c8_speed_regimes_evap_to_landau_levich_2to3.mp4))**:
   ![C8 Speed Regimes Animation](speed_thickness_and_ripple_regimes/animations/anim_s1_c8_speed_regimes_evap_to_landau_levich_2to3.gif)
2. **`TIPS-Pentacene : PS / Toluene` Four-Regime Coating-Velocity Evolution (`U = 100` Evaporative `39.0 nm` Brickwork Ribbons $\to$ `320` Optimal `13.7 nm` $\to$ `1,000` Near-Minimum `7.8 nm` $\to$ `3,500 μm/s` Landau–Levich `10.4 nm` Isotropic Grains, Exact `2:3`, [`MP4`](speed_thickness_and_ripple_regimes/animations/anim_s2_tips_speed_regimes_evap_to_landau_levich_2to3.mp4))**:
   ![TIPS Speed Regimes Animation](speed_thickness_and_ripple_regimes/animations/anim_s2_tips_speed_regimes_evap_to_landau_levich_2to3.gif)
3. **`C8-BTBT : PS / CB` Slow Thick-Film Evaporative Regime (`U = 100 μm/s`, `35.2 nm` Bilayer) Steady Periodic Ripples vs `14 μm / 80 Hz` Stage Oscillation (`99.37%` PSD Drop, Exact `2:3`, [`MP4`](speed_thickness_and_ripple_regimes/animations/anim_s3_c8_slow_U100_thick_ripples_vs_stage_osc_2to3.mp4))**:
   ![C8 Slow U100 Thick Ripples vs Stage Oscillation](speed_thickness_and_ripple_regimes/animations/anim_s3_c8_slow_U100_thick_ripples_vs_stage_osc_2to3.gif)
4. **`TIPS-Pentacene : PS / Toluene` Slow Thick-Film Evaporative Regime (`U = 100 μm/s`, `39.0 nm` Bilayer) Steady Periodic Ripples vs `16 μm / 80 Hz` Stage Oscillation (`99.66%` PSD Drop, Exact `2:3`, [`MP4`](speed_thickness_and_ripple_regimes/animations/anim_s4_tips_slow_U100_thick_ripples_vs_stage_osc_2to3.mp4))**:
   ![TIPS Slow U100 Thick Ripples vs Stage Oscillation](speed_thickness_and_ripple_regimes/animations/anim_s4_tips_slow_U100_thick_ripples_vs_stage_osc_2to3.gif)

### Speed–Thickness–Ripple Figure 1 — Michels V-Shaped Film-Thickness Law (`U⁻¹ → U* → Ca²ᐟ³`), Bilayer Partitioning, Free-Surface Blade-Reservoir Pullout & Nucleation Surge
![Speed Figure 1 Michels V-Curve and Landau-Levich Hydrodynamics](speed_thickness_and_ripple_regimes/figures/speed_fig1_michels_v_curve_thickness_and_landau_levich_hydrodynamics.png)

### Speed–Thickness–Ripple Figure 2 — Exact `2:3` (`200 × 300 μm`) Pure-Malus POM Gallery Across Evaporative Ribbons, `U*` Transition Domains & Landau–Levich Polycrystals (`C8-BTBT` & `TIPS-Pentacene`)
![Speed Figure 2 C8 and TIPS Morphology Transition Across Speeds](speed_thickness_and_ripple_regimes/figures/speed_fig2_c8_and_tips_morphology_transition_across_speeds_2to3.png)

### Speed–Thickness–Ripple Figure 3 — Exact `2:3` (`200 × 300 μm`) Coating-Speed Evolution of Viscoelastic Meniscus Periodic Ripples (`U = 60` to `1,000 μm/s`)
![Speed Figure 3 Coating Speed Effect on Viscoelastic Ripples](speed_thickness_and_ripple_regimes/figures/speed_fig3_coating_speed_effect_on_viscoelastic_ripples_2to3.png)

### Speed–Thickness–Ripple Figure 4 — Ripple PSD Speed Scaling, Intrinsic vs `80 Hz` Shear-Thinning, Grain-vs-Ripple Pareto Frontier & Slow Thick-Film (`U = 100 μm/s`) Ripple Elimination
![Speed Figure 4 Speed Ripple Phase Diagram and Stage Oscillation Window](speed_thickness_and_ripple_regimes/figures/speed_fig4_speed_ripple_phase_diagram_and_stage_oscillation_window.png)

---

## Repository Structure

```text
.
├── MULTISCALE_CLOSURE_REPORT.md          # Phase I (Organic C8-BTBT:PS) synthesis report
├── environment.yml                       # Conda environment (OpenMM 8.2 + OpenFF 2.1 + PyMBAR)
├── common/
│   ├── openmm_templater.py               # Pure-OpenMM C++/XML molecular system tiler
│   └── audit_figure_collisions.py        # Rendered PDF vector/text collision auditor
├── stage0_topologies/ .. stage4_upscaling/               # Phase I: C8-BTBT : PS : CB (m = 2)
├── common/pom_stokes_renderer.py                         # Continuous diffuse-interface Stokes POM & true-aspect renderer
├── moose_viscoelastic_osc_app/                           # Standalone native MOOSE C++ viscoelastic meniscus & stage-oscillation solver
│   ├── Makefile
│   ├── include/kernels/CoatingFV.h
│   └── src/kernels/CoatingFV.C
├── viscoelastic_ripples_and_stage_oscillation/           # 17-run C8-BTBT:PS/CB 200x300 um (2:3, n=3) & 4.0 mm2 (1:1) viscoelastic ripple & stage-oscillation suite
│   ├── LITERATURE_AND_VISCOELASTIC_THEORY.md
│   ├── QA_NOTES.md
│   ├── run_viscoelastic_oscillation_suite.py
│   ├── render_viscoelastic_oscillation_animations.py
│   ├── plot_viscoelastic_oscillation_figures.py
│   ├── animations/                       # 4 decoded .gif + .mp4 true-aspect ripple-elimination animations
│   ├── figures/                          # osc_fig1..4 (.svg, .pdf, 600-dpi .png & LZW .tiff)
│   └── MD_Viscoelastic_Ripples_Stage_Oscillation_and_4mm2_Flow.ipynb
├── tips_viscoelastic_ripples_and_stage_oscillation/      # 17-run TIPS-Pentacene:PS/Toluene (45 C) 200x300 um (2:3, n=3) & 4.0 mm2 (1:1) stage-oscillation generalization
│   ├── LITERATURE_AND_TIPS_VISCOELASTIC_THEORY.md
│   ├── QA_NOTES.md
│   ├── run_tips_viscoelastic_oscillation_suite.py
│   ├── render_tips_viscoelastic_oscillation_animations.py
│   ├── plot_tips_viscoelastic_oscillation_figures.py
│   ├── animations/                       # 4 decoded .gif + .mp4 true-aspect brickwork ripple-elimination animations
│   ├── figures/                          # tips_osc_fig1..4 (.svg, .pdf, 600-dpi .png & LZW .tiff)
│   └── MD_TIPS_Pentacene_PS_Viscoelastic_Ripples_and_Stage_Oscillation.ipynb
├── speed_thickness_and_ripple_regimes/                   # 34-run C8 & TIPS U = 60-5,000 um/s Michels V-curve thickness, LL pullout & ripple/stage-oscillation suite
│   ├── THEORY_MICHELS2021_SPEED_THICKNESS_AND_RIPPLES.md
│   ├── QA_NOTES.md
│   ├── run_speed_thickness_ripple_suite.py
│   ├── render_speed_thickness_ripple_animations.py
│   ├── plot_speed_thickness_ripple_figures.py
│   ├── animations/                       # 4 decoded .gif + .mp4 speed-regime & U=100 stage-oscillation animations
│   ├── figures/                          # speed_fig1..4 (.svg, .pdf, 600-dpi .png & LZW .tiff)
│   └── MD_Coating_Speed_Film_Thickness_Michels2021_and_Viscoelastic_Ripples.ipynb
├── wide_mm2_and_tips_expansion/                          # 26-run 1-4 mm2, 2:3 fine-grid multi-seed/window & TIPS/5-family suite
│   ├── MODEL_AND_EXPANSION_THEORY.md
│   ├── QA_NOTES.md
│   ├── run_wide_and_expansion_suite.py
│   ├── render_wide_and_expansion_animations.py
│   ├── plot_wide_and_expansion_figures.py
│   ├── animations/                       # 7 decoded .gif + .mp4 true-aspect expansion animations
│   ├── figures/                          # wide_fig1..5 (.svg, .pdf, 600-dpi .png)
│   └── MD_Wide_MM2_and_TIPS_Expansion.ipynb
├── c8_btbt_oct2026_animations_and_ps_separation/         # Native MOOSE (2026-10) 6 animations & PS-bottom/C8-top POM suite
│   ├── MODEL_AND_DERIVATION.md
│   ├── QA_NOTES.md
│   ├── run_oct2026_suite.py
│   ├── render_oct2026_animations.py
│   ├── plot_oct2026_figures.py
│   ├── animations/                       # 6 decoded .gif + .mp4 crystal-growth & PS-separation animations
│   ├── figures/                          # oct_fig1..5 (.svg, .pdf, 600-dpi .png)
│   └── MD_C8_BTBT_Oct2026_Animations_and_PS_Separation.ipynb
├── c8_btbt_pom_ps_revalidation/                          # Analytical v16->v17->v18 PS-bottom/C8-top & 4-POM parameter sweep
├── perovskite_unification/                               # Phase II: MAPbI3 in DMF/DMSO/GBL (m = 4)
│   ├── ORGANIC_INORGANIC_UNIFICATION_REPORT.md
│   └── p0_topologies/ .. p4_perovskite_closure/
└── atlas_expansion/                                      # Phase III: 6-Family Expansion (m = 2, 4, 6)
    ├── SIX_FAMILY_ATLAS_EXPANSION_REPORT.md
    ├── six_family_master_atlas.json
    ├── build_expansion_notebooks.py
    ├── e0_topologies/                    # TOL, TIPS_PENT, CS/BR/ZN/OAC_ECC, ME2, MEA + EXAFS check
    ├── e1_multisolvent_transport/        # Bulk NPT/NVE TCAF, LJPME slabs & precursor diffusivities
    ├── e2_interfacial_chelation_pmf/     # 351-window coordination, Zn-MEA chelation & SiO2 PMFs
    ├── e3_clustering_and_shear/          # Brickwork/acetate-bridge assembly & grooved Couette NEMD
    └── e4_six_family_closure/            # Zero-tuning MOOSE v17/v19 6-family grand unification
```

---

## Reproducing All Suites

```bash
conda env create -f environment.yml
conda activate md-multiscale-coating

# === Phase I: C8-BTBT : PS : Chlorobenzene (m = 2, Stages 0-4 & 126-run v16->v17->v18 POM/PS Suite) ===
python stage0_topologies/build_topologies.py
python stage1_bulk_transport/run_stage1_suite.py && python stage1_bulk_transport/plot_stage1_figures.py
python stage2_interfacial_pmf/run_stage2_umbrella.py && python stage2_interfacial_pmf/plot_stage2_figures.py
python stage3_cluster_shear/run_stage3_cluster_shear.py && python stage3_cluster_shear/plot_stage3_figures.py
python stage4_upscaling/run_stage4_closure.py && python stage4_upscaling/plot_stage4_figures.py
python c8_btbt_oct2026_animations_and_ps_separation/run_oct2026_suite.py && python c8_btbt_oct2026_animations_and_ps_separation/render_oct2026_animations.py && python c8_btbt_oct2026_animations_and_ps_separation/plot_oct2026_figures.py
python wide_mm2_and_tips_expansion/run_wide_and_expansion_suite.py && python wide_mm2_and_tips_expansion/render_wide_and_expansion_animations.py && python wide_mm2_and_tips_expansion/plot_wide_and_expansion_figures.py
python viscoelastic_ripples_and_stage_oscillation/run_viscoelastic_oscillation_suite.py && python viscoelastic_ripples_and_stage_oscillation/render_viscoelastic_oscillation_animations.py && python viscoelastic_ripples_and_stage_oscillation/plot_viscoelastic_oscillation_figures.py
python tips_viscoelastic_ripples_and_stage_oscillation/run_tips_viscoelastic_oscillation_suite.py && python tips_viscoelastic_ripples_and_stage_oscillation/render_tips_viscoelastic_oscillation_animations.py && python tips_viscoelastic_ripples_and_stage_oscillation/plot_tips_viscoelastic_oscillation_figures.py
python speed_thickness_and_ripple_regimes/run_speed_thickness_ripple_suite.py && python speed_thickness_and_ripple_regimes/render_speed_thickness_ripple_animations.py && python speed_thickness_and_ripple_regimes/plot_speed_thickness_ripple_figures.py

# === Phase II: MAPbI3 in DMF / DMSO / GBL (m = 4, Stages P0-P4) ===
python perovskite_unification/p0_topologies/build_perovskite_topologies.py
python perovskite_unification/p1_cosolvent_transport/run_p1_cosolvent_suite.py && python perovskite_unification/p1_cosolvent_transport/plot_p1_figures.py
python perovskite_unification/p2_adduct_interfacial_pmf/run_p2_adduct_umbrella.py && python perovskite_unification/p2_adduct_interfacial_pmf/plot_p2_figures.py
python perovskite_unification/p3_iodoplumbate_shear/run_p3_iodoplumbate_shear.py && python perovskite_unification/p3_iodoplumbate_shear/plot_p3_figures.py
python perovskite_unification/p4_perovskite_closure/run_p4_perovskite_closure.py && python perovskite_unification/p4_perovskite_closure/plot_p4_figures.py
python perovskite_unification/build_perovskite_notebooks.py --execute

# === Phase III: TIPS-Pentacene/Toluene, CsPbBr3/DMSO & ZnO Sol-Gel/2-ME+MEA (m = 2, 4, 6, Stages E0-E4) ===
python atlas_expansion/e0_topologies/build_expansion_topologies.py
python atlas_expansion/e1_multisolvent_transport/run_e1_transport_suite.py && python atlas_expansion/e1_multisolvent_transport/plot_e1_figures.py
python atlas_expansion/e2_interfacial_chelation_pmf/run_e2_pmf_suite.py && python atlas_expansion/e2_interfacial_chelation_pmf/plot_e2_figures.py
python atlas_expansion/e3_clustering_and_shear/run_e3_cluster_shear_suite.py && python atlas_expansion/e3_clustering_and_shear/plot_e3_figures.py
python atlas_expansion/e4_six_family_closure/run_e4_six_family_closure.py && python atlas_expansion/e4_six_family_closure/plot_e4_figures.py
python atlas_expansion/build_expansion_notebooks.py --execute
```
