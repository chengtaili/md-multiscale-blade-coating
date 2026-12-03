# Parameter-Free Atomistic-to-Continuum Grand Unification for Solution-Sheared Single-Crystal Thin Films

**All-Atom Explicit-Solvent GPU Molecular Dynamics (`OpenMM 8.2 CUDA` + `OpenFF 2.1.0` + `AM1-BCC` + `ECC` + `Interface-FF SiO₂`) $\longrightarrow$ Zero-Tuning Phase-Field & Cahn–Hilliard Continuum Closure (`MOOSE v17 & v19`)**

---

## Overview

This repository contains the complete code, quantum-charge molecular & periodic surface topologies, statistical-mechanical post-processing pipelines, publication-grade figures, live-executed Jupyter notebooks, and zero-tuning continuum verification decks unifying **both** major classes of solution-sheared single-crystal thin films (`> 630` explicit-solvent GPU MD runs & `> 450 ns` cumulative `PME`/`LJPME` trajectories on `NVIDIA GeForce RTX 4090` + `27` `MOOSE v17/v19` continuum runs):

1. **Phase I — Organic Small-Molecule / Polymer Blend Archetype (`C8-BTBT : PS : Chlorobenzene` on `≡Si–OH` vs `≡Si–OCH₃` `SiO₂`, `Stages 0–4`)**:
   - Explains vertical polymer-dielectric self-stratification (`PS-192k` `92.6%` bottom purity vs oligomeric `PS-5` surface-skinning inversion) and flat-blade `m = 2` shear alignment ($r_p = 2.29, \beta_{\mathrm{Jeffery}} = 0.680 \implies S_{2x} = +0.881$ at $U = 200\,\mathrm{\mu m/s}$).
   - Detailed synthesis: [`MULTISCALE_CLOSURE_REPORT.md`](MULTISCALE_CLOSURE_REPORT.md).
2. **Phase II — Hybrid Halide Perovskite Archetype (`MAPbI₃` in `DMF`, `DMSO`, `4:1 DMF:DMSO`, and `GBL` on `≡Si–OH` vs `≡Si–OCH₃` `SiO₂`, `Stages P0–P4`)**:
   - Explains competitive `Pb²⁺···O=S(DMSO)` inner-sphere adduct trapping ($\Delta G_{\mathrm{desolv}}^\ddagger$: `DMSO 16.9 > DMF 15.7 > GBL 12.9 kJ/mol`; 3-site octahedral $E_{\mathrm{adduct}}/R = 6085\,\mathrm{K}$ vs `6200 K` prior, `-1.9%`), why near-isotropic `[Pb(solv/I)₆]` octahedra ($r_p = 1.15, \beta_{\mathrm{Jeffery}} = 0.139$) resist flat-blade shear ($\Delta S_{2x} = -0.010$), and how hot-casting (`≥ 100 °C`, `2.3–2.7×` pinhole suppression) + a `40 μm` lyophilic/lyophobic geometric necking microchannel select **1 single-crystal domain (`nucleated_grains == 1, |S4,dom| == 1.000`)**.
   - Detailed synthesis: [`perovskite_unification/ORGANIC_INORGANIC_UNIFICATION_REPORT.md`](perovskite_unification/ORGANIC_INORGANIC_UNIFICATION_REPORT.md).

Companion continuum solver repository: [`chengtaili/single-crystal-blade-coating`](https://github.com/chengtaili/single-crystal-blade-coating).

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

## Phase II Visual Highlights — Hybrid Perovskite `MAPbI₃` Unification (`m = 4`)

### Stage P1 — Cosolvent Thermodynamics, Exact `LJPME` Meniscus Tension & Solvated `Pb` Transport
![Stage P1 Cosolvent and Transport](perovskite_unification/p1_cosolvent_transport/figures/md_p1_cosolvent_and_transport.png)

### Stage P2 — `288`-Window Inner-Sphere Adduct Desolvation & `SiO₂` Wetting PMFs
![Stage P2 Adduct and SiO2 PMFs](perovskite_unification/p2_adduct_interfacial_pmf/figures/md_p2_adduct_and_sio2_pmfs.png)

### Stage P3 — Concentrated Iodoplumbate Coordination & Profile-Unbiased Couette Shear NEMD
![Stage P3 Iodoplumbate and Shear](perovskite_unification/p3_iodoplumbate_shear/figures/md_p3_iodoplumbate_and_shear.png)

### Stage P4 — Zero-Tuning Perovskite Closure (`MOOSE v19`) & Organic–Inorganic Grand Unification
![Stage P4 Perovskite and Unification](perovskite_unification/p4_perovskite_closure/figures/md_p4_perovskite_and_unification.png)

---

## First-Principles MD vs Continuum Closure Summary

| System / Parameter | Physical Meaning | Prior / Exp. | Zero-Tuning MD Output | Atomistic Source |
| :--- | :--- | :---: | :---: | :--- |
| **Organic `CB`** $\Delta H_{\mathrm{vap}}/R$ | Vaporization enthalpy scale (`40 °C`) | $4950\,\mathrm{K}$ | **`4971.3 K`** (`+0.59%` $\rho$) | Stage 1A `512 CB` `NPT` |
| **Organic** $D_{\mathrm{C8}}, D_{\mathrm{PS,192k}}$ | Solute & polymer coil diffusivities | $400,\, 25\,\mathrm{\mu m^2/s}$ | **`614.7, 19.79 μm²/s`** | Stage 1B Yeh–Hummer + Zimm |
| **Organic** $w_{\mathrm{top}}, w_{\mathrm{sub,OH}}$ | Bilayer stratification couplings | $+2.50, +2.50\,k_B T$ | **`+2.210, +1.733 kBT`** | Stage 2 `288`-window `PyMBAR` |
| **Organic** $r_p, \beta_{\mathrm{Jeffery}}$ | Herringbone oligomer anisotropy | $3.20, 0.822$ | **`2.29 ± 0.07, 0.680`** | Stage 3A gyration tensor |
| **Perovskite** $\gamma_{\mathrm{LV}}(\mathrm{DMSO}, 55\,^\circ\mathrm{C})$ | Liquid–vapor surface tension | $39.4\,\mathrm{mN/m}$ (Exp.) | **`39.38 ± 2.18 mN/m`** (`-0.05%`) | Stage P1B exact `LJPME` |
| **Perovskite** $D_{\mathrm{Pb}}^{\mathrm{cal}}(55 \to 100\,^\circ\mathrm{C})$ | `MAPbI₃` diffusivity (`4:1 DMF:DMSO`) | $400\,\mathrm{\mu m^2/s}$ | **`694.2 → 1025.5 μm²/s`** | Stage P1C Yeh–Hummer + $\eta$-cal |
| **Perovskite** $E_{\mathrm{adduct}}/R$ (`DMSO`) | 3-site `[PbI₃(DMSO)₃]⁻` release scale | $6200\,\mathrm{K}$ | **`6084.9 K`** (`-1.9%`) | Stage P2A `288`-window `PyMBAR` |
| **Perovskite** $\Delta W_{\mathrm{SiO_2}}(\mathrm{OH - Me})$ | Hydrophilic vs hydrophobic `SiO₂` | — | **`-1.651 kBT`** (`-0.32` vs `+1.33`) | Stage P2B `SiO₂` umbrella PMFs |
| **Perovskite** $r_p, \beta_{\mathrm{Jeffery}}$ | Octahedral `[Pb(solv/I)₆]` shape | $1.04, 0.039$ | **`1.15 ± 0.00, 0.139`** | Stage P3A concentrated assembly |
| **Perovskite** $\Delta S_{2x}$ (Couette `20 ns⁻¹`) | Shear-induced nematic gain | $\sim 0$ | **`-0.010`** (vs **`+0.403`** `C8-BTBT`) | Stage P3B grooved Couette NEMD |

---

## Repository Structure

```text
.
├── MULTISCALE_CLOSURE_REPORT.md          # Phase I (Organic C8-BTBT:PS) synthesis report
├── environment.yml                       # Conda environment (OpenMM 8.2 + OpenFF 2.1 + PyMBAR)
├── common/
│   ├── openmm_templater.py               # Pure-OpenMM C++/XML molecular system tiler
│   └── audit_figure_collisions.py        # Rendered PDF vector/text collision auditor
├── stage0_topologies/                    # Phase I: CB, C8-BTBT, PS-5/10/20 & Interface-FF SiO2
├── stage1_bulk_transport/                # Phase I: Bulk CB, NVE viscosity, LJPME gamma & Zimm D(N)
├── stage2_interfacial_pmf/               # Phase I: 288-window umbrella sampling & wetting closure
├── stage3_cluster_shear/                 # Phase I: C8-BTBT herringbone oligomers & Couette NEMD
├── stage4_upscaling/                     # Phase I: Zero-tuning MOOSE v17 & v19 organic closure
└── perovskite_unification/               # Phase II: Hybrid Halide Perovskite Unification (m = 4)
    ├── ORGANIC_INORGANIC_UNIFICATION_REPORT.md
    ├── build_perovskite_notebooks.py
    ├── p0_topologies/                    # DMF, DMSO, GBL, MA_ECC, PB_ECC, I_ECC + EXAFS check
    ├── p1_cosolvent_transport/           # Cosolvent NPT/NVE, LJPME slabs & MAPbI3 diffusivity
    ├── p2_adduct_interfacial_pmf/        # 288-window radial ligand-exchange & SiO2 substrate PMFs
    ├── p3_iodoplumbate_shear/            # Concentrated [Pb(solv/I)6] clustering & Couette NEMD
    └── p4_perovskite_closure/            # Zero-tuning MOOSE v19 pinhole, ITC & 40-um necking closure
```

---

## Reproducing Both Phases

```bash
conda env create -f environment.yml
conda activate md-multiscale-coating

# === Phase I: Organic Semiconductor / Polymer Blend (Stages 0-4) ===
python stage0_topologies/build_topologies.py
python stage1_bulk_transport/run_stage1_suite.py && python stage1_bulk_transport/plot_stage1_figures.py
python stage2_interfacial_pmf/run_stage2_umbrella.py && python stage2_interfacial_pmf/plot_stage2_figures.py
python stage3_cluster_shear/run_stage3_cluster_shear.py && python stage3_cluster_shear/plot_stage3_figures.py
python stage4_upscaling/run_stage4_closure.py && python stage4_upscaling/plot_stage4_figures.py

# === Phase II: Halide Perovskite Unification (Stages P0-P4) ===
python perovskite_unification/p0_topologies/build_perovskite_topologies.py
python perovskite_unification/p1_cosolvent_transport/run_p1_cosolvent_suite.py && python perovskite_unification/p1_cosolvent_transport/plot_p1_figures.py
python perovskite_unification/p2_adduct_interfacial_pmf/run_p2_adduct_umbrella.py && python perovskite_unification/p2_adduct_interfacial_pmf/plot_p2_figures.py
python perovskite_unification/p3_iodoplumbate_shear/run_p3_iodoplumbate_shear.py && python perovskite_unification/p3_iodoplumbate_shear/plot_p3_figures.py
python perovskite_unification/p4_perovskite_closure/run_p4_perovskite_closure.py && python perovskite_unification/p4_perovskite_closure/plot_p4_figures.py
python perovskite_unification/build_perovskite_notebooks.py --execute
```
