# Parameter-Free Atomistic-to-Continuum Multiscale Closure for Solution-Sheared Single-Crystal Thin Films

**All-Atom Explicit-Solvent GPU Molecular Dynamics (`OpenMM 8.2 CUDA` + `OpenFF 2.1.0` + `AM1-BCC` + `Interface-FF SiO₂`) $\longrightarrow$ Zero-Tuning Phase-Field & Cahn–Hilliard Continuum Closure (`MOOSE v17 & v19`)**

---

## Overview

This repository contains the complete code, quantum-charge molecular & periodic surface topologies, statistical-mechanical post-processing pipelines, publication figures, executed Jupyter notebooks, and continuum verification decks for **parameter-free multiscale closure** of `C8-BTBT + Polystyrene (PS) + Chlorobenzene (CB)` solution shearing across hydrophilic $\mathrm{O_2}$-plasma (`≡Si–OH`) and hydrophobic methylated (`≡Si–OCH₃`) $\mathrm{SiO_2}$ substrates (`> 225 ns` cumulative explicit-solvent `PME`/`LJPME` trajectories across `318` GPU MD simulations on `NVIDIA GeForce RTX 4090` + `16` continuum validation runs).

Companion continuum solver repository: [`chengtaili/single-crystal-blade-coating`](https://github.com/chengtaili/single-crystal-blade-coating).

---

## Multiscale Architecture & Visual Highlights

### Stage 1 — Bulk Chlorobenzene, `LJPME` Surface Tension & Yeh–Hummer / Zimm Transport
![Stage 1 Bulk and Zimm Scaling](stage1_bulk_transport/figures/md_stage1_bulk_and_zimm.png)

### Stage 2 — Multi-Replica Umbrella Sampling (`288` Windows) & Macromolecular Wetting Closure
![Stage 2 Interfacial PMFs](stage2_interfacial_pmf/figures/md_stage2_interfacial_pmfs.png)

### Stage 3 — Supersaturated `C8-BTBT` Herringbone Pre-Nucleation & Explicit-Wall Couette Shear
![Stage 3 Clusters and Shear](stage3_cluster_shear/figures/md_stage3_clusters_and_shear.png)

### Stage 4 — Zero-Tuning Atomistic-to-Continuum Closure (`MD -> MOOSE v17 & v19`)
![Stage 4 Zero-Tuning Closure](stage4_upscaling/figures/md_stage4_zero_tuning_closure.png)

---

## Summary of First-Principles MD vs Continuum Parameters (`T = 40 °C`)

| Parameter | Physical Meaning | Prior / Exp. | Zero-Tuning MD Output | Atomistic Source |
| :--- | :--- | :---: | :---: | :--- |
| $\rho_{\mathrm{CB}}(40\,^\circ\mathrm{C})$ | Liquid chlorobenzene density | $1.0848\,\mathrm{g/cm^3}$ (Exp.) | **`1.0912 ± 0.0002 g/cm³`** (`+0.59%`) | Stage 1A `512 CB` `NPT` |
| $\Delta H_{\mathrm{vap}} / R$ | Vaporization enthalpy scale | $4950\,\mathrm{K}$ | **`4971.3 K`** (`41.33 kJ/mol`) | Stage 1A liquid/gas $\langle U \rangle + RT$ |
| $\gamma_{\mathrm{LV}}(40\,^\circ\mathrm{C})$ | Liquid–vapor surface tension | $31.21\,\mathrm{mN/m}$ (Exp.) | **`29.53 ± 1.95 mN/m`** (`-5.4%`) | Stage 1A exact `LJPME` Kirkwood–Buff |
| $D_{\mathrm{C8}}(40\,^\circ\mathrm{C})$ | Infinite-dilution `C8-BTBT` diffusivity | $400\,\mathrm{\mu m^2/s}$ | **`614.7 ± 218.8 μm²/s`** | Stage 1B Yeh–Hummer + $\eta_0$ calibration |
| $D_{\mathrm{PS}}(192\,\mathrm{kDa})$ | Dilute `PS-192k` coil diffusivity | $25.0\,\mathrm{\mu m^2/s}$ | **`19.79 ± 3.39 μm²/s`** ($R_g = 11.97\,\mathrm{nm}$) | Stage 1B sub-Kuhn-to-Zimm ($\nu = 0.588$) |
| $\alpha_B$ | Evaporative crowding damping exponent | $6.0$ | **`6.225`** | Stage 1C concentrated mixture MSD |
| $w_{\mathrm{top}}$ | Top meniscus `C8 > PS` coupling | $+2.50\,k_B T$ | **`+2.210 kBT`** | Stage 2A SAW reflection + homeotropic `C8` |
| $w_{\mathrm{sub}}(\equiv\mathrm{Si{-}OH})$ | $\mathrm{O_2}$-plasma `SiO₂` `PS > C8` coupling | $+2.50\,k_B T$ | **`+1.733 kBT`** (`PS-5` olig.: **`-0.247 kBT`**) | Stage 2B multi-Kuhn train vs `(001)` stack |
| $w_{\mathrm{sub}}(\equiv\mathrm{Si{-}OCH_3})$ | Methylated `SiO₂` control coupling | — | **`+0.335 kBT`** ($S_{\mathrm{spread}} = -9.0\,\mathrm{mN/m}$) | Stage 2B silanol loss + alkane dispersion |
| $\ell_w$ | Mesoscopic polymer wall range | $3.50\,\mathrm{nm}$ | **`3.591 nm`** ($0.30\,R_g^{\mathrm{MD}}$) | Stage 1B/2 coil depletion correlation scale |
| $r_p,\, \beta_{\mathrm{Jeffery}}$ | Herringbone oligomer shape factor | $3.20,\, 0.822$ | **`2.29 ± 0.07, 0.680`** ($f_{\mathrm{oli}} = 19.2\%$) | Stage 3A supersaturated gyration tensor |
| $D_r(R=75\,\mathrm{nm})$ | Sub-critical platelet rotational $D_r$ | $35.0\,\mathrm{s^{-1}}$ | **`61.6 s⁻¹`** ($R_{\mathrm{Pe=1}} = 55.8\,\mathrm{nm}$) | Stage 3A $\tau_{2,\mathrm{oli}}$ + Perrin $R^{-3}$ bridge |

---

## Repository Structure

```text
.
├── MULTISCALE_CLOSURE_REPORT.md      # Full cross-scale synthesis & discovery report
├── environment.yml                   # Conda environment specification (OpenMM 8.2 + OpenFF + PyMBAR)
├── common/
│   └── openmm_templater.py           # Pure-OpenMM C++/XML molecular tiler (zero-segfault fast assembly)
├── stage0_topologies/                # AM1-BCC (sqm + NAGL ELF10) molecules & periodic Interface-FF SiO2 slabs
├── stage1_bulk_transport/            # Bulk CB, NVE TCAF viscosity, LJPME surface tension, Yeh-Hummer & Zimm D(N)
├── stage2_interfacial_pmf/           # 288-window (6 x 3 x 16) umbrella sampling & Gaussian-kernel PyMBAR/UI PMFs
├── stage3_cluster_shear/             # Supersaturated C8-BTBT herringbone oligomerization & Couette shear NEMD
└── stage4_upscaling/                 # Zero-tuning MOOSE v17 (1D bilayer) & v19 (200x100 um 2D POM) closure
```

---

## Reproducing the Workflow

```bash
conda env create -f environment.yml
conda activate md-multiscale-coating

# Stage 0: Build & validate AM1-BCC topologies and periodic SiO2 slabs
python stage0_topologies/build_topologies.py

# Stage 1: Bulk chlorobenzene, LJPME surface tension & Yeh-Hummer / Zimm transport
python stage1_bulk_transport/run_stage1_suite.py
python stage1_bulk_transport/plot_stage1_figures.py

# Stage 2: Multi-replica interfacial umbrella sampling & PyMBAR / UI PMFs
python stage2_interfacial_pmf/run_stage2_umbrella.py
python stage2_interfacial_pmf/plot_stage2_figures.py

# Stage 3: Supersaturated C8-BTBT self-assembly & explicit-wall Couette shear NEMD
python stage3_cluster_shear/run_stage3_cluster_shear.py
python stage3_cluster_shear/plot_stage3_figures.py

# Stage 4: Parameter-free MOOSE v17 & v19 continuum closure
python stage4_upscaling/run_stage4_closure.py
python stage4_upscaling/plot_stage4_figures.py
```
