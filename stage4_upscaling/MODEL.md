# Stage 4 Zero-Tuning Atomistic-to-Continuum Closure Model (`MD -> MOOSE v17 & v19`)

## 1. Parameter-Free Cross-Scale Closure Protocol

Every microscopic transport, interfacial thermodynamic, and pre-nucleation shear parameter in the sealed continuum solvers `coating_stratified_z_v17` (`SHA-256: 69c500243fbc...`) and `coating_universal_v19` (`SHA-256: 0f619939578a...`) is replaced directly by the statistical-mechanical outputs of Stages 1–3 (`OpenFF 2.1.0 + AM1-BCC + Interface-FF SiO₂`) with **zero phenomenological fitting**:

| Continuum Parameter | Physical Meaning | Prior Value | Atomistic MD Source |
| :--- | :--- | :---: | :--- |
| $\Delta H_{\mathrm{vap}} / R$ | Chlorobenzene vaporization enthalpy | $4950\,\mathrm{K}$ | Stage 1A `NPT` + gas $\langle U \rangle$ at $40\,^\circ\mathrm{C}$ |
| $D_{\mathrm{C8}}(40\,^\circ\mathrm{C})$ | Infinite-dilution `C8-BTBT` diffusivity | $400\,\mathrm{\mu m^2/s}$ | Stage 1B Yeh–Hummer + $\eta$-calibrated MSD |
| $D_{\mathrm{PS}}(M_w=192\mathrm{k})$ | Unentangled dilute `PS` diffusivity | $25\,\mathrm{\mu m^2/s}$ | Stage 1B Zimm scaling $D_1 N^{-\nu_D}$ ($N=1843.5$) |
| $w_{\mathrm{top}}$ | Top meniscus `C8-BTBT > PS` selectivity | $2.50\,k_B T$ | Stage 2A `CB–Vacuum` MBAR PMF |
| $w_{\mathrm{sub}}(\mathrm{OH})$ | $\mathrm{O_2}$-plasma `≡Si–OH` `PS > C8` selectivity | $2.50\,k_B T$ | Stage 2B hydrophilic `SiO₂` MBAR PMF |
| $w_{\mathrm{sub}}(\mathrm{Me})$ | Methylated `≡Si–OCH₃` `PS > C8` selectivity | — | Stage 2B hydrophobic `SiO₂` control PMF |
| $r_p$ | Pre-nucleation oligomer aspect ratio | $3.20$ | Stage 3A supersaturated cluster gyration tensor |
| $D_r(R_{\mathrm{meso}})$ | Nascent platelet rotational diffusivity | $35.0\,\mathrm{s^{-1}}$ | Stage 3A $D_{r,\mathrm{oli}}^{\mathrm{MD}}$ + Perrin $R^{-3}$ bridge |

---

## 2. Immutable Archive Guarantee

Both MOOSE executables are invoked strictly in read-only mode with all generated `.i` decks, `.csv` diagnostics, and `.e` Exodus spatial fields written exclusively inside `/home/bm/opt/md-multiscale-coating/stage4_upscaling/runs/`. Exact SHA-256 binary hashes and clean `git status` of `/home/bm/opt/moose-coating` are verified before and after execution.
