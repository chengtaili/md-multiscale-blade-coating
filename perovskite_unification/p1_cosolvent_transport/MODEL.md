# Stage P1 Perovskite Cosolvent Thermodynamics, LJPME Surface Tension & Solvated `Pb` Transport

## 1. Multicomponent Cosolvent Bulk Thermodynamics & NVE TCAF Viscosity (`P1A`)

For pure `DMF`, pure `DMSO`, pure `GBL`, and the canonical `4:1 DMF:DMSO` cosolvent (`410 DMF + 102 DMSO`) at $T = 55\,^\circ\mathrm{C}$ and $100\,^\circ\mathrm{C}$:

1. **Equilibrium Density & Vaporization Enthalpy**:
   $$\rho(T) = \left\langle \frac{\sum_c N_c M_c}{N_A V(t)} \right\rangle_{NPT}, \qquad \Delta H_{\mathrm{vap}}(T) = \sum_c x_c \langle U_{\mathrm{gas},c}(T) \rangle - \frac{\langle U_{\mathrm{liq}}(T) \rangle}{N_{\mathrm{tot}}} + R T.$$
2. **Multicomponent Microcanonical `NVE` Transverse-Current Viscosity (`Palmer, Phys. Rev. E 1994, 49, 359`)**:
   Using exact mass-weighted molecular center-of-mass transverse momentum currents $\mathbf{J}_\perp(\mathbf{k}, t) = \sum_{m=1}^{N_{\mathrm{tot}}} M_m [\mathbf{V}_m - (\hat{\mathbf{k}}\cdot\mathbf{V}_m)\hat{\mathbf{k}}] e^{i\mathbf{k}\cdot\mathbf{R}_m}$ across $(100), (110), (111), (200)$ wavevector shells ($n = 3$ independent `NVE` trajectories at $\Delta t = 1.0\,\mathrm{fs}$), extrapolated to $k \to 0$.
3. **Force-Field Epistemic Boundary Note**:
   Fixed-charge `OpenFF 2.1.0 + AM1-BCC` reproduces amide (`DMF`) and lactone (`GBL`) liquid densities within $1.5\text{–}3.2\%$, whereas hypervalent sulfoxide (`DMSO`, $\mathrm{R_2S(IV){=}O}$) exhibits the known semiempirical `AM1-BCC` condensed-phase polarization deficit ($\sim -5.8\%$ liquid density offset), making experimental-viscosity calibration essential for quantitative transport upscaling.

---

## 2. Exact `LJPME` Liquid–Vapor Surface Tension & Meniscus Enrichment (`P1B`)

On `512`-molecule elongated liquid–vapor slabs ($L_z = 13.5\,\mathrm{nm}$) with exact **Lennard-Jones Particle-Mesh Ewald (`LJPME`)**, $\gamma_{\mathrm{LV}}(T)$ is evaluated via volume-preserving Test-Area molecular center-of-mass perturbations (`Gloor et al., J. Chem. Phys. 2005`), yielding both the Marangoni slope $-\partial \gamma_{\mathrm{LV}} / \partial T$ of `4:1 DMF:DMSO` and preferential outermost meniscus surface enrichment.

---

## 3. Yeh–Hummer Solvated Iodoplumbate Precursor Diffusivity (`P1C`)

For dilute `MAPbI₃` (`1 Pb_ECC + 3 I_ECC + 1 MA_ECC` in `500` solvent molecules, $n = 3 \times 4.0\,\mathrm{ns}$ ultra-weak $\gamma = 0.01\,\mathrm{ps^{-1}}$ BAOAB trajectories), finite-box periodic hydrodynamic self-interaction is removed via **Yeh & Hummer (`J. Phys. Chem. B 2004`)** and calibrated by $(\eta_{\mathrm{MD}} / \eta_{\mathrm{exp}})$:

$$D_{\mathrm{Pb},\infty}^{\mathrm{MD}} = D_{\mathrm{Pb,PBC}}(L) + \frac{k_B T\,\xi_{\mathrm{EW}}}{6\pi\,\eta_{\mathrm{MD}}(T)\,L}, \qquad D_{\mathrm{Pb}}^{\mathrm{cal}}(T) = D_{\mathrm{Pb},\infty}^{\mathrm{MD}}\left(\frac{\eta_{\mathrm{MD}}(T)}{\eta_{\mathrm{exp}}(T)}\right),$$

yielding the effective Stokes–Einstein hydrodynamic radius $R_h = k_B T / (6\pi \eta_{\mathrm{exp}} D_{\mathrm{Pb}}^{\mathrm{cal}})$ and dynamic first-shell coordination numbers $\langle \mathrm{CN}_{\mathrm{I}} \rangle, \langle \mathrm{CN}_{\mathrm{DMSO}} \rangle, \langle \mathrm{CN}_{\mathrm{DMF}} \rangle, \langle \mathrm{CN}_{\mathrm{GBL}} \rangle$.
