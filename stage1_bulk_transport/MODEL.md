# Stage 1 Atomistic Statistical Mechanics Model & Upscaling Equations

## 1. Force Field & Hamiltonian Specification

- **Organic Force Field**: **OpenFF 2.1.0 ("Sage")** (`openff-2.1.0.offxml`) with Lorentz–Berthelot 12-6 Lennard-Jones combining rules, Particle-Mesh Ewald (`PME`, cutoff $r_c = 0.90\,\mathrm{nm}$, Ewald error tolerance $10^{-4}$), and analytical isotropic long-range dispersion correction (`useDispersionCorrection = True`) in homogeneous `NPT`/`NVE`/`NVT` liquid boxes.
- **Partial Atomic Charges**: Semi-empirical quantum-mechanical **AM1-BCC** (`AmberTools` `sqm`) computed directly on `CB` ($\mathrm{C_6H_5Cl}$), `C8-BTBT` ($\mathrm{C_{30}H_{40}S_2}$, verified against IUPAC `InChIKey = YWIGIVGUASXDPK-UHFFFAOYSA-N`), `PS-5` ($\mathrm{C_{40}H_{42}}$), and `PS-10` ($\mathrm{C_{80}H_{82}}$), with chemically symmetrized repeat-unit charge transfer onto `PS-20` ($\mathrm{C_{160}H_{162}}$, transfer RMSD validated directly against full quantum `AM1-BCC` on `PS-10`).
- **Constraints & Integration**: Bonds involving hydrogen (`HBonds`) constrained via SHAKE/CCMA (`constraintTolerance = 10^-6`), allowing $\Delta t = 2.0\,\mathrm{fs}$ in `NPT`/`NVT` and $\Delta t = 1.0\,\mathrm{fs}$ in microcanonical `NVE`.

---

## 2. Bulk Chlorobenzene Properties ($T = 30, 40, 50, 60\,^\circ\mathrm{C}$)

1. **Equilibrium Density & Vaporization Enthalpy**:
   $$\rho_{\mathrm{CB}}(T) = \left\langle \frac{N_{\mathrm{mol}} M_{\mathrm{CB}}}{N_A V(t)} \right\rangle_{NPT}, \qquad \Delta H_{\mathrm{vap}}(T) = \langle U_{\mathrm{gas}}(T) \rangle - \frac{\langle U_{\mathrm{liq}}(T) \rangle}{N_{\mathrm{mol}}} + R T.$$
2. **Zero-Thermostat-Bias Shear Viscosity via Transverse-Current Autocorrelation (`Palmer, Phys. Rev. E 1994, 49, 359`)**:
   In microcanonical `NVE` trajectories at equilibrium density $\rho_{\mathrm{CB}}(T)$, the molecular transverse momentum Fourier current
   $$\mathbf{J}_\perp(\mathbf{k}, t) = \sum_{m=1}^{N_{\mathrm{mol}}} M_m\left[\mathbf{V}_m(t) - (\hat{\mathbf{k}}\cdot\mathbf{V}_m(t))\hat{\mathbf{k}}\right] e^{i\mathbf{k}\cdot\mathbf{R}_m(t)}$$
   satisfies the exact generalized-hydrodynamics Laplace identity for any arbitrary viscoelastic memory kernel $G(k, t)$:
   $$\eta(k) = \frac{\rho_{\mathrm{CB}}}{k^2 \int_0^\infty \frac{C_\perp(k, t)}{C_\perp(k, 0)}\,dt},$$
   evaluated across cubic wavevector shells $(100), (110), (111), (200)$ and extrapolated to macroscopic $k \to 0$ via $\eta(k)^{-1} = \eta_0^{-1}(1 + \alpha k^2)$.
3. **Liquid–Vapor Interfacial Tension (`Gloor et al., J. Chem. Phys. 2005, 123, 134703` & `LJPME`)**:
   Evaluated on an elongated `512`-molecule slab ($L_z = 14.0\,\mathrm{nm}$) under exact **Lennard-Jones Particle-Mesh Ewald (`LJPME`)** (eliminating inhomogeneous $r^{-6}$ truncation artifacts) via volume-preserving molecular center-of-mass area perturbations $(L_x e^{\pm\delta/2}, L_y e^{\pm\delta/2}, L_z e^{\mp\delta})$:
   $$\gamma_{\mathrm{LV}}(T) = \frac{1}{2 A}\left\langle \left(\frac{\partial U}{\partial \delta}\right)_{N,V} \right\rangle = \frac{L_z}{2}\left\langle P_{zz} - \frac{1}{2}(P_{xx} + P_{yy}) \right\rangle, \qquad \gamma_T = -\frac{\partial \gamma_{\mathrm{LV}}}{\partial T}.$$

---

## 3. Yeh–Hummer Periodic Hydrodynamics & Polystyrene Zimm Scaling

1. **Unscreened Hydrodynamic Thermostatting (`Dünweg & Kremer, J. Chem. Phys. 1993, 99, 6983`; `Basconi & Shirts, J. Chem. Theory Comput. 2013, 9, 2887`)**:
   Following `150 ps` canonical decorrelation at $\gamma = 1.0\,\mathrm{ps^{-1}}$, solute diffusivity trajectories are integrated using BAOAB `LangevinMiddleIntegrator` at ultra-weak friction $\gamma = 0.01\,\mathrm{ps^{-1}}$, giving a hydrodynamic screening length $\lambda_{\mathrm{screen}} = \sqrt{\eta / (\rho\gamma)} \approx 7.6\,\mathrm{nm} > L$ and single-molecule friction perturbation $< 0.03\%$ while ensuring unconditional symplectic/stochastic numerical stability at $\Delta t = 2.0\,\mathrm{fs}$.
2. **Yeh–Hummer Finite-Size Correction (`Yeh & Hummer, J. Phys. Chem. B 2004, 108, 15873`)**:
   $$D_\infty^{\mathrm{MD}} = D_{\mathrm{PBC}}(L) + \frac{k_B T\,\xi_{\mathrm{EW}}}{6\pi\,\eta_{\mathrm{CB,MD}}(T)\,L}, \qquad \xi_{\mathrm{EW}} = 2.837297,$$
   alongside viscosity-calibrated physical diffusivity $D_\infty^{\mathrm{phys}} = D_\infty^{\mathrm{MD}}\,(\eta_{\mathrm{CB,MD}} / \eta_{\mathrm{CB,exp}})$.
3. **Good-Solvent Zimm Chain-Length Extrapolation to $M_w = 192,000\,\mathrm{g/mol}$ ($N = 1843.5$)**:
   Across atactic polystyrene oligomers $N \in \{5, 10, 20\}$, coil size and infinite-dilution diffusivity follow
   $$R_g(N) = b_0\,N^{\nu_R}, \qquad D_{\mathrm{PS},\infty}(N) = D_1\,N^{-\nu_D}.$$
   Because the experimental blade-coating ink concentration ($c_{\mathrm{PS}} = 3.0\,\mathrm{mg/mL}$) lies far below the coil overlap concentration $c^* = \frac{3 M_w}{4\pi N_A R_g^3} \approx 20\,\mathrm{mg/mL}$, dilute Zimm hydrodynamics applies directly throughout the bulk meniscus prior to evaporative crowding.
