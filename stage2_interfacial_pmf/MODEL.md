# Stage 2 Multi-Replica Interfacial Potential of Mean Force (PMF) & Macromolecular Wetting Upscaling

## 1. Atomistic Interfacial Hamiltonians (`T = 40 °C`, `288` Umbrella Simulations)

1. **Top Meniscus Free Surface (`Chlorobenzene–Vacuum Slab`)**:
   - Periodic slab of `560` explicit `CB` molecules (`OpenFF 2.1.0` + `AM1-BCC`) in an orthorhombic cell ($4.48 \times 4.48 \times 10.8\,\mathrm{nm^3}$).
   - Translationally invariant reaction coordinate $\xi = z_{\mathrm{solute,COM}} - z_{\mathrm{CB,COM}}$, referenced to the top Gibbs Dividing Surface $\xi_{\mathrm{GDS}}$ where $\rho_{\mathrm{CB}}(\xi_{\mathrm{GDS}}) = \frac{1}{2}\rho_{\mathrm{CB,bulk}}$.
   - `16` harmonic umbrella windows ($\xi_k \in [0.80, 3.05]\,\mathrm{nm}$, $k_u = 600\,\mathrm{kJ/(mol\cdot nm^2)}$) $\times$ `n = 3` independent randomized-orientation replicas per solute (`C8-BTBT` and `PS-5`).

2. **Bottom Solid–Liquid Substrate (`Hydrophilic ≡Si–OH vs Hydrophobic ≡Si–OCH₃ SiO₂`)**:
   - Periodic orthorhombic $\beta$-cristobalite `(111)` silica slabs ($\rho_{\mathrm{bulk}} = 2.20\,\mathrm{g/cm^3}$, $4.033 \times 4.366 \times 9.8\,\mathrm{nm^3}$, surface group density $\sigma = 4.543\,\mathrm{nm^{-2}}$) parameterized with the **Emami–Heinz Interface Force Field (`Chem. Mater. 2014, 26, 2647`)** and solvated with `420` explicit `CB` molecules plus a free vapor headspace ($P \approx P_{\mathrm{sat}}$).
   - Reaction coordinate $\xi = z_{\mathrm{solute,COM}} - z_{\mathrm{surf,O}}$ sampled across `16` umbrella windows ($\xi_k \in [0.38, 2.18]\,\mathrm{nm}$ including the $\xi = 1.055\,\mathrm{nm}$ bridge window, $k_u = 600{-}1200\,\mathrm{kJ/(mol\cdot nm^2)}$) $\times$ `n = 3` independent replicas.

---

## 2. Multi-Replica PyMBAR Reconstruction & Macromolecular/Lamellar Upscaling

1. **Multi-Replica MBAR (`Shirts & Chodera, J. Chem. Phys. 2008, 129, 124105`)**:
   Each replica trajectory in window $k$ is thinned independently by its statistical inefficiency $g_{r,k}$ (`pymbar.timeseries`) before solving exact MBAR free energies $\{f_k\}$ with underflow-free per-bin `logsumexp` reweighting anchored to $W_{\mathrm{bulk}} \equiv 0$. Inter-replica uncertainties $\mathrm{SEM}[W(\xi)] = \mathrm{SD}_{r=0,1,2}[W^{(r)}(\xi)]/\sqrt{3}$ are evaluated across the three independent Packmol initializations under the minimum-variance accessible-state gauge.

2. **Discovery of the Molecular-Weight Stratification Crossover (`PS-5` Oligomer vs `PS-192k` Coil + `(001)` Stack)**:
   - **Dilute Oligomer Regime ($N_{\mathrm{PS}} = 5$, $M_w = 523\,\mathrm{Da}$)**: An isolated, unstacked `C8-BTBT` monomer coordinates polar `≡Si–OH` silanols via its exposed heteroaromatic `BTBT` sulfur/$\pi$ core ($W_{\mathrm{ads}} \approx -2.7\,k_B T$) more strongly than an oligomeric `PS-5` pentamer ($W_{\mathrm{ads}} \approx -1.3\,k_B T$, $w_{\mathrm{sub}}^{\mathrm{oligomer}}(\mathrm{OH}) < 0$), explaining why low-`MW` oligomeric polystyrene ($M_w < 2\,\mathrm{kDa}$) fails experimentally to form a continuous bottom dielectric layer.
   - **Parameter-Free Upscaling to `PS-192k` ($N = 1843.5$, $N_{\mathrm{Kuhn}} = 249$, $R_g^{\mathrm{MD}} = 11.98\,\mathrm{nm}$) + `(001)` `C8-BTBT` Stacks**:
     - *Top meniscus*: Macromolecular self-avoiding coil reflection against the $+14\,k_B T$ vapor cliff ($\Delta\mu_{\mathrm{PS,top}}^{\mathrm{SAW}} = (\gamma - \gamma_1)k_B T = +1.469\,k_B T$, Eisenriegler–Kremer–Binder with Stage 1B $\nu = 0.588$) combines with homeotropic `(001)` `C8-BTBT` octyl-tail surface-energy lowering $\Delta\mu_{\mathrm{C8,top}}^{\mathrm{amph}} = -\langle|\cos\theta_z|\rangle_{\mathrm{LV}}^{\mathrm{MD}}(\gamma_{\mathrm{CB}}^{\mathrm{MD}} - \gamma_{\mathrm{C8H18}})(2A_{(001)})$, decaying over the polymer wall correlation length $\ell_w^{\mathrm{MD}} = 0.30\,R_g^{\mathrm{MD}} \approx 3.59\,\mathrm{nm}$.
     - *Bottom `SiO₂` substrate*: Multi-Kuhn Scheutjens–Fleer polymer train cooperativity ($\kappa_{\mathrm{train}} = 1 + \frac{\ln N_{\mathrm{Kuhn}}}{z_{\mathrm{coord}}} = 1.920$) amplifies `PS-192k` phenyl–silanol retention while $\pi$–$\pi$ oligomerization buries the `BTBT` core behind aliphatic `-C8H17` brushes ($W_{\mathrm{close}}(\mathrm{OH})$), inverting selectivity on hydrophilic `≡Si–OH` ($w_{\mathrm{sub}}^{\mathrm{MD}}(\mathrm{OH}) > +2\,k_B T$) whereas nonpolar `-OCH₃` wets aliphatic tails via dispersion and suppresses selectivity on hydrophobic `SiO₂`.
