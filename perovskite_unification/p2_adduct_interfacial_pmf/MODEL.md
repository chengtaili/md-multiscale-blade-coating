# Stage P2 Competitive Inner-Sphere Adduct Coordination & `SiO₂` Substrate PMFs

## 1. Exact 3D Radial Jacobian for Ligand-Exchange Umbrella Sampling (`P2A`)

Across `4` inner-sphere coordination tracks (`Pb²⁺···O_DMSO`, `Pb²⁺···O_DMF`, `Pb²⁺···O_GBL`, and `Pb²⁺···I⁻`, each `n = 3` independent Packmol replicas $\times$ `15` windows = `180` GPU umbrella runs at $T = 55\,^\circ\mathrm{C}$), harmonic biasing along the 3D radial distance $r = |\mathbf{r}_{\mathrm{L}} - \mathbf{r}_{\mathrm{Pb}}|$ includes the configurational spherical shell volume $4\pi r^2 dr$. Removing the ideal-gas geometric entropy yields the true intrinsic radial potential of mean force (`Trzesniak et al., ChemPhysChem 2007`):

$$W_{\mathrm{rad}}(r) = -k_B T \ln p_{\mathrm{unbiased}}(r) + 2 k_B T \ln\!\left(\frac{r}{r_{\mathrm{ref}}}\right) + C,$$

and in Kästner–Thiel Umbrella Integration (`J. Chem. Phys. 2005`):

$$\frac{d W_{\mathrm{rad}}(r)}{dr} = \sum_k w_k(r)\left[\frac{k_B T(r - \bar{r}_k)}{\sigma_k^2} - \kappa_k(r - r_{0,k})\right] + \frac{2 k_B T}{r},$$

normalized such that $W_{\mathrm{rad}}(r) \to 0$ in the bulk solvent shell ($r \in [0.77, 0.97]\,\mathrm{nm}$).

---

## 2. First-Principles Continuum Adduct Upscaling (`E_adduct / R` & `adduct_init_frac`)

1. **Desolvation Activation Energy**:
   $$\Delta G_{\mathrm{desolv}}^\ddagger = W_{\mathrm{rad}}(r_{\mathrm{TS}}) - W_{\mathrm{rad}}(r_{\min}), \qquad \frac{E_{\mathrm{adduct}}}{R} = \left(\frac{\Delta G_{\mathrm{desolv}}^\ddagger}{k_B T_{\mathrm{ref}}}\right) T_{\mathrm{ref}}.$$
2. **Competitive Inner-Sphere `DMSO` Adduct Partitioning in `4:1 DMF:DMSO`**:
   From the exact 3D spherical inner-sphere configurational integrals $K_{\mathrm{inner}}^{\mathrm{L}} = \int_{r \le 0.40\,\mathrm{nm}} 4\pi r^2 e^{-W_{\mathrm{rad}}^{\mathrm{L}}(r)/k_B T}\,dr$, the per-site `DMSO` occupancy in `4:1 DMF:DMSO` ($x_{\mathrm{DMSO}} = 0.20, x_{\mathrm{DMF}} = 0.80$) and the fraction of `[PbI₃(solv)₃]⁻` octahedra retaining $\ge 1$ strongly bound `DMSO` ligand are:
   $$p_{\mathrm{site,DMSO}} = \frac{0.20\,K_{\mathrm{inner}}^{\mathrm{DMSO}}}{0.20\,K_{\mathrm{inner}}^{\mathrm{DMSO}} + 0.80\,K_{\mathrm{inner}}^{\mathrm{DMF}}}, \qquad f_{\mathrm{adduct}}^{\mathrm{MD}} = 1 - (1 - p_{\mathrm{site,DMSO}})^3.$$

---

## 3. Solid–Liquid `SiO₂` Substrate Affinity (`P2B`)

Multi-replica umbrella sampling (`2` surfaces $\times$ `3` replicas $\times$ `15` windows = `90` GPU runs) quantifies the free-energy profile $W(z - z_{\mathrm{surf}})$ of solvated `MAPbI₃` approaching hydrophilic $\mathrm{O_2}$-plasma `≡Si–OH` (`4.54 OH/nm²`) vs hydrophobic methylated `≡Si–OCH₃` in explicit `4:1 DMF:DMSO`.
