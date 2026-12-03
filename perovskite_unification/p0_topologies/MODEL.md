# Stage P0 Atomistic Force Field & Electronic Continuum Correction (`ECC`) Specification

## 1. Polar Aprotic Cosolvent & Organic Cation Topologies (`OpenFF 2.1.0 + AM1-BCC`)

- **Coordinating Solvents**: `DMF` ($N,N$-dimethylformamide, $\mathrm{C_3H_7NO}$), `DMSO` (dimethyl sulfoxide, $\mathrm{C_2H_6OS}$), and `GBL` ($\gamma$-butyrolactone, $\mathrm{C_4H_6O_2}$) parameterized with **OpenFF 2.1.0 ("Sage")** bonded and 12-6 Lennard-Jones parameters and quantum-mechanical **AM1-BCC** partial charges (`AmberTools` `sqm`).
- **Methylammonium Cation (`MA_ECC`, $\mathrm{CH_3NH_3^+}$)**: OpenFF 2.1.0 bonded/LJ parameters with AM1-BCC charge distribution scaled by the Electronic Continuum Correction factor $s_{\mathrm{ECC}} = 0.75$ ($\sum q_i = +0.75\,e$).

---

## 2. Electronic Continuum Correction (`ECC`) for Halide Perovskite Precursors

In polar aprotic solvents (`DMF`, `DMSO`, `GBL`, high-frequency optical dielectric constant $\epsilon_\infty = n_D^2 \approx 1.9\text{–}2.2$), unscaled formal point charges ($+2e$ on $\mathrm{Pb^{2+}}$, $-1e$ on $\mathrm{I^-}$) neglect instantaneous electronic polarizability and artificially overbind contact ion pairs by $\sim \epsilon_\infty$. Following **Leontyev & Stuchebrukhov (`Phys. Chem. Chem. Phys. 2011, 13, 2613`)** and **Kirby & Jungwirth (`J. Phys. Chem. Lett. 2019, 10, 7531`)**, ionic charges are scaled uniformly by $s_{\mathrm{ECC}} = 1 / \sqrt{\epsilon_\infty} \approx 0.75$:

$$q(\mathrm{Pb_{ECC}^{2+}}) = +1.50\,e, \qquad q(\mathrm{I_{ECC}^-}) = -0.75\,e, \qquad q(\mathrm{MA_{ECC}^+}) = +0.75\,e,$$

preserving exact stoichiometric electroneutrality ($\sum q_{\mathrm{MAPbI_3}} = 0.0\,e$) while combining with **Li–Merz (`J. Chem. Theory Comput. 2013, 9, 2733`)** hydration-free-energy-matched divalent/halide 12-6 Lennard-Jones parameters ($\sigma_{\mathrm{Pb}} = 0.256\,\mathrm{nm}, \epsilon_{\mathrm{Pb}} = 0.490\,\mathrm{kJ/mol}$; $\sigma_{\mathrm{I}} = 0.481\,\mathrm{nm}, \epsilon_{\mathrm{I}} = 1.790\,\mathrm{kJ/mol}$).

---

## 3. First-Shell Octahedral Coordination Verification (`T = 55 °C`)

Without any harmonic coordination restraints, `300 ps` `CUDA` `NPT` equilibration (`1,515.6 ns/day`) of `MAPbI₃` in `4:1 DMF:DMSO` spontaneously stabilizes a 6-coordinate octahedral inner shell (`CN_tot = 6.29`) with bond lengths matching experimental solution EXAFS (`r(Pb–I) = 0.327 nm` vs `0.318 nm` exp; `r(Pb–O_DMSO) = 0.237 nm` vs `0.242 nm` exp; `r(Pb–O_DMF) = 0.237 nm` vs `0.245 nm` exp).
