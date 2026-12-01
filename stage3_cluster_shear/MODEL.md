# Stage 3 Pre-Nucleation Oligomerization & Non-Equilibrium Couette Shear Model

## 1. Supersaturated Self-Assembly & Graph-Connected Cluster Tensor (`3A`)

- **Atomistic System**: `16` `C8-BTBT` molecules + `480` `CB` molecules ($c_{\mathrm{C8}} \approx 122\,\mathrm{mg/mL}$ at $T = 40\,^\circ\mathrm{C}$, `n = 3` independent `6.0 ns` replicas = `18.0 ns` total sampling).
- **Cluster Criterion & Gyration Eigenvalues**: Molecules whose `16`-atom `BTBT` aromatic core centroids lie within $r_{\mathrm{clust}} = 0.72\,\mathrm{nm}$ (enclosing the first $\pi\text{-}\pi$ / herringbone coordination shell of $g_{\mathrm{core}}(r)$) form a connected pre-nucleation aggregate of size $s$. From the unwrapped mass-weighted gyration tensor $S_{\alpha\beta}$ with eigenvalues $\lambda_1 \ge \lambda_2 \ge \lambda_3$:
  $$r_p^{\mathrm{MD}} = \sqrt{\frac{\lambda_1}{\sqrt{\lambda_2\lambda_3}}}, \qquad \beta_{\mathrm{Jeffery}}^{\mathrm{MD}} = \frac{(r_p^{\mathrm{MD}})^2 - 1}{(r_p^{\mathrm{MD}})^2 + 1}.$$

---

## 2. Perrin $R^{-3}$ Multiscale Rotational Diffusion Bridge & Critical Platelet Radius

- Tracking persistent multi-molecule oligomers ($s \ge 2$) yields the second-rank orientational relaxation time $\tau_{2,\mathrm{oli}}$ and rotational diffusivity $D_{r,\mathrm{oli}}^{\mathrm{MD}} = (6\tau_{2,\mathrm{oli}})^{-1}$ at nanoscale radius $R_{\mathrm{oli}} \approx 1.35\,\mathrm{nm}$.
- By Perrin–Stokes–Einstein scaling $D_r(R, \phi) = D_{r,\mathrm{oli}}^{\mathrm{MD}}\,\Lambda_{\mathrm{mob}}(\phi)\,(R_{\mathrm{oli}} / R)^3$, bulk hydrodynamic shear ($\dot{\gamma}_{\mathrm{meniscus}} \sim 150\,\mathrm{s^{-1}}$) overcomes rotational Brownian randomization ($\mathrm{Pe}_r = \dot{\gamma} / D_r(R) \ge 1$) once nascent `(001)` 2D lamellar platelets grow past the critical crossover radius:
  $$R_{\mathrm{Pe=1}} = R_{\mathrm{oli}}\left(\frac{D_{r,\mathrm{oli}}^{\mathrm{MD}}\,\Lambda_{\mathrm{mob}}}{\dot{\gamma}_{\mathrm{meniscus}}}\right)^{1/3}.$$

---

## 3. Explicit-Wall Couette Shear NEMD (`3B`)

- `12` `C8-BTBT` + `420` `CB` molecules confined between two atomistic corrugated walls separated by $H = 4.60\,\mathrm{nm}$ translating at $\pm U_{\mathrm{wall}}\hat{\mathbf{x}}$ ($\dot{\gamma} \in \{0, 0.003, 0.009, 0.020\}\,\mathrm{ps^{-1}}$), directly measuring the laminar velocity profile $v_x(z)$ and steady-state in-plane alignment order $S_x = \langle \cos(2\theta_{xy}) \rangle$.
