# Stage P3 Concentrated Iodoplumbate Polynuclear Clustering & Couette Shear NEMD

## 1. Halide-Bridged Polynuclear Iodoplumbate Graph & Gyration Tensor (`P3A`)

In concentrated `MAPbI₃` precursor solution (`16 Pb²⁺ + 48 I⁻ + 16 MA⁺` in `384 DMF + 96 DMSO`, $c \approx 0.39\,\mathrm{M} \approx 242\,\mathrm{mg/mL}$ at $T = 55\,^\circ\mathrm{C}$, $n = 3 \times 5.0\,\mathrm{ns}$ ultra-weak $\gamma = 0.02\,\mathrm{ps^{-1}}$ BAOAB replicas):

1. **Halide-Bridge Connectivity**: Two $\mathrm{Pb^{2+}}$ centers $u, v$ belong to the same polynuclear `[Pb_s I_k (solv)_m]` oligomer if they share at least one inner-sphere bridging $\mathrm{I^-}$ ion ($r(\mathrm{Pb}_u\text{–}\mathrm{I}) \le 0.39\,\mathrm{nm}$ and $r(\mathrm{Pb}_v\text{–}\mathrm{I}) \le 0.39\,\mathrm{nm}$), capturing face-, edge-, and corner-sharing iodoplumbate octahedra.
2. **Jeffery Hydrodynamic Shape Factor**: From the mass-weighted gyration tensor eigenvalues $\lambda_1 \ge \lambda_2 \ge \lambda_3$ of each unwrapped inner-sphere `[Pb_s I_k (O_solv)_m]` coordination complex:
   $$r_p = \sqrt{\frac{\lambda_1}{\sqrt{\lambda_2 \lambda_3}}}, \qquad \beta_{\mathrm{Jeffery}} = \frac{r_p^2 - 1}{r_p^2 + 1}.$$
3. **Rotational Relaxation & Perrin Scaling**: Second Legendre autocorrelation $P_2(t) = \langle \frac{3}{2}(\mathbf{u}_1(0)\cdot\mathbf{u}_1(t))^2 - \frac{1}{2}\rangle = e^{-6 D_{r,\mathrm{complex}} t}$ yields $D_r(R) \propto R^{-3}$.

---

## 2. Head-to-Head Corrugated-Wall Couette Shear NEMD (`P3B`)

Using the exact same atomistic Couette channel ($L_x = L_y = 4.80\,\mathrm{nm}$, gap $H = 4.60\,\mathrm{nm}$) and shear rates $\dot{\gamma} \in \{0, 3, 9, 20\}\,\mathrm{ns^{-1}}$ as Organic Stage 3B (`C8-BTBT`), we measure both the 2-fold principal-axis nematic order $S_{2x} = \langle (u_{1x}^2 - u_{1y}^2)/(u_{1x}^2 + u_{1y}^2)\rangle$ and the 4-fold Chebyshev bond-orientational order $S_{4x} = \langle \cos 4\theta_{xy}\rangle$ of equatorial `Pb–L` bonds, testing directly whether hydrodynamic shear can align near-isotropic octahedral iodoplumbate precursors.
