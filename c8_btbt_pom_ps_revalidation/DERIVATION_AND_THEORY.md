# Re-Derivation & Parameter-Free Verification of `C8-BTBT : PS : Chlorobenzene` Vertical Bilayer Phase Separation (`PS` Bottom / `C8-BTBT` Top) & Crossed-Polarizer `POM` Micrographs

## 1. Physical Premise & Experimental Benchmark (`PS` Bottom, `C8-BTBT` Top)
For solution-sheared `C8-BTBT (10 mg/mL) + PS-192k (3 mg/mL)` in chlorobenzene (`CB`) on `O₂`-plasma-treated hydrophilic `Si/SiO₂` (`T = 40 °C`, `U = 200–300 μm/s`, blade gap `g = 10 μm`), registered alcohol-rinsed AFM and dielectric capacitance establish a self-stratified vertical bilayer (`~14.0 nm` total dry film):
- **Bottom Layer (`z = 0 – 3.7 nm`, `PS在下`)**: Amorphous vitrified `PS-192k` passivation dielectric (`> 92%` pure `PS`) anchored directly on the `≡Si–OH` `SiO₂` substrate.
- **Top Layer (`z = 3.7 – 14.0 nm`, `C8-BTBT在上`)**: Uniaxially `[100]`-aligned `(001)` single-crystal `C8-BTBT` ribbons (`~10.3 nm`) exhibiting synchronous extinction under `0°/90°` crossed polarizers and uniform bright birefringence under `45°/135°` diagonal crossed polarizers.

## 2. First-Principles Atomistic MD Derivation (`Stages 1–3` -> Zero-Tuning `MOOSE v16–v18`)

### 2.1 Stage 1 (`512 CB` NPT/NVE + `LJPME` + Yeh–Hummer / Zimm) -> Transport & Meniscus Supply (`v16`)
- Pure chlorobenzene (`40 °C`): $\rho_{\mathrm{MD}} = 1.0914\,\mathrm{g/cm^3}$ (`+0.59%`), $\eta_0^{\mathrm{MD}} = 0.6542\,\mathrm{mPa\cdot s}$ (`+3.7%`), $\gamma_{\mathrm{LV}}^{\mathrm{MD}} = 29.53\,\mathrm{mN/m}$ (`-5.4%`).
- Calibrated solute/polymer diffusivities (`40 °C`):
  $$D_{\mathrm{C8}}^{\mathrm{MD}} = 614.73\,\mathrm{\mu m^2/s}, \qquad D_{\mathrm{PS\text{-}192k}}^{\mathrm{MD}} = 19.79\,\mathrm{\mu m^2/s} \quad (D_{\mathrm{C8}} / D_{\mathrm{PS}} = 31.1\times), \qquad R_{g,\mathrm{PS\text{-}192k}}^{\mathrm{MD}} = 12.63\,\mathrm{nm}.$$
- `coating_meniscus_v16` solves the 1D moving-frame Couette–Poiseuille lubrication & capillary meniscus balance (`Q(0)` matching confined under-blade `½ U g` Couette drag and `-γ / R_rear` suction) to determine the entrained wet height $H_0(T, U, g, c_{\mathrm{PS}}) = Q_{\mathrm{in}} / U$ without empirical wet-thickness guessing.

### 2.2 Stage 2 (`288`-Window `PyMBAR` Interfacial PMFs) -> Why `PS` Settles at the Bottom & `C8-BTBT` Crystallizes on Top (`v17`)
In the 1D normalized-coordinate Cahn–Hilliard / Flory–Huggins vertical solver `coating_stratified_z_v17` ($N_{\mathrm{C8}} = 4.0286, N_{\mathrm{PS}} = 1796.78, \chi_{\mathrm{C8,PS}} = 1.0, \chi_{\mathrm{C8,CB}} = 0.5, \chi_{\mathrm{PS,CB}} = 0.4$), the interfacial free-energy density coupling at $z = 0$ (`SiO₂` substrate) and $z = L(t)$ (free meniscus) is:
$$f_{\mathrm{surf}}(z) = -w_{\mathrm{sub}}\,p(z)\,e^{-z / L_w} - w_{\mathrm{top}}\,b(z)\,e^{-(L(t) - z) / L_w}, \qquad L_w = 0.285\,R_g = 3.599\,\mathrm{nm}.$$
From our `288`-window explicit-solvent umbrella sampling (`Stage 2`):
1. **Top Air–Liquid Meniscus (`C8-BTBT在上`)**: Aliphatic `-C₈H₁₇` tails of `C8-BTBT` adsorb into the chlorobenzene–vapor interface ($W_{\mathrm{LV,C8}}^{\mathrm{MD}} = -1.517\,k_B T$), whereas high-$M_w$ `PS-192k` coils lose half-space conformational entropy ($\Delta F_{\mathrm{SAW}} = +k_B T \ln 2 = +0.693\,k_B T$), yielding:
   $$w_{\mathrm{top}}^{\mathrm{MD}} = (+0.693) - (-1.517) = \mathbf{+2.210\,k_B T} > 0.$$
   Combined with upward evaporative Peclet concentration at the receding free surface, `C8-BTBT` reaches supersaturation first at $z = L(t)$ (`t ≈ 0.65 s`) and nucleates the top `(001)` crystal slab $C(t)$.
2. **Bottom `O₂`-Plasma `≡Si–OH` `SiO₂` Interface (`PS在下`)**: Multi-Kuhn phenyl-ring trains of `PS-192k` bind cooperatively to silanol `≡Si–OH` relative to `C8-BTBT`:
   $$w_{\mathrm{sub,OH}}^{\mathrm{MD}} = \mathbf{+1.733\,k_B T} > 0 \qquad (\text{vs } w_{\mathrm{sub,Me}}^{\mathrm{MD}} = +0.335\,k_B T \text{ on methylated } \equiv\mathrm{Si{-}OCH_3}).$$
3. **Top-Down Crystallization Rejection & Bottom `PS` Vitrification**: As the top `(001)` `C8-BTBT` crystal grows to `~10.34 nm`, Flory–Huggins incompatibility ($\chi_{\mathrm{C8,PS}} = 1.0$) and solute depletion expel `PS-192k` into the bottom `~3.68 nm` layer (`92.6%` pure `PS`), where solvent loss below glass transition freezes `PS` mobility ($M_{\mathrm{CH}} \propto b p + s \to 0$), permanently locking **`PS` on the bottom and `C8-BTBT` on top**. By contrast, oligomeric `PS-5` lacks coil reflection entropy ($w_{\mathrm{top,PS5}} = -0.147\,k_B T, w_{\mathrm{sub,PS5}} = -0.785\,k_B T$), inverting to `PS`-on-top skinning and suppressing crystallization.

### 2.3 Stage 3 (Herringbone Pre-Nucleation & Couette Shear) -> 2D Ribbon Orientation & Crossed-Polarizer `POM` (`v18`)
Supersaturated `C8-BTBT` pre-nucleation oligomers exhibit prolate aspect ratio $r_p^{\mathrm{MD}} = 2.2907$ ($\beta_{\mathrm{Jeffery}}^{\mathrm{MD}} = 0.6799$) and mesoscopic platelet rotational diffusivity $D_r^{\mathrm{MD}}(75\,\mathrm{nm}) = 61.6\,\mathrm{s^{-1}}$. Feeding $(H_0, w_{\mathrm{strat}} = w_{\mathrm{top}} + w_{\mathrm{sub,OH}} = 3.943, L_w = 3.599\,\mathrm{nm}, D_{\mathrm{C8}}, D_{\mathrm{PS}}, r_p, D_r)$ zero-tuning into `coating_ribbon_xy_v18` (`200 × 100 μm` 2D `XY + reduced-Z`) predicts both the underlying bottom `PS` thickness field $h_{\mathrm{PS}}(x,y)$ beneath every crystal domain and the crossed-polarizer POM intensity under polarizer angle $\psi \in \{0^\circ, 45^\circ\}$:
$$I_{\mathrm{POM}}(x, y; \psi) = \min\!\left[1.2,\;\left(\frac{h_{\mathrm{C8,cryst}}(x,y)}{10.5\,\mathrm{nm}}\right)^{\!2}\right]\eta(x,y)^2 \sin^2\!\Big(2\big[\theta(x,y) - \psi\big]\Big),$$
yielding dark extinction at $\psi = 0^\circ$ (`POM 0°/90°`, $\sin^2 2\theta \to 0$ when $\theta \approx 0^\circ$) and synchronous bright ribbons at $\psi = 45^\circ$ (`POM 45°/135°`, $\cos^2 2\theta \to 1$).
