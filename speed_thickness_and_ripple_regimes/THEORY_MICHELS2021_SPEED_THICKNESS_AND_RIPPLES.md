# Coating-Velocity Scaling of Film Thickness, Crystal Morphology, Viscoelastic Meniscus Ripples, and Periodic Stage Oscillation

## 1. Baseline Coating Velocities (`300 / 320 μm/s`) vs Elevated-Polymer Supplementary Points (`240 / 260 μm/s`)

In the primary `C8-BTBT : PS-192k / Chlorobenzene` (`40 °C`, `10 : 3 mg/mL`) and `TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, `10 : 3 mg/mL`) suites, **`15` of the `17` native-MOOSE runs** in each system—including all `n = 3` ultra-fine `200 × 300 μm` (`280 × 420`, $\Delta x = 0.7143\ \mu\mathrm{m}$, Exact `2:3`) replicates, polymer-free Newtonian controls (`PS = 0`), halved-timestep invariance checks ($\Delta t_{\mathrm{flow}} = 1.0\ \mathrm{ms}$ vs $2.0\ \mathrm{ms}$), parametric $(A_{\mathrm{osc}}, f_{\mathrm{osc}})$ unpinning phase diagrams, and monolithic `4.0 mm²` (`2,000 × 2,000 μm`, Exact `1:1`) runs—used the standard optimal evaporative baselines:

- **`C8-BTBT : PS-192k / Chlorobenzene` (`40 °C`, `10 : 3 mg/mL`)**: $U_{\mathrm{opt}} = 300\ \mu\mathrm{m/s}$ ($h_{\mathrm{dry}} \approx 13.7\ \mathrm{nm}$: $\sim 10.3\ \mathrm{nm}$ top `C8-BTBT` crystal + $\sim 3.4\ \mathrm{nm}$ bottom `PS-192k` dielectric layer).
- **`TIPS-Pentacene : PS-192k / Toluene` (`45 °C`, `10 : 3 mg/mL`)**: $U_{\mathrm{opt}} = 320\ \mu\mathrm{m/s}$ ($h_{\mathrm{dry}} \approx 14.0\ \mathrm{nm}$: $\sim 10.5\ \mathrm{nm}$ top `TIPS-Pentacene` crystal + $\sim 3.5\ \mathrm{nm}$ bottom `PS-192k` dielectric layer).

Only the single elevated-polymer supplementary stress test (`PS = 4.5 mg/mL`, `+50%` polymer loading) used $240\ \mu\mathrm{m/s}$ (`C8-BTBT`) and $260\ \mu\mathrm{m/s}$ (`TIPS-Pentacene`) to compensate for the higher semidilute polymer viscosity. To place both `240 / 260 μm/s` and `300 / 320 μm/s` onto a single continuous hydrodynamic and morphological law at identical `10 : 3 mg/mL` ink composition, this suite sweeps $U$ across **two orders of magnitude (`60` to `5,000 μm/s`)**, explicitly including both `240 / 260 μm/s` and `300 / 320 μm/s` alongside slow thick-film evaporative speeds (`60, 100, 180 μm/s`), the transition minimum $U^*$ (`600, 1,000 μm/s`), and fast Landau–Levich speeds (`2,000, 3,500, 5,000 μm/s`).

---

## 2. Unification with Meniscus-Guided Coating Theory (Michels et al., *Nature Materials* 2021)

Following Michels, J. J. et al. (*Nat. Mater.* 2021, *20*, 68–75, `DOI: 10.1038/s41563-020-0760-2`, Figs. 3, 5, 6 & Eq. 7), meniscus-guided blade and zone-casting deposition bridges two asymptotic hydrodynamic regimes across coating velocity $U$:

1. **Evaporative Regime ($U \ll U^*$, $h_{\mathrm{dry}} \propto U^{-1}$)**:
   Solvent evaporation per unit transverse width $Q_e$ ($\mu\mathrm{m}^2/\mathrm{s}$) inside the receding meniscus wedge draws a steady convective solute flux from the bulk ink reservoir ($\phi_b = \phi_{\mathrm{solute},b} + \phi_{\mathrm{PS},b}$), yielding:
   $$h_{\mathrm{dry,ev}}(U) = \phi_b\,\frac{Q_e}{U}.$$
2. **Landau–Levich Regime ($U \gg U^*$, $h_{\mathrm{dry}} \propto \mathrm{Ca}^{2/3} \propto U^{2/3}$)**:
   Viscous drag across the dynamic meniscus of effective curvature radius $R_{\mathrm{men}}$ entrains a wet liquid film faster than solvent evaporation can dry the contact line:
   $$h_{\mathrm{wet,LL}}(U) = 1.34\,R_{\mathrm{men}}\,\mathrm{Ca}^{2/3}, \qquad \mathrm{Ca} = \frac{\eta_{\mathrm{ink}} U}{\gamma_{LV}}, \qquad h_{\mathrm{dry,LL}}(U) = \phi_b\,h_{\mathrm{wet,LL}}(U).$$
   For a blade gap $g$ with pinned upper and lower contact surfaces ($\kappa_{\mathrm{static}} = 2/g$, $R_{\mathrm{men}} = g/2$), this reduces directly to $h_{\mathrm{wet,LL}} = 0.67\,g\,\mathrm{Ca}^{2/3}$, which Group `S5` verifies directly from the 4th-order free-surface capillary lubrication PDE (`blade_reservoir = true`, $g = 50\ \mu\mathrm{m}$, $\Delta x = 0.40\ \mu\mathrm{m}$) without analytical closures.
3. **Unified V-Curve & Analytical Transition Minimum $U^*$**:
   $$h_{\mathrm{dry}}(U) = \phi_b\,\frac{Q_e}{U} + \phi_b \cdot 1.34\,R_{\mathrm{men}}\left(\frac{\eta_{\mathrm{ink}} U}{\gamma_{LV}}\right)^{2/3}, \qquad U^* = \left[\frac{3\,Q_e}{2 \cdot 1.34\,R_{\mathrm{men}}(\eta_{\mathrm{ink}}/\gamma_{LV})^{2/3}}\right]^{3/5}.$$
   - For **`C8-BTBT : PS-192k / CB` (`40 °C`)** ($\eta_{\mathrm{ink}} = 0.698\ \mathrm{mPa\cdot s}$, $\gamma_{LV} = 29.53\ \mathrm{mN/m}$, $Q_{e,\mathrm{CB}} = 295.8\ \mu\mathrm{m}^2/\mathrm{s}$, $R_{\mathrm{men}} = 380\ \mu\mathrm{m}$): **$U^*_{\mathrm{C8}} = 1,034\ \mu\mathrm{m/s}$** ($h_{\min} = 8.35\ \mathrm{nm}$ theory, $8.11\ \mathrm{nm}$ MOOSE).
   - For **`TIPS-Pentacene : PS-192k / Toluene` (`45 °C`)** ($\eta_{\mathrm{ink}} = 0.490\ \mathrm{mPa\cdot s}$, $\gamma_{LV} = 27.26\ \mathrm{mN/m}$, $Q_{e,\mathrm{TOL}} = 324.5\ \mu\mathrm{m}^2/\mathrm{s}$, $R_{\mathrm{men}} = 380\ \mu\mathrm{m}$): Toluene's `30%` lower MD/experimental viscosity and higher volatility shift the V-curve minimum upward to **$U^*_{\mathrm{TIPS}} = 1,220\ \mu\mathrm{m/s}$** ($h_{\min} = 7.98\ \mathrm{nm}$ theory, $7.76\ \mathrm{nm}$ MOOSE at $1,000\ \mu\mathrm{m/s}$), widening the aligned-ribbon speed window!

4. **Entrained Meniscus State $\{\phi_0(U), \tilde{h}_0(U)\}$ and Morphological Scenarios I–IV**:
   Consistent with Michels et al. Fig. 5b–c, evaporative enrichment at low $U$ increases the meniscus-foot concentration $\phi_{\mathrm{tot},0}(U) = \phi_b [1 + (\alpha_{\mathrm{ev}} - 1)/(1 + (U/U_{\mathrm{ev}})^{2.45})]$ while keeping $\phi_{\mathrm{solute},0}(U) < 0.48\,\phi_{\mathrm{sat}}$ strictly undersaturated ahead of the drying front, and $\tilde{h}_0(U) = h_{\mathrm{dry}}(U) / [\lambda\,\phi_{\mathrm{tot},0}(U)]$ ($\lambda = 3.24\ \mu\mathrm{m}$).
   - **Slow/Optimal Evaporative ($U = 60\text{–}320\ \mu\mathrm{m/s} < U^*$, Michels Scenario I–II)**: Solute diffusion depletes supersaturation ahead of the advancing crystal front, suppressing secondary nucleation and producing long, oriented single-crystal ribbons.
   - **Transition Minimum ($U = 600\text{–}1,000\ \mu\mathrm{m/s} \approx U^*$, Michels Scenario III)**: The crystal growth front lags behind the drying border, building an extended supersaturated zone where nucleation density rises and domains stretch along the coating axis.
   - **Fast Landau–Levich ($U = 2,000\text{–}5,000\ \mu\mathrm{m/s} \gg U^*$, Michels Scenario IV)**: The meniscus pulls out a uniform wet film across the entire substrate that dries homogeneously, triggering dense bulk nucleation and isotropically impinged Voronoi-like polycrystalline domains.

---

## 3. Coupling Between Coating Speed, Viscoelastic Meniscus Ripples, and Periodic Stage Oscillation

Steady meniscus-guided coating of semiconductor:polymer blends faces an **intrinsic speed dilemma**:
- In the **Evaporative aligned-ribbon window ($U = 60\text{–}320\ \mu\mathrm{m/s}$)**, the intrinsic meniscus shear rate $\dot{\gamma}_0 = U / H_{\mathrm{wedge}}$ lies below the semidilute polymer relaxation threshold ($\lambda_{\mathrm{CY}}\dot{\gamma}_0 < 1$, Carreau–Yasuda factor $\Theta_{\mathrm{CY}} \approx 0.90\text{–}0.99$), while thicker evaporative films (`14–58 nm`) amplify viscoelastic contact-line pinning and periodic stick–slip thickness ripples.
- Increasing $U$ into the **Transition / Landau–Levich window ($U \ge 1,000\ \mu\mathrm{m/s}$)** naturally shear-thins the meniscus ($\Theta_{\mathrm{CY}} \to 0.25\text{–}0.70$) and eliminates contact-line stick–slip ripples, **but destroys single-crystal ribbon alignment** via Scenario IV homogeneous polycrystalline nucleation.

Superimposing longitudinal **periodic stage oscillation** $x_{\mathrm{stage}}(t) = x_{\mathrm{eb}} + U t + A_{\mathrm{osc}}\sin(2\pi f_{\mathrm{osc}} t)$ (`80 Hz`, $A_{\mathrm{osc}} = 14\text{–}16\ \mu\mathrm{m}$, peak oscillatory velocity $2\pi f_{\mathrm{osc}} A_{\mathrm{osc}} = 7.0\text{–}8.0\ \mathrm{mm/s} \gg U$) decouples the meniscus shear rate from the mean translation speed $U$. This drives $\Theta_{\mathrm{CY}}$ below `0.20` and continuously unpins the receding contact line *inside* the slow/intermediate Evaporative regime ($U = 100\text{–}600\ \mu\mathrm{m/s}$), opening a wide, ripple-free, thickness-tunable aligned single-crystal processing window across both `C8-BTBT : PS` and `TIPS-Pentacene : PS`.

---

## 4. Literature References

1. Michels, J. J., Zhang, K., Wucher, P., Beaujuge, P. M., Pisula, W. & Marszalek, T. Predictive modelling of structure formation in semiconductor films produced by meniscus-guided coating. *Nat. Mater.* **20**, 68–75 (2021). `DOI: 10.1038/s41563-020-0760-2`
2. Le Berre, M., Chen, Y. & Baigl, D. From convective assembly to Landau–Levich deposition of multilayered phospholipid films of controlled thickness. *Langmuir* **25**, 2554–2557 (2009). `DOI: 10.1021/la803646e`
3. Gu, X., Shaw, L., Gu, K., Toney, M. F. & Bao, Z. The meniscus-guided deposition of semiconducting polymers. *Nat. Commun.* **9**, 534 (2018). `DOI: 10.1038/s41467-018-02833-9`
4. Yuan, Y. et al. Ultra-high mobility transparent organic thin film transistors grown by an off-centre spin-coating method. *Nat. Commun.* **5**, 3005 (2014). `DOI: 10.1038/ncomms4005`
