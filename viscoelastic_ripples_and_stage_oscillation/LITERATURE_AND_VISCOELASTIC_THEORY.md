# Viscoelastic Meniscus Periodic Ripples and Mitigation by Periodic Stage Oscillation

## 1. Experimental Literature Grounding (Verified DOIs)

Meniscus-guided solution shearing of small-molecule/polymer semiconductor blends (`C8-BTBT : PS`, `TIPS-Pentacene : PS`, and conjugated polymers) frequently exhibits quasi-periodic nanometric thickness ripples oriented transverse to the coating axis (`x`), whereas crossed-polarizer polarized optical microscopy (POM) primarily resolves uniform crystallographic domain birefringence across each single-crystal ribbon. Key experimental studies establishing the viscoelastic meniscus mechanism and oscillatory stage mitigation include:

1. **Giri, G.; Verploegen, E.; Mannsfeld, S. C. B.; et al.; Bao, Z.** *Nature* **2011**, *480*, 504–508 (`DOI: 10.1038/nature10683`) — foundational Stanford Bao-group demonstration of meniscus-guided solution shearing for aligned organic semiconductor thin films.
2. **Diao, Y.; Tee, B. C.-K.; Giri, G.; et al.; Mannsfeld, S. C. B.; Bao, Z.** *Nat. Mater.* **2013**, *12*, 665–671 (`DOI: 10.1038/nmat3650`) — hydrodynamic meniscus control of millimeter-scale single-crystal organic semiconductor ribbons during solution shearing.
3. **Gu, X.; Shaw, L.; Gu, K.; Toney, M. F.; Bao, Z.** *Nat. Commun.* **2018**, *9*, 534 (`DOI: 10.1038/s41467-018-02833-9`) — quantitative mapping of evaporative versus Landau–Levich deposition regimes and periodic meniscus stick–slip banding at low-to-intermediate shearing speeds.
4. **Teixeira da Rocha, C.; Qu, G.; Yang, X.; Shivhare, R.; Hambsch, M.; Diao, Y.; Mannsfeld, S. C. B.** *ACS Appl. Mater. Interfaces* **2019**, *11*, 30079–30088 (`DOI: 10.1021/acsami.9b07832`) — direct experimental demonstration (by Bao-group solution-shearing collaborators Ying Diao and Stefan C. B. Mannsfeld) that periodic mechanical oscillation of the shearing stage/head (`piezoshearing`) suppresses periodic meniscus instabilities/ripples and widens the continuous-film coating window.

## 2. Continuous-Time Multiscale Governing Equations (`moose_viscoelastic_osc_app`)

All continuum extensions are compiled inside the standalone native MOOSE C++ application `moose_viscoelastic_osc_app` while keeping the upstream reference binaries strictly read-only:

1. **Oscillatory Stage Kinematics**:
   $$x_{\mathrm{stage}}(t) = x_{eb} + U_0 t + A_{\mathrm{osc}} \sin(2\pi f_{\mathrm{osc}} t), \qquad U_{\mathrm{osc}}(t) = 2\pi f_{\mathrm{osc}} A_{\mathrm{osc}} \cos(2\pi f_{\mathrm{osc}} t).$$

2. **Semidilute Polymer Overlap Activation**:
   Evaporative solvent loss behind the blade concentrates high-molecular-weight `PS-192k` ($N_{\mathrm{PS}} = 1796.8$ in `C8-BTBT` molecular-volume lattice units, $D_{\mathrm{PS}}/D_{\mathrm{C8}} = 0.0322$ from Stage-1 all-atom MD) across the receding meniscus foot ($\bar{s} \approx 0.915$). Viscoelastic network stress activates smoothly only above the semidilute overlap threshold $\phi_{\mathrm{PS}}^* = 0.0040$:
   $$\Phi_{\mathrm{PS}}(\bar{p}_{\mathrm{men}}) = \frac{(\bar{p}_{\mathrm{men}} - \phi_{\mathrm{PS}}^*)_+^2}{(\bar{p}_{\mathrm{men}} - \phi_{\mathrm{PS}}^*)_+^2 + \delta_p^2},$$
   which vanishes identically ($\Phi_{\mathrm{PS}} \equiv 0$) in polymer-free Newtonian ink (`PS = 0`) and in unconcentrated bulk reservoir solution.

3. **Viscoelastic Shear-Rate Memory & Carreau–Yasuda Oscillatory Shear-Thinning**:
   Over polymer entanglement memory time $\tau_{\mathrm{mem}} = 15\ \mathrm{ms}$, the effective meniscus wedge shear rate ($H_{\mathrm{wedge}} \approx 0.35\ \mu\mathrm{m}$) obeys:
   $$\tau_{\mathrm{mem}} \frac{d \dot{\gamma}_{\mathrm{eff}}}{dt} = \frac{|U_0 + U_{\mathrm{osc}}(t)|}{H_{\mathrm{wedge}}} - \dot{\gamma}_{\mathrm{eff}}, \qquad \Theta_{\mathrm{CY}}(\dot{\gamma}_{\mathrm{eff}}) = \left[1 + (\tau_{\mathrm{CY}} \dot{\gamma}_{\mathrm{eff}})^2\right]^{-\frac{1 - n_{\mathrm{CY}}}{2}}.$$

4. **Maxwell–Bingham Contact-Line Stretch & Yield-Stress Capillary Fluidization**:
   - In the pinned viscoelastic skin state (`_ve_is_pinned = true`), contact-line elastic stretch $\xi_{\mathrm{VE}}(t)$ accumulates at $(0.88\,\Theta_{\mathrm{CY}}) U_0 + U_{\mathrm{osc}}(t) - \xi_{\mathrm{VE}}/\tau_{\mathrm{M}}$ while localized semidilute polymer resistance in the receding meniscus skin gates thin-film capillary leveling mobility and generates gentle normal-stress capillary curvature modulation $p_{\mathrm{VE}}(x, y, t)$ at $x_{\mathrm{men}}(t) = x_{\mathrm{dry,eq}}(t) - \xi_{\mathrm{VE}}(t)$ without perturbing evaporation or breaking crystal front continuity.
   - Once $|\xi_{\mathrm{VE}}(t)| \ge \Delta x_{\mathrm{yield},0}\,\Phi_{\mathrm{PS}}\,\Theta_{\mathrm{CY}}(\dot{\gamma}_{\mathrm{eff}})$, the meniscus skin yields (`_ve_is_pinned = false`), relaxing capillary leveling on $\tau_{\mathrm{slip}}$ before re-pinning when $|\xi_{\mathrm{VE}}| \le 0.25\ \mu\mathrm{m}$ and $|U_{\mathrm{osc}}| \le 2.2 U_0$.
   - Under high-frequency stage oscillation ($f_{\mathrm{osc}} = 80\ \mathrm{Hz}$, $2 A_{\mathrm{osc}} \gtrsim \lambda_{\mathrm{ripple}}$), $\Theta_{\mathrm{CY}}$ drops from $0.95$ to $\sim 0.16\text{–}0.27$ and periodic velocity reversals keep the contact line dynamically fluidized (`ve_mob_gate -> 1`), eliminating nanometric viscoelastic thickness ripples while preserving space-filling single-crystal ribbon morphology and 3D Jeffery shear alignment.
