#include "CoatingFV.h"
#include <fstream>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <iomanip>
#include "MooseApp.h"
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>

registerMooseObject("CoatingApp", CoatingFV);
registerMooseObject("CoatingApp", CoatingFVAux);
registerMooseObject("CoatingApp", CoatingFVMetric);

InputParameters CoatingFV::validParams()
{
  auto p=GeneralUserObject::validParams();
  p.addRangeCheckedParam<Real>("phi_PS_0",.002857142857142857,"phi_PS_0>=0 & phi_PS_0<1","User PS loading converted by assumed density");
  p.addRangeCheckedParam<Real>("N_C8",4.0286084,"N_C8>0","Molecular volume relative to CB solvent cell");
  p.addRangeCheckedParam<Real>("N_PS",1796.7785,"N_PS>0","Mw-as-Mn monodisperse FH volume-ratio approximation");
  p.addParam<Real>("chi_C8_PS",1.,"Uncalibrated FH interaction");
  p.addParam<Real>("chi_C8_CB",.5,"Uncalibrated FH interaction");
  p.addParam<Real>("chi_PS_CB",.4,"Uncalibrated FH interaction");
  p.addRangeCheckedParam<Real>("ordered_PS_penalty",10.,"ordered_PS_penalty>0","Effective ordered-branch polymer exclusion, not measured partition data");
  p.addRangeCheckedParam<Real>("viscosity_PS_alpha",20.,"viscosity_PS_alpha>=0 & viscosity_PS_alpha<=100","Exploratory log-viscosity slope versus PS fraction");
  p.addRangeCheckedParam<Real>("polymer_mobility_ratio",.02,"polymer_mobility_ratio>=0","P-S exchange relative to C8-S; uncalibrated");
  p.addRangeCheckedParam<Real>("C8_PS_exchange_ratio",.02,"C8_PS_exchange_ratio>=0","B-P exchange permits sorting without solvent; uncalibrated");
  p.addRangeCheckedParam<Real>("minimum_solvent_fraction",.005,"minimum_solvent_fraction>0 & minimum_solvent_fraction<.1","Numerical residual liquid-volume floor; not a dry-film solvent measurement");
  p.addParam<Real>("initial_composition_wave",0.,"Mass-balanced C8/PS wave for verification only");
  p.addParam<bool>("nucleation_ideal_C8_reference",false,"CNT ln S = ln(C8/C8_sat) plus PS activity change; reduces exactly to the binary CNT at zero PS");
  p.addParam<bool>("binary_gradient_weighting",false,"Unweighted order-parameter divergence and concentration Laplacian, as in the verified binary solver");
  p.addParam<bool>("binary_BS_mobility",false,"C8-solvent exchange uses the verified binary mobility h*b*s*sqrt(s)*(s+b*15^(-2/3)), cell values averaged on faces; identical to the binary solver at zero PS");
  p.addParam<bool>("binary_limiter_reserves",false,"Keep C8 >= 1e-7 h and solvent >= 1e-5 h in the chemistry flux limiter, as in the verified binary solver");
  p.addParam<bool>("two_layer_partition",false,"Split each column into substrate and air-side layers in local equilibrium (FH energy plus surface fields); crystals, CNT and evaporation use the air-side layer");
  p.addParam<Real>("surface_PS_preference",.1,"Dimensionless surface-field amplitude attracting PS to the substrate (Z-model form); uncalibrated");
  p.addParam<Real>("surface_C8_preference",0.,"Dimensionless surface-field amplitude attracting C8 to the air side; zero keeps the PS-free limit identical to the one-layer model");
  p.addRangeCheckedParam<Real>("surface_range_um",.01,"surface_range_um>0","Decay length of the phenomenological surface fields");
  p.addParam<bool>("kinetic_viscosity_coupling",true,"Divide diffusion, CNT prefactor and growth by the viscosity ratio; false keeps viscosity in the capillary flow only");
  p.addRangeCheckedParam<unsigned int>("fv_threads",1,"fv_threads>0","Threads inside the native conservative FV integrator");
  p.addParam<bool>("shear_precursor_orientation",false,"Freely rotating 3D precursor Jeffery/Brownian histories; attached crystal axes remain fixed");
  p.addRangeCheckedParam<Real>("precursor_Dr_ref_s",100.,"precursor_Dr_ref_s>0","Uncalibrated rotational diffusion at initial concentration and film temperature");
  p.addRangeCheckedParam<Real>("precursor_aspect_ratio",3.,"precursor_aspect_ratio>=1","Assumed precursor hydrodynamic aspect ratio, not molecular crystal geometry");
  p.addRangeCheckedParam<Real>("precursor_height_fraction",1.,"precursor_height_fraction>=0 & precursor_height_fraction<=1","Representative advected layer z/h; 1 is the stress-free surface");
  p.addParam<Real>("precursor_to_crystal_axis_deg",0.,"Uncalibrated azimuth offset between precursor projection and model crystal a-axis");
  p.addRangeCheckedParam<Real>("orientation_history_step_s",.005,"orientation_history_step_s>0","Maximum spacing of saved liquid velocity/height/concentration histories");
  p.addRangeCheckedParam<Real>("orientation_angular_step",.01,"orientation_angular_step>0 & orientation_angular_step<=.02","Bound on (gradient norm+Dr)*angular integration step");
  p.addRangeCheckedParam<Real>("orientation_history_budget_MB",512.,"orientation_history_budget_MB>0","Explicit small-domain history memory budget; exceedance is an error");
  p.addRangeCheckedParam<Real>("precursor_flow_coupling",1.,"precursor_flow_coupling>=0 & precursor_flow_coupling<=1","Zero isolates Brownian angular randomness with identical stepping; one uses the reconstructed velocity gradient");
  p.addParam<bool>("thinfilm_flow",false,"Native capillary lubrication plus conservative solute advection in the substrate frame");
  p.addRangeCheckedParam<Real>("liquid_viscosity_Pa_s",0.000631,"liquid_viscosity_Pa_s>0","Pure-CB reference at 40 C; ink concentration correction is an effective closure");
  p.addRangeCheckedParam<Real>("liquid_surface_tension_N_m",0.033,"liquid_surface_tension_N_m>0","CB reference near room temperature; held constant in this isothermal pilot");
  p.addRangeCheckedParam<Real>("flow_step_s",0.001,"flow_step_s>0","Maximum hydrodynamic splitting interval, with adaptive advective CFL substeps");
  p.addRangeCheckedParam<Real>("flow_cfl",0.4,"flow_cfl>0 & flow_cfl<1","Donor-cell outgoing-volume budget for positivity");
  p.addRangeCheckedParam<Real>("viscosity_concentration_alpha",5.,"viscosity_concentration_alpha>=0","Uncalibrated ln(viscosity) slope versus total solute fraction");
  p.addRangeCheckedParam<Real>("ordered_permeability_power",4.,"ordered_permeability_power>=0","Effective order-dependent mobility suppression; eta is not a crystal volume fraction");
  p.addParam<Real>("flow_initial_height_amplitude_um",0.,"Cosine height perturbation for verification only; production uses zero");
  p.addRequiredParam<unsigned int>("nx","Cells in coating direction");
  p.addRequiredParam<unsigned int>("ny","Transverse cells");
  p.addParam<unsigned int>("channels",8,"Legacy orientation channels or unique-grain field capacity");
  p.addParam<bool>("continuous_grain_orientations",false,"Independent continuous angle and field per accepted grain; capacity exhaustion is an error");
  p.addRangeCheckedParam<Real>("birth_orientation_kappa",0.,"birth_orientation_kappa>=0","Uncalibrated optional axial von-Mises bias; zero gives continuous uniform angles");
  p.addParam<Real>("birth_orientation_axis_deg",0.,"Preferred model crystal a-axis for the optional angular bias, not an instrument phi angle");
  p.addRequiredParam<Real>("length_um","Coating length");
  p.addRequiredParam<Real>("transverse_um","Periodic transverse length");
  p.addParam<Real>("internal_dt_tilde",.003,"Explicit step in literature time units");
  p.addParam<Real>("end_s",5.,"End of the coating run");
  p.addParam<Real>("phi0",.327,"Initial thickness-averaged volume fraction");
  p.addParam<Real>("h0_tilde",.583,"Initial wet height / lambda");
  p.addParam<Real>("minimum_height_fraction",.02,"Numerical wet-height floor / initial height; zero removes this extra floor while retaining solute positivity");
  p.addParam<Real>("growth_rate_multiplier",1.,"Multiplier of retained Allen-Cahn kinetics; effective fit parameter, not a measured facet attachment rate");
  p.addParam<Real>("solute_diffusion_multiplier",1.,"Multiplier of retained conservative solute mobility");
  p.addParam<bool>("match_growth_liquidus",false,"Match effective quadratic crystal free energy to CNT liquid saturation by a common tangent");
  p.addParam<bool>("track_grain_lineage",false,"Trace accepted embryo IDs through actual order-parameter growth; no feedback into evolution");
  p.addParam<Real>("evaporation",.0266,"SI Table S1 evaporation coefficient");
  p.addParam<Real>("speed_um_s",258.35,"Speed of the moving evaporation boundary");
  p.addParam<Real>("border_um",32.4,"Initial evaporation boundary");
  p.addRangeCheckedParam<Real>("evaporation_gate_width_tilde",10.,"evaporation_gate_width_tilde>0","Width of the logistic evaporation onset behind the moving boundary, in lambda; 10 reproduces v4 exactly");
  p.addRangeCheckedParam<Real>("evaporation_kinetic_height_um",0.,"evaporation_kinetic_height_um>=0","One-sided evaporation: flux times (h0+K)/(h+K), so the initial wet film keeps ke and the thin film near the contact line evaporates up to (h0+K)/K times faster; 0 disables it (v5 behaviour)");
  p.addParam<bool>("blade_reservoir",false,"Keep the gap under the blade (x >= evaporation border + reservoir_offset_um) full at reservoir_height_um, without crystals, refilled by upwind plug flow of initial ink from the far end of the domain");
  p.addRangeCheckedParam<Real>("reservoir_height_um",5.,"reservoir_height_um>0","Liquid height under the blade (the blade gap)");
  p.addParam<Real>("reservoir_offset_um",0.,"Distance from the evaporation border to the reservoir edge");
  p.addParam<Real>("reservoir_pressure_Pa",0.,"Pressure shift in the reservoir; a meniscus spanning a gap g on wetting surfaces has about -2*gamma/g");
  p.addRangeCheckedParam<Real>("evaporation_per_width_um2_s",0.,"evaporation_per_width_um2_s>=0","If >0, rescale each row so its total evaporation equals this (vapour-diffusion-limited loss per unit contact-line length); 0 keeps the local ke flux");
  p.addParam<bool>("explicit_stability_guard",true,"v8: shorten the internal step so the explicit composition (fourth order) and order-parameter updates stay inside their linear stability limit");
  p.addRangeCheckedParam<Real>("explicit_stability_limit",1.2,"explicit_stability_limit>0 & explicit_stability_limit<=2","v8: largest allowed dt*rate (forward Euler is stable up to 2; 1.2 leaves no residual checkerboard at dx 0.4 um)");
  p.addParam<Real>("reservoir_initial_film_um",-1.,"With blade_reservoir: if >=0, start from the static meniscus h=(g-d)^2/g within d<g behind the reservoir edge, joined to a film of this height (um); <0 keeps the flat h0 film");
  p.addParam<bool>("viscoelastic_meniscus",false,"Enable polymer (PS) viscoelastic receding-meniscus pinning-depinning & normal-stress capillary coupling");
  p.addRangeCheckedParam<Real>("ve_relaxation_time_s",0.038,"ve_relaxation_time_s>0","Concentrated polymer meniscus viscoelastic network buildup relaxation time (s)");
  p.addRangeCheckedParam<Real>("ve_pinning_yield_um",8.2,"ve_pinning_yield_um>=0","Critical viscoelastic meniscus contact-line stretch before depinning slip (um)");
  p.addRangeCheckedParam<Real>("ve_normal_stress_Pa",22.0,"ve_normal_stress_Pa>=0","Viscoelastic meniscus normal-stress capillary suction modulus G_VE (Pa)");
  p.addRangeCheckedParam<Real>("ve_carreau_time_s",0.00045,"ve_carreau_time_s>0","Carreau-Yasuda shear-thinning relaxation time of concentrated meniscus skin (s)");
  p.addRangeCheckedParam<Real>("ve_carreau_exponent",0.26,"ve_carreau_exponent>0 & ve_carreau_exponent<=1","Carreau-Yasuda power-law shear-thinning exponent n");
  p.addRangeCheckedParam<Real>("stage_oscillation_amplitude_um",0.0,"stage_oscillation_amplitude_um>=0","Periodic stage translation oscillation amplitude A_osc (um)");
  p.addRangeCheckedParam<Real>("stage_oscillation_freq_Hz",0.0,"stage_oscillation_freq_Hz>=0","Periodic stage translation oscillation frequency f_osc (Hz)");
  p.addParam<Real>("lambda_um",3.24,"Literature length scale");
  p.addParam<Real>("tau_s",.00607,"Literature time scale");
  p.addParam<bool>("anisotropic",true,"Rounded convex crystal gradient energy");
  p.addParam<std::vector<Real>>("crystal_generators",{},"XY segment vectors of a literature Wulff polygon; relative anisotropy only");
  p.addParam<Real>("facet_rounding",.08,"Dimensionless numerical rounding of facet cusps, not a measured material parameter");
  p.addRequiredParam<std::vector<Real>>("orientations","Prescribed in-plane channel angles");
  p.addParam<FileName>("events_file","","Scheduled Poisson embryo attempts");
  p.addParam<Real>("seed_radius_tilde",0.,"Seeded verification only; zero in coating cases");
  p.addParam<std::string>("nucleation_model","scheduled","scheduled (legacy) or cnt (local heterogeneous classical nucleation)");
  p.addParam<Real>("film_temperature_K",298.15,"Prescribed film temperature; substrate temperature is a thin-film isothermal assumption");
  p.addParam<Real>("temperature_gradient_x_K_um",0.,"Prescribed film temperature gradient in x");
  p.addParam<Real>("temperature_gradient_y_K_um",0.,"Prescribed film temperature gradient in y");
  p.addParam<Real>("temperature_ramp_K_s",0.,"Prescribed film temperature ramp");
  p.addParam<Real>("nucleation_reference_K",298.15,"Reference temperature for solubility, gamma and prefactor");
  p.addParam<Real>("saturation_phi_ref",0.,"Measured saturation volume fraction at reference T; REQUIRED for CNT unless a table is supplied");
  p.addParam<Real>("dissolution_enthalpy_J_mol",0.,"van't Hoff dissolution enthalpy; fit from solubility measurements");
  p.addParam<std::vector<Real>>("solubility_temperatures_K",{},"Increasing measured temperature table; no extrapolation");
  p.addParam<std::vector<Real>>("solubility_phi",{},"Measured saturation volume fractions paired with temperatures");
  p.addParam<Real>("crystal_solution_gamma_J_m2",0.,"Absolute effective crystal-solution interface energy, NOT DFT vacuum facet energy");
  p.addParam<Real>("gamma_slope_J_m2_K",0.,"Temperature derivative of effective crystal-solution energy");
  p.addParam<Real>("molecular_volume_m3",0.,"Volume per molecule in the crystal in cubic meters");
  p.addParam<Real>("nucleation_contact_angle_deg",90.,"Effective spherical-cap nucleation angle; not a macroscopic solvent drop angle");
  p.addParam<Real>("nucleation_prefactor_um2_s",0.,"Areal kinetic prefactor at reference T in um^-2 s^-1; fit from birth counts");
  p.addParam<Real>("attachment_activation_J_mol",0.,"Molar activation energy of the prefactor");
  p.addParam<Real>("nucleation_activity_chi",0.,"Optional regular-solution activity coefficient; zero is ideal concentration supersaturation");
  p.addParam<unsigned int>("nucleation_random_seed",20261016,"Reproducible stochastic birth seed");
  p.addParam<Real>("numerical_nucleus_radius_um",2.,"Mesoscale representation radius, not the nanometer CNT critical radius");
  p.addParam<Real>("nucleation_occupancy_threshold",.1,"Suppress new births in already ordered cells");
  p.addParam<FileName>("nucleation_log","nucleation_events.csv","CSV of physical birth candidates, local state and mesoscale representation acceptance");
  return p;
}

CoatingFV::CoatingFV(const InputParameters & p)
  : GeneralUserObject(p),
    _ternary{getParam<Real>("N_C8"),getParam<Real>("N_PS"),getParam<Real>("chi_C8_PS"),getParam<Real>("chi_C8_CB"),getParam<Real>("chi_PS_CB"),getParam<Real>("ordered_PS_penalty"),getParam<bool>("nucleation_ideal_C8_reference")},
    _kinetic_viscosity(getParam<bool>("kinetic_viscosity_coupling")),
    _binary_reserves(getParam<bool>("binary_limiter_reserves")),
    _binary_BS_mobility(getParam<bool>("binary_BS_mobility")),
    _binary_gradients(getParam<bool>("binary_gradient_weighting")),
    _ps0(getParam<Real>("phi_PS_0")),_alphaP(getParam<Real>("viscosity_PS_alpha")),
    _P_mobility(getParam<Real>("polymer_mobility_ratio")),_BP_mobility(getParam<Real>("C8_PS_exchange_ratio")),
    _solvent_floor(getParam<Real>("minimum_solvent_fraction")),
    _psmass0(declareRestartableData<Real>("PS_mass0",0)),
    _p(declareRestartableData<std::vector<Real>>("PS_areal_volume")),
    _shear_orientation(getParam<bool>("shear_precursor_orientation")),
    _ori_Dr(getParam<Real>("precursor_Dr_ref_s")),
    _ori_aspect(getParam<Real>("precursor_aspect_ratio")),
    _ori_layer(getParam<Real>("precursor_height_fraction")),
    _ori_offset(getParam<Real>("precursor_to_crystal_axis_deg")),
    _ori_history_dt(getParam<Real>("orientation_history_step_s")),
    _ori_angular_step(getParam<Real>("orientation_angular_step")),
    _ori_budget_mb(getParam<Real>("orientation_history_budget_MB")),
    _ori_coupling(getParam<Real>("precursor_flow_coupling")),
    _ori_times(declareRestartableData<std::vector<Real>>("precursor_history_times")),
    _ori_history(declareRestartableData<std::vector<Real>>("precursor_fluid_history")),
    _ori_rng(declareRestartableData<std::vector<std::uint64_t>>("precursor_rng")),
    _ori_trajectories(declareRestartableData<unsigned long>("precursor_trajectories",0)),
    _ori_substeps(declareRestartableData<unsigned long>("precursor_substeps",0)),
    _flow(getParam<bool>("thinfilm_flow")),
    _viscosity(getParam<Real>("liquid_viscosity_Pa_s")),
    _surface_tension(getParam<Real>("liquid_surface_tension_N_m")),
    _flow_dt(getParam<Real>("flow_step_s")),
    _flow_cfl(getParam<Real>("flow_cfl")),
    _viscosity_alpha(getParam<Real>("viscosity_concentration_alpha")),
    _blocking_power(getParam<Real>("ordered_permeability_power")),
    _flow_pending(declareRestartableData<Real>("flow_pending_s",0)),
    _flow_steps(declareRestartableData<unsigned long>("flow_steps",0)),
    _flow_rejects(declareRestartableData<unsigned long>("flow_rejects",0)),
    _flow_residual(declareRestartableData<Real>("flow_residual",0)),
    _flow_u(declareRestartableData<std::vector<Real>>("flow_u_um_s")),
    _flow_v(declareRestartableData<std::vector<Real>>("flow_v_um_s")),
    _flow_p(declareRestartableData<std::vector<Real>>("flow_pressure_Pa")),
    _fv_threads(getParam<unsigned int>("fv_threads")), _nx(getParam<unsigned int>("nx")), _ny(getParam<unsigned int>("ny")),
    _nc(getParam<unsigned int>("channels")), _lx(getParam<Real>("length_um")),
    _ly(getParam<Real>("transverse_um")), _dx(_lx/_nx/getParam<Real>("lambda_um")),
    _dy(_ly/_ny/getParam<Real>("lambda_um")), _step(getParam<Real>("internal_dt_tilde")),
    _end(getParam<Real>("end_s")), _phi0(getParam<Real>("phi0")),
    _h0(getParam<Real>("h0_tilde")), _hfloor_fraction(getParam<Real>("minimum_height_fraction")),
    _ke(getParam<Real>("evaporation")),
    _speed(getParam<Real>("speed_um_s")), _xeb(getParam<Real>("border_um")),
    _lambda(getParam<Real>("lambda_um")), _tau(getParam<Real>("tau_s")),
    _aniso(getParam<bool>("anisotropic")),
    _growth_multiplier(getParam<Real>("growth_rate_multiplier")),
    _diffusion_multiplier(getParam<Real>("solute_diffusion_multiplier")),
    _match_liquidus(getParam<bool>("match_growth_liquidus")),
    _track_lineage(getParam<bool>("track_grain_lineage")),
    _lineage(declareRestartableData<std::vector<unsigned long>>("lineage")),
    _lineage_next(declareRestartableData<std::vector<unsigned long>>("lineage_next")),
    _owner(declareRestartableData<std::vector<unsigned int>>("owner")),
    _owner_next(declareRestartableData<std::vector<unsigned int>>("owner_next")),
    _birth_times(declareRestartableData<std::vector<Real>>("birth_times")),
    _channel_active(declareRestartableData<std::vector<bool>>("channel_active")),
    _angles(declareRestartableData<std::vector<Real>>("grain_angles",getParam<std::vector<Real>>("orientations"))),
    _grain_ids(declareRestartableData<std::vector<unsigned long>>("grain_ids")),
    _continuous_grains(getParam<bool>("continuous_grain_orientations")),
    _birth_kappa(getParam<Real>("birth_orientation_kappa")),
    _birth_axis(getParam<Real>("birth_orientation_axis_deg")),
    _generators(getParam<std::vector<Real>>("crystal_generators")),
    _rounding(getParam<Real>("facet_rounding")),
    _cnt(getParam<std::string>("nucleation_model")=="cnt"),
    _film_K(getParam<Real>("film_temperature_K")),
    _Tgx(getParam<Real>("temperature_gradient_x_K_um")),
    _Tgy(getParam<Real>("temperature_gradient_y_K_um")),
    _Tramp(getParam<Real>("temperature_ramp_K_s")),
    _cnt_radius(getParam<Real>("numerical_nucleus_radius_um")/_lambda),
    _cnt_occupancy(getParam<Real>("nucleation_occupancy_threshold")),
    _cnt_rate(declareRestartableData<std::vector<Real>>("cnt_rate")),
    _cnt_clock(declareRestartableData<std::vector<Real>>("cnt_clock")),
    _cnt_rng(declareRestartableData<std::vector<std::uint64_t>>("cnt_rng")),
    _cnt_events(declareRestartableData<unsigned long>("cnt_events", 0)),
    _cnt_rejections(declareRestartableData<unsigned long>("cnt_rejections", 0)),
    _cnt_expected(declareRestartableData<Real>("cnt_expected", 0)),
    _cnt_first(declareRestartableData<Real>("cnt_first", -1)),
    _time(declareRestartableData<Real>("time", 0)),
    _mass0(declareRestartableData<Real>("mass0", 0)),
    _solvent0(declareRestartableData<Real>("solvent0", 0)),
    _evaporated(declareRestartableData<Real>("evaporated", 0)),
    _onset(declareRestartableData<Real>("onset", -1)),
    _projection(declareRestartableData<Real>("projection", 0)),
    _maxlimit(declareRestartableData<Real>("maxlimit", 0)),
    _steps(declareRestartableData<unsigned long>("steps", 0)),
    _insertions(declareRestartableData<unsigned long>("insertions", 0)),
    _limited(declareRestartableData<unsigned long>("limited", 0)),
    _cursor(declareRestartableData<std::size_t>("cursor", 0)),
    _a(declareRestartableData<std::vector<Real>>("a")),
    _h(declareRestartableData<std::vector<Real>>("h")),
    _eta(declareRestartableData<std::vector<Real>>("eta")),
    _phi(declareRestartableData<std::vector<Real>>("phi")),
    _mu(declareRestartableData<std::vector<Real>>("mu")),
    _M(declareRestartableData<std::vector<Real>>("M")),
    _f(declareRestartableData<std::vector<Real>>("f")),
    _df(declareRestartableData<std::vector<Real>>("df")),
    _sum(declareRestartableData<std::vector<Real>>("sum")),
    _fa(declareRestartableData<std::vector<Real>>("fa")),
    _fb(declareRestartableData<std::vector<Real>>("fb")),
    _hn(declareRestartableData<std::vector<Real>>("hn")),
    _an(declareRestartableData<std::vector<Real>>("an")),
    _en(declareRestartableData<std::vector<Real>>("en")),
    _jx(declareRestartableData<std::vector<Real>>("jx")),
    _jy(declareRestartableData<std::vector<Real>>("jy")),
    _fx(declareRestartableData<std::vector<Real>>("fx")),
    _fy(declareRestartableData<std::vector<Real>>("fy")),
    _incoming(declareRestartableData<std::vector<Real>>("incoming")),
    _outgoing(declareRestartableData<std::vector<Real>>("outgoing")),
    _rin(declareRestartableData<std::vector<Real>>("rin")),
    _rout(declareRestartableData<std::vector<Real>>("rout")),
    _two_layer(getParam<bool>("two_layer_partition")),
    _wall{getParam<Real>("surface_PS_preference"),getParam<Real>("surface_C8_preference"),getParam<Real>("surface_range_um")/getParam<Real>("lambda_um")},
    _layer_u(declareRestartableData<std::vector<Real>>("layer_bottom_fraction")),
    _layer_b1(declareRestartableData<std::vector<Real>>("layer_bottom_C8")),
    _layer_p1(declareRestartableData<std::vector<Real>>("layer_bottom_PS")),
    _partition_residual(declareRestartableData<Real>("partition_residual_max",0)),
    _partition_unconverged(declareRestartableData<unsigned long>("partition_unconverged",0)),
    _gate_inv(1./getParam<Real>("evaporation_gate_width_tilde")),
    _kinetic_h_um(getParam<Real>("evaporation_kinetic_height_um")),
    _reservoir(getParam<bool>("blade_reservoir")),
    _res_h_um(getParam<Real>("reservoir_height_um")),
    _res_off_um(getParam<Real>("reservoir_offset_um")),
    _res_p(getParam<Real>("reservoir_pressure_Pa")),
    _qe_um2_s(getParam<Real>("evaporation_per_width_um2_s")),
    _res_a(declareRestartableData<Real>("reservoir_C8_supplied",0)),
    _res_ps(declareRestartableData<Real>("reservoir_PS_supplied",0)),
    _res_s(declareRestartableData<Real>("reservoir_solvent_supplied",0)),
    _res_film_um(getParam<Real>("reservoir_initial_film_um")),
    _flow_try(declareRestartableData<Real>("reservoir_flow_trial_dt",0)),
    _stab_guard(getParam<bool>("explicit_stability_guard")),_stab_limit(getParam<Real>("explicit_stability_limit")),
    _ve_meniscus(getParam<bool>("viscoelastic_meniscus")),
    _ve_tau_s(getParam<Real>("ve_relaxation_time_s")),
    _ve_yield_um(getParam<Real>("ve_pinning_yield_um")),
    _ve_G_Pa(getParam<Real>("ve_normal_stress_Pa")),
    _ve_cy_tau_s(getParam<Real>("ve_carreau_time_s")),
    _ve_cy_n(getParam<Real>("ve_carreau_exponent")),
    _osc_amp_um(getParam<Real>("stage_oscillation_amplitude_um")),
    _osc_freq_hz(getParam<Real>("stage_oscillation_freq_Hz")),
    _ve_x_men(declareRestartableData<Real>("ve_x_men_um", 0.0)),
    _ve_x_dry_eq(declareRestartableData<Real>("ve_x_dry_eq_um", 0.0)),
    _ve_stretch_um(declareRestartableData<Real>("ve_stretch_um", 0.0)),
    _ve_pin_state(declareRestartableData<Real>("ve_pin_state", 0.0)),
    _ve_gammadot_eff(declareRestartableData<Real>("ve_gammadot_eff", getParam<Real>("speed_um_s") / 0.35)),
    _ve_is_pinned(declareRestartableData<bool>("ve_is_pinned", true)),
    _ve_initialized(declareRestartableData<bool>("ve_initialized", false))
{
  if (_communicator.size()!=1) mooseError("CoatingFV currently runs on one MPI rank; use the FE kernels for distributed solves");
  if (!(_phi0>0 && _phi0<1 && _h0>0 && _hfloor_fraction>=0 && _hfloor_fraction<1))
    mooseError("Require phi0 in (0,1), h0_tilde>0 and minimum_height_fraction in [0,1)");
  if (!(_growth_multiplier>=0 && std::isfinite(_growth_multiplier) && _diffusion_multiplier>0 && std::isfinite(_diffusion_multiplier)))
    mooseError("Require finite growth_rate_multiplier>=0 and solute_diffusion_multiplier>0");
  if (_match_liquidus && !_cnt) paramError("match_growth_liquidus","The saturation model must be provided using CNT");
  if (_angles.size()!=_nc) paramError("orientations","Provide one angle per channel");
  if (_generators.empty()) _generators={1.05,0,0,.95};
  if (_generators.size()%2) paramError("crystal_generators","Provide x,y pairs");
  if (_rounding<=0) paramError("facet_rounding","Use positive numerical rounding");
  for (std::size_t l=0;l<_generators.size();l+=2)
    _generator_rho2.push_back(_rounding*_rounding*
      (_generators[l]*_generators[l]+_generators[l+1]*_generators[l+1]));
  // Angular mean removes the absolute DFT vacuum energy scale; the binary
  // free-energy density scale has not been calibrated for C8-BTBT solution.
  for (const auto v : make_range(512))
  {
    const Real a=2*libMesh::pi*v/512, cx=std::cos(a), cy=std::sin(a);
    for (std::size_t l=0;l<_generators.size();l+=2)
    {
      const Real gx=_generators[l], gy=_generators[l+1];
      _gradient_norm+=std::hypot(gx*cx+gy*cy,_rounding*std::hypot(gx,gy))/512;
    }
  }
  if (_gradient_norm<=0) paramError("crystal_generators","Wulff polygon must have nonzero extent");
  // v8: the checkerboard mode of a uniform order parameter sees the gradient energy of its own direction, (gamma/<gamma>)^2
  if (_aniso)
    for (const auto v : make_range(3600))
    {
      const Real a=2*libMesh::pi*v/3600, cx=std::cos(a), cy=std::sin(a);
      Real B=0;
      for (std::size_t l=0;l<_generators.size();l+=2)
      { const Real d=_generators[l]*cx+_generators[l+1]*cy; B+=std::sqrt(d*d+_generator_rho2[l/2]); }
      _aniso_gamma2=std::max(_aniso_gamma2,B*B/(_gradient_norm*_gradient_norm));
    }
  const auto n=_nx*_ny;
  if (getParam<std::string>("nucleation_model")!="scheduled" && !_cnt)
    paramError("nucleation_model","Choose scheduled or cnt");
  if (_cnt)
  {
    if (!getParam<FileName>("events_file").empty() || getParam<Real>("seed_radius_tilde")>0)
      paramError("nucleation_model","CNT coating requires no pre-generated schedule and no initial seed");
    _nucleation.reference_K=getParam<Real>("nucleation_reference_K");
    _nucleation.saturation_phi=getParam<Real>("saturation_phi_ref");
    _nucleation.dissolution_J_mol=getParam<Real>("dissolution_enthalpy_J_mol");
    _nucleation.table_K=getParam<std::vector<Real>>("solubility_temperatures_K");
    _nucleation.table_phi=getParam<std::vector<Real>>("solubility_phi");
    _nucleation.gamma_J_m2=getParam<Real>("crystal_solution_gamma_J_m2");
    _nucleation.gamma_slope=getParam<Real>("gamma_slope_J_m2_K");
    _nucleation.molecule_m3=getParam<Real>("molecular_volume_m3");
    _nucleation.angle_deg=getParam<Real>("nucleation_contact_angle_deg");
    _nucleation.prefactor_um2_s=getParam<Real>("nucleation_prefactor_um2_s");
    _nucleation.attachment_J_mol=getParam<Real>("attachment_activation_J_mol");
    _nucleation.activity_chi=getParam<Real>("nucleation_activity_chi");
    try
    {
      _nucleation.validate();
      _cnt_context=CoatingNucleation::context(_nucleation,_film_K);
      if (_match_liquidus) _beta_offset=CoatingGrowth::betaOffset(_cnt_context.saturation_phi);
      for (const Real t : {0.,_end})
        for (const Real x : {0.,_lx})
          for (const Real y : {0.,_ly})
            CoatingNucleation::evaluate(_nucleation,_phi0,temperature(x,y,t));
    }
    catch (const std::exception & error) { mooseError(error.what()); }
    if (_cnt_radius<=0 || _cnt_occupancy<=0 || _cnt_occupancy>=1)
      mooseError("Use positive numerical nucleus radius and occupancy threshold in (0,1)");
    _cnt_rng.resize(n); _cnt_clock.resize(n); _cnt_rate.assign(n,0);
    for (const auto q : make_range(n))
    {
      _cnt_rng[q]=std::uint64_t(getParam<unsigned int>("nucleation_random_seed"))^
        ((std::uint64_t(q)+1)*UINT64_C(0xd1342543de82ef95));
      _cnt_clock[q]=CoatingNucleation::exponential(_cnt_rng[q]);
    }
    // The log is opened after MOOSE restores the registered state.
  }
  _a.assign(n,_h0*_phi0); _h.assign(n,_h0); _eta.assign(n*_nc,0);
  if(_phi0+_ps0>=1 || _Tgx!=0 || _Tgy!=0 || _Tramp!=0)
    mooseError("Ternary XY pilot requires a valid initial simplex and a uniform isothermal film");
  const Real saturation=getParam<Real>("saturation_phi_ref");
  if(!(saturation>0 && saturation<1))mooseError("Ternary pilot requires a specified binary saturation reference");
  _beta_offset=CoatingTernaryThermo::betaOffset(saturation,_ternary);
  _p.assign(n,_h0*_ps0);
  if(_two_layer)
  {
    if(!_binary_BS_mobility)mooseError("two_layer_partition uses the layered binary C8-solvent mobility; set binary_BS_mobility=true");
    // Equal layers of the uniform ink: no stratification is prescribed.
    _layer_u.assign(n,.5);_layer_b1.assign(n,_phi0);_layer_p1.assign(n,_ps0);
    for(auto * v:{&_top_b,&_top_p,&_psi2,&_flow_fa,&_flow_fp})v->assign(n,0.);
    for(auto * v:{&_part_a,&_part_p,&_part_h,&_part_ord})v->assign(n,-1.);
  }
  for(auto * v:{&_pn,&_muP,&_dfP,&_px,&_py})v->resize(n);_donor.resize(3*n);
  _channel_active.assign(_nc,false);
  _grain_ids.assign(_nc,0);
  if (_continuous_grains && (!_cnt || !getParam<FileName>("events_file").empty() || getParam<Real>("seed_radius_tilde")>0))
    mooseError("Continuous grain mode requires CNT births and no prescribed seed or schedule");
  if (!std::isfinite(_birth_kappa) || !std::isfinite(_birth_axis)) mooseError("Angular parameters must be finite");
  for (auto * v : {&_phi,&_mu,&_M,&_f,&_df,&_sum,&_fa,&_fb,&_hn,&_an,
                   &_jx,&_jy,&_fx,&_fy,&_incoming,&_outgoing,&_rin,&_rout}) v->resize(n);
  _en.assign(n*_nc, 0.);
  if (_track_lineage)
  {
    _lineage.assign(n,0);_lineage_next.assign(n,0);_owner.assign(n,0);_owner_next.assign(n,0);
    _birth_times.assign(2,-1);
  }
  _flow_u.assign(n,0);_flow_v.assign(n,0);_flow_p.assign(n,0);
  if(_qe_um2_s>0)_sig.assign(n,0.);
  if(_reservoir && !std::isfinite(_res_p))paramError("reservoir_pressure_Pa","must be finite");
  if(!_reservoir && _res_p!=0)paramError("reservoir_pressure_Pa","is only used with blade_reservoir=true");
  if(_shear_orientation && (!_cnt || !_flow || _birth_kappa!=0))
    mooseError("Shear pilot requires CNT, flow and zero imposed angular bias");
  _ori_rng.resize(n);
  for(unsigned int q=0;q<n;++q)_ori_rng[q]=CoatingShearOrientation::mix(
    std::uint64_t(getParam<unsigned int>("nucleation_random_seed")) ^ (std::uint64_t(q)<<32) ^ 0x7368656172ULL);
  const Real perturb=getParam<Real>("flow_initial_height_amplitude_um")/_lambda;
  if (std::abs(perturb)>=0.1*_h0) mooseError("Height verification wave must be below ten percent");
  if (perturb!=0)
    for (unsigned int j=0;j<_ny;++j) for (unsigned int i=0;i<_nx;++i)
    { const auto q=j*_nx+i;_h[q]+=perturb*std::cos(libMesh::pi*(i+.5)/_nx);_a[q]=_phi0*_h[q];_p[q]=_ps0*_h[q]; }
  const Real wave=getParam<Real>("initial_composition_wave");
  if(wave!=0)for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i;const Real w=wave*std::cos(2*libMesh::pi*(i+.5)/_nx);
    _a[q]+=w*_h[q];_p[q]-=w*_h[q];
    if(!(_a[q]>0 && _p[q]>=0 && _a[q]+_p[q]<_h[q]))mooseError("Initial wave outside ternary simplex");
  }
  if(_reservoir && _res_film_um>=0)
  {
    // v7: start from the static meniscus of the gap (curvature 2/g, pressure -2 gamma/g) joined to a thin film, so the
    // first flow step does not have to drain a flat h0 film into the gap through a one-cell step.
    const Real edge=_xeb+_res_off_um,g=_res_h_um;
    // distances from the centre of the first gap cell, where the pinned meniscus has height g
    Real xr=edge;for(unsigned int i=0;i<_nx;++i)if((i+.5)*_dx>=edge/_lambda){xr=(i+.5)*_dx*_lambda;break;}
    if(!(_res_film_um<g))paramError("reservoir_initial_film_um","must be below reservoir_height_um");
    if(_res_film_um/_lambda<=_hfloor_fraction*_h0)paramError("reservoir_initial_film_um","must exceed the wet-height floor");
    for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
    {
      const auto q=j*_nx+i;const Real d=xr-(i+.5)*_dx*_lambda;
      const Real um=d<=0?g:std::max(_res_film_um,d<g?(g-d)*(g-d)/g:0.);
      _h[q]=um/_lambda;_a[q]=_phi0*_h[q];_p[q]=_ps0*_h[q];
    }
  }
  else if(_res_film_um>=0)paramError("reservoir_initial_film_um","is only used with blade_reservoir=true");
  _mass0=std::accumulate(_a.begin(),_a.end(),0.)*_dx*_dy;
  _psmass0=std::accumulate(_p.begin(),_p.end(),0.)*_dx*_dy;
  _solvent0=std::accumulate(_h.begin(),_h.end(),0.)*_dx*_dy-_mass0-_psmass0;
  if (_flow && comm().size()!=1) mooseError("This pilot hydrodynamic solver uses one MPI rank with FV threads");
  _chan_ilo.assign(_nc, int(_nx));
  _chan_ihi.assign(_nc, -1);
  _chan_j0.assign(_nc, 0);
  _chan_jlen.assign(_nc, 0);
  _cell_order.assign(n, 0.0);
  _cell_se2.assign(n, 0.0);
  _cell_wells.assign(n, 0.0);
  _cell_tot.assign(n, 0.0);
  _high_channel = _continuous_grains ? 0 : _nc;
  const Real radius=getParam<Real>("seed_radius_tilde");
  if (radius>0) { _channel_active[0]=true; _high_channel=std::max(_high_channel, 1u); }
  if (radius>0)
    for (const auto j : make_range(_ny))
      for (const auto i : make_range(_nx))
      {
        const auto q=j*_nx+i;
        _eta[q]=.25*(1-std::tanh((std::hypot((i+.5)*_dx-_lx/2/_lambda,
                        (j+.5)*_dy-_ly/2/_lambda)-radius)/.15));
        if (_track_lineage && _eta[q]>.1) { _lineage[q]=1;_birth_times[1]=0; }
      }
  if (!getParam<FileName>("events_file").empty())
  {
    std::ifstream stream(getParam<FileName>("events_file"));
    if (!stream) mooseError("Missing event schedule");
    Event e;
    while (stream>>e.t>>e.x>>e.y>>e.r>>e.channel)
    { e.t/=_tau; e.x/=_lambda; e.y/=_lambda; e.r/=_lambda; _schedule.push_back(e); }
  }
}


void CoatingFV::openNucleationLog()
{
  if (!_cnt || _cnt_log.is_open()) return;
  const auto path=getParam<FileName>("nucleation_log");
  if (_app.isRecovering())
  {
    if (_time<=0) mooseError("Recovery state was not restored before opening the nucleation log");
    std::ifstream input(path);
    if (input)
    {
      const std::string temporary=path+".recover.tmp";
      std::ofstream trimmed(temporary);
      std::string line;
      if (std::getline(input,line))
      {
        trimmed<<line<<'\n';
        unsigned long last_id=0;
        while (std::getline(input,line))
        {
          const auto comma=line.find(',');
          if (comma==std::string::npos) continue;
          unsigned long id=0;
          try { id=std::stoul(line.substr(0,comma)); } catch (...) { continue; }
          if (id>_cnt_events) break;
          if (id<=last_id) continue;
          trimmed<<line<<'\n';
          last_id=id;
        }
      }
      trimmed.close(); input.close();
      std::rename(temporary.c_str(),path.c_str());
    }
    _cnt_log.open(path,std::ios::app);
  }
  else
  {
    _cnt_log.open(path);
    _cnt_log<<"id,time_s,x_um,y_um,channel,temperature_K,phi,supersaturation,rate_um2_s,barrier_kT,critical_radius_nm,numerical_radius_um,represented,theta_deg,precursor_accumulated_gradient,precursor_max_Pe,precursor_pz2,vertical_shear_at_birth_s,precursor_substeps,PS_fraction,viscosity_Pa_s\n";
  }
  if (!_cnt_log) mooseError("Cannot write nucleation event log");
  _cnt_log<<std::setprecision(16);
}

void CoatingFV::insertEvents()
{
  while (_cursor<_schedule.size() && _schedule[_cursor].t<=_time+1e-10)
    insertEmbryo(_schedule[_cursor++]);
}

bool CoatingFV::insertEmbryo(const Event & e,unsigned int * actual_channel)
{
    const auto n=_nx*_ny;
    const Real reach=e.r+.6;
    const int ilo=std::max(0,int(std::floor((e.x-reach)/_dx)));
    const int ihi=std::min(int(_nx)-1,int(std::floor((e.x+reach)/_dx)));
    const int j_center=int(std::floor(e.y/_dy));
    const int j_rad=int(std::ceil(reach/_dy))+2;
    const bool full_y_ins=(2*j_rad+1>=int(_ny));
    const int j_cnt=full_y_ins?int(_ny):(2*j_rad+1);
    const int j_start=full_y_ins?0:(((j_center-j_rad)%int(_ny)+int(_ny))%int(_ny));
    std::vector<Real> local(_nc,0);
    bool occupied=false;
    for (int dj=0;dj<j_cnt;++dj)
    {
      const unsigned int j=static_cast<unsigned int>((j_start+dj)%int(_ny));
      for (int i=ilo;i<=ihi;++i)
      {
        const Real raw=std::abs((j+.5)*_dy-e.y), ydist=std::min(raw,_ly/_lambda-raw);
        if (std::hypot((i+.5)*_dx-e.x,ydist)>e.r) continue;
        Real sum=0;
        for (const auto k : make_range(_continuous_grains ? _high_channel : _nc))
          if (_channel_active[k] && i>=_chan_ilo[k] && i<=_chan_ihi[k] && inChanY(j,_chan_j0[k],_chan_jlen[k]))
          { Real v=_eta[k*n+j*_nx+i]; sum+=v; local[k]+=v; }
        occupied|=sum>(_cnt?_cnt_occupancy:.1);
      }
    }
    if (occupied) return false;
    unsigned int chosen=e.channel%_nc;
    if (_continuous_grains)
    {
      chosen=0;
      while (chosen<_nc && _channel_active[chosen]) ++chosen;
      if (chosen==_nc) mooseError("Unique-grain field capacity exhausted; no grain or angle is merged silently");
      _angles[chosen]=e.theta;
      _grain_ids[chosen]=e.id;
    }
    // In the new matched model a birth orientation is an independent draw.
    // Neighboring weak tails must not reroute it to an unused display color.
    if (!_continuous_grains && !_match_liquidus && local[chosen]>1e-5)
      chosen=std::min_element(local.begin(),local.end())-local.begin();
    const bool was_active=_channel_active[chosen];
    _channel_active[chosen]=true;
    _high_channel = std::max(_high_channel, chosen + 1);
    const int box_ilo = std::max(0, ilo - 2);
    const int box_ihi = std::min(int(_nx) - 1, ihi + 2);
    if (!was_active || _continuous_grains)
    {
      _chan_ilo[chosen] = box_ilo;
      _chan_ihi[chosen] = box_ihi;
      _chan_j0[chosen] = j_start;
      _chan_jlen[chosen] = j_cnt;
    }
    else
    {
      _chan_ilo[chosen] = std::min(_chan_ilo[chosen], box_ilo);
      _chan_ihi[chosen] = std::max(_chan_ihi[chosen], box_ihi);
      _chan_j0[chosen] = 0;
      _chan_jlen[chosen] = int(_ny);
    }
    if (actual_channel) *actual_channel=chosen;
    for (int dj=0;dj<j_cnt;++dj)
    {
      const unsigned int j=static_cast<unsigned int>((j_start+dj)%int(_ny));
      for (int i=ilo;i<=ihi;++i)
      {
        const Real raw=std::abs((j+.5)*_dy-e.y), ydist=std::min(raw,_ly/_lambda-raw);
        const Real r=std::hypot((i+.5)*_dx-e.x,ydist);
        if (r>reach) continue;
        const auto q=j*_nx+i;
        auto & v=_eta[chosen*n+q];
        const Real profile=.25*(1-std::tanh((r-e.r)/.15));
        if (_track_lineage && e.id && profile>.1 && profile>v)
        {
          Real maximum=0;
          for (const auto k : make_range(_continuous_grains ? _high_channel : _nc))
            if (_channel_active[k] && i>=_chan_ilo[k] && i<=_chan_ihi[k] && inChanY(j,_chan_j0[k],_chan_jlen[k]))
              maximum=std::max(maximum,_eta[k*n+q]);
          if (profile>=maximum) { _lineage[q]=e.id;_owner[q]=chosen; }
        }
        v=std::max(v,profile);
      }
    }
    ++_insertions;
    return true;
}

Real CoatingFV::temperature(Real x,Real y,Real t) const
{
  return _film_K+_Tgx*x+_Tgy*y+_Tramp*t;
}

CoatingNucleation::State CoatingFV::nucleationState(Real phi,Real T,Real ps) const
{
  const auto ctx=(_Tgx==0 && _Tgy==0 && _Tramp==0)?_cnt_context:CoatingNucleation::context(_nucleation,T);
  const Real p_safe=std::clamp(ps,0.,1.-2e-12);
  const Real b_safe=std::clamp(phi,1e-12,1.-p_safe-1e-12);
  const Real logS=CoatingTernaryThermo::logSupersaturation(b_safe,p_safe,ctx.saturation_phi,_ternary);
  CoatingNucleation::State state;state.saturation_phi=ctx.saturation_phi;state.S=std::exp(logS);
  if(logS<=0)return state;
  state.critical_nm=ctx.critical_factor_nm/logS;state.barrier_kT=ctx.barrier_factor/(logS*logS);
  state.rate_um2_s=std::exp(ctx.log_prefactor-state.barrier_kT)/kineticViscosity(phi,ps);
  return state;
}

Real CoatingFV::prepareNucleation(Real dt)
{
  const Real area=_dx*_dy*_lambda*_lambda;
  #pragma omp parallel for num_threads(_fv_threads) schedule(static) reduction(min:dt)
  for (unsigned int q=0;q<_nx*_ny;++q)
  {
    const Real sum=_sum[q];
    _cnt_rate[q]=0;
    if (sum>_cnt_occupancy) continue;
    const Real T=temperature((q%_nx+.5)*_dx*_lambda,(q/_nx+.5)*_dy*_lambda,_time*_tau);
    _cnt_rate[q]=nucleationState(topB(q),T,topP(q)).rate_um2_s;
    if (_cnt_rate[q]>0) dt=std::min(dt,_cnt_clock[q]/(_cnt_rate[q]*area*_tau));
  }
  return dt;
}

void CoatingFV::finishNucleation(Real dt)
{
  const Real exposure=_dx*_dy*_lambda*_lambda*dt*_tau;
  Real expected=0;
  #pragma omp parallel for num_threads(_fv_threads) schedule(static) reduction(+:expected)
  for (unsigned int q=0;q<_nx*_ny;++q)
  {
    const Real increment=_cnt_rate[q]*exposure;
    expected+=increment; _cnt_clock[q]-=increment;
  }
  _cnt_expected+=expected;
  // Serial order preserves RNG streams, occupancy checks and accepted origins.
  for (const auto q : make_range(_nx*_ny))
  {
    if (_cnt_rate[q]<=0 || _cnt_clock[q]>1e-10) continue;
    ++_cnt_events;
    if (_cnt_first<0) _cnt_first=_time*_tau;
    const Real x=(q%_nx+CoatingNucleation::uniform(_cnt_rng[q]))*_dx;
    const Real y=(q/_nx+CoatingNucleation::uniform(_cnt_rng[q]))*_dy;
    const Real T=temperature((q%_nx+.5)*_dx*_lambda,(q/_nx+.5)*_dy*_lambda,_time*_tau);
    partitionCell(q);
    const Real phi=topB(q);
    const auto state=nucleationState(phi,T,topP(q));
    const Real radius=std::max(_cnt_radius,1.05*state.critical_nm*.001/_lambda);
    const Real draw=CoatingNucleation::uniform(_cnt_rng[q]);
    unsigned int channel=std::min(_nc-1,unsigned(draw*_nc));
    Real theta=_continuous_grains?180*draw:_angles[channel];
    if (_continuous_grains && _birth_kappa>0)
    {
      // Rejection sampling changes the angular distribution only. The
      // integrated CNT hazard remains independent of its normalization.
      while (std::log(CoatingNucleation::uniform(_cnt_rng[q]))>
             _birth_kappa*(std::cos(2*(theta-_birth_axis)*libMesh::pi/180)-1))
        theta=180*CoatingNucleation::uniform(_cnt_rng[q]);
    }
    if(_shear_orientation)
    {
      theta=precursorAngle(q,x*_lambda,y*_lambda);
      if(!_continuous_grains)
      {
        const Real wrapped = theta - 180.0 * std::floor(theta / 180.0);
        channel = static_cast<unsigned int>(std::floor(wrapped / (180.0 / _nc) + 0.5)) % _nc;
        theta = _angles[channel];
      }
    }
    const bool inserted=state.S>1 && insertEmbryo(Event{_time,x,y,radius,channel,_cnt_events,theta},&channel);
    if (_track_lineage && inserted)
    {
      if (_birth_times.size()<=_cnt_events) _birth_times.resize(_cnt_events+1,-1);
      _birth_times[_cnt_events]=_time*_tau;
    }
    _cnt_rejections+=!inserted;
    _cnt_log<<_cnt_events<<','<<_time*_tau<<','<<x*_lambda<<','<<y*_lambda<<','<<channel
      <<','<<T<<','<<phi<<','<<state.S<<','<<state.rate_um2_s<<','<<state.barrier_kT
      <<','<<state.critical_nm<<','<<radius*_lambda<<','<<inserted<<','<<theta
      <<','<<_ori_birth_strain<<','<<_ori_birth_maxPe<<','<<_ori_birth_pz2
      <<','<<_ori_birth_surface_shear<<','<<_ori_birth_steps<<','<<topP(q)<<','<<_viscosity*relativeViscosity(phi,topP(q))<<'\n';
    _cnt_clock[q]=CoatingNucleation::exponential(_cnt_rng[q]);
  }
  _cnt_log.flush();
}

void CoatingFV::partitionLayers(bool force)
{
  if(!_two_layer)return;
  const unsigned int n=_nx*_ny;Real worst=0;unsigned long missed=0;
  #pragma omp parallel for num_threads(_fv_threads) schedule(dynamic,256) reduction(max:worst) reduction(+:missed)
  for(unsigned int q=0;q<n;++q)
  {
    const Real aq=_a[q], pq=_p[q], hq=_h[q], oq=cellOrder(q);
    if(!force && _part_h[q]>0. &&
       std::abs(aq-_part_a[q])<=1e-7*hq &&
       std::abs(pq-_part_p[q])<=1e-7*hq &&
       std::abs(hq-_part_h[q])<=5e-7*hq &&
       std::abs(oq-_part_ord[q])<=1e-5)
      continue;
    const Real u0=_layer_u[q],b0=_layer_b1[q],p0=_layer_p1[q];
    const auto r=CoatingTwoLayer::partition(aq,pq,hq,u0,b0,p0,_ternary,_wall,1e-6,100,oq,_beta_offset);
    _layer_u[q]=r.h1/hq;_layer_b1[q]=r.b1;_layer_p1[q]=r.p1;
    _top_b[q]=r.b2;_top_p[q]=r.p2;_psi2[q]=r.psi2;
    _part_a[q]=aq;_part_p[q]=pq;_part_h[q]=hq;_part_ord[q]=oq;
    worst=std::max(worst,r.residual);missed+=!r.converged;
    if(!r.converged)
    {
      #pragma omp critical(partition_report)
      if(_partition_reports<20)
      {
        ++_partition_reports;
        std::fprintf(stderr,"PARTITION_UNCONVERGED t=%.17g q=%u a=%.17g p=%.17g h=%.17g u0=%.17g b10=%.17g p10=%.17g -> res=%.3e it=%d h1=%.17g b1=%.17g p1=%.17g b2=%.17g p2=%.17g\n",
          _time*_tau,q,_a[q],_p[q],_h[q],u0,b0,p0,r.residual,r.iterations,r.h1,r.b1,r.p1,r.b2,r.p2);
      }
    }
  }
  _partition_residual=std::max(_partition_residual,worst);_partition_unconverged+=missed;
}

// v8: largest linear decay rate of the explicit updates over all cells (forward Euler is stable for dt*rate <= 2).
// Composition: flux M grad(mu), mu = df - 0.39 lap(c): checkerboard rate M L (f'' + 0.39 L), L = 4/dx^2 + 4/dy^2, with
// the face mobilities of advance() taken per cell (per unit height) and the curvature of the liquid/ordered branch at the
// air-side composition. Order parameter (once a channel is active): M_eta (2*0.217 A L + 20), the constant bounding the
// double-well and driving-force terms. With h-weighted Laplacians L is scaled by the largest face/cell height ratio.
void CoatingFV::computeExplicitRates(Real & comp_rate, Real & eta_rate) const
{
  const unsigned int n=_nx*_ny;
  bool active=false;
  for(unsigned int k=0;k<(_continuous_grains?_high_channel:_nc);++k)if(_channel_active[k]){active=true;break;}
  const Real m0=_diffusion_multiplier*.577*15*std::pow(15.,-1./3),L0=4/(_dx*_dx)+4/(_dy*_dy);
  const auto & t=_ternary;
  Real worst_comp=0, worst_eta=0;
  #pragma omp parallel for num_threads(_fv_threads) reduction(max:worst_comp,worst_eta) schedule(static)
  for(unsigned int q=0;q<n;++q)
  {
    const unsigned int i=q%_nx,j=q/_nx;
    Real w=1;
    if(!_binary_gradients)
    {
      const unsigned int r[4]={j*_nx+std::min(i+1,_nx-1),j*_nx+(i?i-1:0),((j+1)%_ny)*_nx+i,((j+_ny-1)%_ny)*_nx+i};
      for(const auto k : r)w=std::max(w,.5*(_h[q]+_h[k])/_h[q]);
    }
    const Real L=L0*w,h=_h[q],b=_a[q]/h,p=_p[q]/h;
    auto layerBS=[&](Real hh,Real bb,Real pp)
    {const Real ss=std::max(1-bb-pp,0.);return hh*bb*ss*std::sqrt(ss)*(ss+bb*std::pow(15.,-2./3))/kineticViscosity(bb,pp);};
    Real mBS,mPS,mBP;
    if(_two_layer && _p[q]>0)
    {
      const Real h1=_layer_u[q]*h,b1=_layer_b1[q],p1=_layer_p1[q],b2=_top_b[q],p2=_top_p[q];
      mBS=_binary_BS_mobility?layerBS(h1,b1,p1)+layerBS(h-h1,b2,p2):h*b*std::max(1-b-p,0.)/kineticViscosity(b,p);
      mPS=h1*p1*std::max(1-b1-p1,0.)/kineticViscosity(b1,p1)+(h-h1)*p2*std::max(1-b2-p2,0.)/kineticViscosity(b2,p2);
      mBP=h1*b1*p1/kineticViscosity(b1,p1)+(h-h1)*b2*p2/kineticViscosity(b2,p2);
    }
    else
    {
      const Real s=std::max(1-b-p,0.),v=kineticViscosity(b,p);
      mBS=_binary_BS_mobility?layerBS(h,b,p):h*b*s/v; mPS=h*p*s/v; mBP=h*b*p/v;
    }
    mBS*=m0/h; mPS*=m0/h; mBP*=m0/h;
    const Real order=cellOrder(q);
    auto curv=[&](Real bb,Real pp,int kind)
    {
      bb=std::max(bb,1e-12);pp=std::max(pp,1e-300);const Real ss=std::max(1-bb-pp,1e-12);
      if(kind==0)return (1-order)*std::max(1/(t.NB*bb)+1/ss-2*t.chiBS,1e-12)+order*5;
      if(kind==1)return (1-order)*std::max(1/(t.NP*pp)+1/ss-2*t.chiPS,1e-12)+order*t.KP;
      return (1-order)*std::max(1/(t.NB*bb)+1/(t.NP*pp)-2*t.chiBP,1e-12)+order*(5+t.KP);
    };
    auto column=[&](int kind)
    {
      if(!(_two_layer && _p[q]>0))return curv(b,p,kind);
      const Real u=_layer_u[q];
      return 1/(u/curv(_layer_b1[q],_layer_p1[q],kind)+(1-u)/curv(_top_b[q],_top_p[q],kind));
    };
    const Real rBS=mBS*L*(column(0)+.39*L),rPS=_P_mobility*mPS*L*(column(1)+.39*L),rBP=_BP_mobility*mBP*L*(column(2)+.78*L);
    worst_comp=std::max(worst_comp, std::max(rBS+rBP, rPS+rBP));
    if(active)
      worst_eta=std::max(worst_eta, _growth_multiplier*std::sqrt(std::max(1-topB(q)-topP(q),0.))/kineticViscosity(topB(q),topP(q))*(2*.217*_aniso_gamma2*L+20));
  }
  comp_rate = worst_comp;
  eta_rate = worst_eta;
}

Real CoatingFV::explicitRate() const
{
  Real rc=0, re=0;
  computeExplicitRates(rc, re);
  return std::max(rc, re);
}
void CoatingFV::refreshCellOrder()
{
  const unsigned int n=_nx*_ny;
  const unsigned int khigh=_continuous_grains?_high_channel:_nc;
  #pragma omp parallel for num_threads(_fv_threads) schedule(static)
  for(unsigned int j=0;j<_ny;++j)
  {
    const unsigned int row=j*_nx;
    for(unsigned int i=0;i<_nx;++i)
    {
      const unsigned int q=row+i;
      _cell_order[q]=0.; _sum[q]=0.; _cell_se2[q]=0.; _cell_wells[q]=0.;
    }
    for(unsigned int k=0;k<khigh;++k)
    {
      if(!_channel_active[k] || !inChanY(j,_chan_j0[k],_chan_jlen[k]))continue;
      const int ilo=std::max(0,_chan_ilo[k]);
      const int ihi=std::min(int(_nx)-1,_chan_ihi[k]);
      for(int ii=ilo;ii<=ihi;++ii)
      {
        const unsigned int q=row+static_cast<unsigned int>(ii);
        const Real e=_eta[k*n+q];
        if(e<=0.)continue;
        _cell_order[q]+=e*e*e*(10.-15.*e+6.*e*e);
        _sum[q]+=e;
        _cell_se2[q]+=e*e;
        _cell_wells[q]+=e*e*(1.-e)*(1.-e);
      }
    }
    for(unsigned int i=0;i<_nx;++i)
      _cell_order[row+i]=std::clamp(_cell_order[row+i],0.,1.);
  }
}

Real CoatingFV::cellOrder(unsigned int q) const
{
  return _cell_order[q];
}

Real CoatingFV::stageXUm(Real t_s) const
{
  return _xeb + _speed * t_s + (_osc_amp_um > 0. && _osc_freq_hz > 0. ? _osc_amp_um * std::sin(2. * libMesh::pi * _osc_freq_hz * t_s) : 0.);
}

Real CoatingFV::stageOscVelUmS(Real t_s) const
{
  return (_osc_amp_um > 0. && _osc_freq_hz > 0.) ? (2. * libMesh::pi * _osc_freq_hz * _osc_amp_um * std::cos(2. * libMesh::pi * _osc_freq_hz * t_s)) : 0.;
}

void CoatingFV::advanceViscoelasticMeniscus(Real dt_s)
{
  const Real t_s = _time * _tau;
  if (!_ve_meniscus)
  {
    _ve_x_men = stageXUm(t_s);
    _ve_x_dry_eq = _ve_x_men;
    _ve_stretch_um = 0.;
    _ve_pin_state = 0.;
    _ve_cy_factor = 1.;
    _ve_phi_ps_factor = 0.;
    _ve_is_pinned = false;
    return;
  }

  // Track receding semidilute meniscus contact line (s_men = 0.915, just ahead of supersaturated crystal front)
  // and maximum transverse-averaged polymer concentration in the evaporating meniscus
  const Real dx_um = _dx * _lambda;
  if ((_steps & 7UL) == 0 || !_ve_initialized)
  {
    const Real s_men = 0.915;
    const unsigned int i_max = std::min(_nx - 1, unsigned(std::max(1., (_xeb + _speed * t_s + 25.) / dx_um)));
    Real s_prev = 1.0, p_max = 0.0, x_eq = 0.0;
    bool found = false, left_conc = false;
    for (unsigned int i = 0; i <= i_max; ++i)
    {
      Real s_sum = 0., p_sum = 0.;
      for (unsigned int j = 0; j < _ny; ++j)
      {
        const unsigned int q = j * _nx + i;
        const Real b = _a[q] / _h[q], p = _p[q] / _h[q];
        s_sum += 1. - b - p;
        p_sum += p;
      }
      const Real s_bar = s_sum / _ny;
      const Real p_bar = p_sum / _ny;
      if (s_bar > 0.03 && s_bar < 0.985) p_max = std::max(p_max, p_bar);
      if (i == 0 && s_bar < s_men) left_conc = true;
      if (!found && i > 0 && s_prev < s_men && s_bar >= s_men)
      {
        const Real frac = std::clamp((s_men - s_prev) / std::max(1e-12, s_bar - s_prev), 0., 1.);
        x_eq = (Real(i) - 0.5 + frac) * dx_um;
        found = true;
      }
      s_prev = s_bar;
    }
    if (!found && left_conc && s_prev < s_men)
      x_eq = (Real(i_max) + 0.5) * dx_um;
    _ve_x_dry_eq = x_eq;
    _ve_p_men_cached = p_max;
  }
  else if (_ve_initialized && _ve_x_dry_eq > 0.)
  {
    _ve_x_dry_eq += dt_s * _speed;
  }

  // Semidilute overlap threshold phi* = 0.0040 (identically 0 for PS=0 Newtonian control and unconcentrated bulk ink!)
  const Real dp_ov = std::max(0., _ve_p_men_cached - 0.0040);
  _ve_phi_ps_factor = dp_ov > 0. ? ((dp_ov * dp_ov) / (dp_ov * dp_ov + 0.0020 * 0.0020)) : 0.;

  // Viscoelastic shear-rate memory ODE & Carreau-Yasuda oscillatory shear-thinning in meniscus wedge (H_wedge ~ 0.35 um)
  const Real v_osc = stageOscVelUmS(t_s);
  const Real gd_inst = std::abs(_speed + v_osc) / 0.35;
  const Real a_mem = 1. - std::exp(-dt_s / 0.015);
  _ve_gammadot_eff += a_mem * (gd_inst - _ve_gammadot_eff);
  _ve_cy_factor = std::pow(1. + (_ve_cy_tau_s * _ve_gammadot_eff) * (_ve_cy_tau_s * _ve_gammadot_eff), -0.5 * (1. - _ve_cy_n));

  if (_ve_phi_ps_factor <= 1e-6)
  {
    _ve_stretch_um = 0.;
    _ve_x_men = _ve_x_dry_eq;
    _ve_pin_state = 0.;
    _ve_is_pinned = true;
    return;
  }

  if (!_ve_initialized)
  {
    _ve_stretch_um = 0.;
    _ve_pin_state = 0.25;
    _ve_is_pinned = true;
    _ve_initialized = true;
  }

  // Exact exponential Maxwell-Bingham viscoelastic contact-line stretch & depinning relaxation ODE
  const Real yield_eff = _ve_yield_um * _ve_phi_ps_factor * _ve_cy_factor;
  if (_ve_is_pinned)
  {
    _ve_pin_state = 1. - (1. - _ve_pin_state) * std::exp(-dt_s / _ve_tau_s);
    const Real v_stretch = (0.88 * _ve_cy_factor) * _speed + v_osc;
    const Real tau_M = 0.30;
    const Real dM = std::exp(-dt_s / tau_M);
    _ve_stretch_um = _ve_stretch_um * dM + v_stretch * tau_M * (1. - dM);
    if (std::abs(_ve_stretch_um) >= yield_eff)
      _ve_is_pinned = false;
  }
  else
  {
    const Real tau_slip = std::max(0.0022, 0.85 * _flow_dt);
    const Real decay = std::exp(-dt_s / tau_slip);
    _ve_stretch_um *= decay;
    _ve_pin_state *= decay;
    if (std::abs(_ve_stretch_um) <= 0.25 && std::abs(v_osc) <= 2.2 * _speed)
      _ve_is_pinned = true;
  }
  _ve_x_men = _ve_x_dry_eq - _ve_stretch_um;
}
void CoatingFV::partitionCell(unsigned int q)
{
  if(!_two_layer)return;
  const auto r=CoatingTwoLayer::partition(_a[q],_p[q],_h[q],_layer_u[q],_layer_b1[q],_layer_p1[q],_ternary,_wall,1e-6,100,cellOrder(q),_beta_offset);
  _layer_u[q]=r.h1/_h[q];_layer_b1[q]=r.b1;_layer_p1[q]=r.p1;
  _top_b[q]=r.b2;_top_p[q]=r.p2;_psi2[q]=r.psi2;
  _partition_residual=std::max(_partition_residual,r.residual);_partition_unconverged+=!r.converged;
}

void CoatingFV::execute()
{
  openNucleationLog();
  if (_steps > 0 && _high_channel == 0)
  {
    const unsigned int n = _nx * _ny;
    for (unsigned int k = 0; k < _nc; ++k)
      if (_channel_active[k])
      {
        int ilo = int(_nx), ihi = -1;
        std::vector<char> rhit(_ny, 0);
        for (unsigned int j = 0; j < _ny; ++j)
          for (unsigned int i = 0; i < _nx; ++i)
            if (_eta[k * n + j * _nx + i] > 1e-13)
            {
              if (int(i) < ilo) ilo = int(i);
              if (int(i) > ihi) ihi = int(i);
              rhit[j] = 1;
            }
        if (ihi >= ilo)
        {
          _high_channel = k + 1;
          _chan_ilo[k] = ilo;
          _chan_ihi[k] = ihi;
          int best_gap = 0, best_end = 0, cur_gap = 0;
          for (unsigned int t = 0; t < 2 * _ny; ++t)
          {
            if (!rhit[t % _ny])
            {
              ++cur_gap;
              if (cur_gap > best_gap && cur_gap <= int(_ny)) { best_gap = cur_gap; best_end = int(t % _ny); }
            }
            else cur_gap = 0;
          }
          if (best_gap <= 4) { _chan_j0[k] = 0; _chan_jlen[k] = int(_ny); }
          else { _chan_j0[k] = (best_end + 1) % int(_ny); _chan_jlen[k] = int(_ny) - best_gap; }
        }
        else
        {
          _channel_active[k] = false;
          _chan_ilo[k] = int(_nx); _chan_ihi[k] = -1; _chan_j0[k] = 0; _chan_jlen[k] = 0;
        }
      }
  }
  refreshCellOrder();
  applyReservoir();
  partitionLayers();
  if(_shear_orientation && _ori_times.empty())recordOrientationHistory();
  const Real target=std::min(_t,_end)/_tau;
  while (_time<target-1e-11)
  {
    if (!_cnt) insertEvents();
    refreshCellOrder();
    const unsigned long part_mask = (_step >= 0.01) ? 7UL : 63UL;
    partitionLayers((_steps & part_mask) == 0);
    Real dt=std::min(_step,target-_time);
    // v8: keep the explicit composition and order-parameter updates inside their stability limit
    if (_stab_guard)
    {
      const unsigned long stab_mask = (_step >= 0.01) ? 1UL : 15UL;
      const Real stab_pad = (_step >= 0.01) ? 1.15 : 1.06;
      if ((_steps & stab_mask) == 0 || _cached_exp_rate <= 0.)
      {
        Real rc=0., re=0.;
        computeExplicitRates(rc, re);
        _cached_exp_rate = stab_pad * rc;
        _cached_eta_rate = stab_pad * re;
      }
      const Real rate = _cached_exp_rate;
      _stab_number_max=std::max(_stab_number_max,_step*std::max(rate,_cached_eta_rate));
      if (rate>0 && dt*rate>_stab_limit) { dt=_stab_limit/rate; ++_stab_limited_steps; _stab_dt_min=_stab_dt_min>0?std::min(_stab_dt_min,dt):dt; }
    }
    // Events land exactly at a substep boundary, independent of output sampling.
    if (_cursor<_schedule.size() && _schedule[_cursor].t>_time+1e-10)
      dt=std::min(dt,_schedule[_cursor].t-_time);
    if (_flow) dt=std::min(dt,(_flow_dt-_flow_pending)/_tau);
    if (_cnt) dt=prepareNucleation(dt);
    if (!(dt>0 && std::isfinite(dt))) mooseError("Invalid internal step; check nucleation rate units");
    if (_stab_guard && _cached_eta_rate <= 0.) { for(unsigned int k=0;k<(_continuous_grains?_high_channel:_nc);++k) if(_channel_active[k]){ Real rc=0.,re=0.; computeExplicitRates(rc,re); _cached_exp_rate=1.06*rc; _cached_eta_rate=1.06*re; break; } }
    advanceViscoelasticMeniscus(dt * _tau);
    advance(dt); _time+=dt; ++_steps;
    applyReservoir();
    if (_cnt) finishNucleation(dt);
    if (_flow)
    {
      _flow_pending+=dt*_tau;
      if (_flow_pending>=_flow_dt*(1-1e-10) || _time>=target-1e-11)
      { advanceFlow(_flow_pending);_flow_pending=0; }
    }
    if(_shear_orientation)recordOrientationHistory();
  }
  refreshCellOrder();
  partitionLayers();  // outputs and checkpoints see the partition of the final state
  // Make the event history durable before a framework checkpoint is written.
  if (_cnt)
  {
    _cnt_log.flush();
    const int descriptor=::open(getParam<FileName>("nucleation_log").c_str(),O_RDONLY);
    if (descriptor<0 || ::fsync(descriptor)!=0) mooseError("Cannot synchronize nucleation event log");
    ::close(descriptor);
  }
}

// Native conservative, depth-averaged C8/PS/CB pilot. All three edge
// transfers share one donor limiter, preserving zero total volume flux.
void CoatingFV::advance(Real dt)
{
  const auto n=_nx*_ny;
  Real sigmatotal=0,limit=0,projection=0;
  unsigned int onset=0,bad=n;
  #pragma omp parallel num_threads(_fv_threads) reduction(+:sigmatotal) reduction(max:limit,projection,onset) reduction(min:bad)
  {
  #pragma omp for schedule(static)
  for(unsigned int q=0;q<n;++q)_phi[q]=_a[q]/_h[q];
  #pragma omp for schedule(static)
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
    const auto ip=j*_nx+std::min(i+1,_nx-1),im=j*_nx+(i?i-1:0);
    const Real b=_phi[q],p=_p[q]/_h[q],s=1-b-p;
    if(!(b>0 && p>=0 && s>0)){bad=std::min(bad,q);continue;}
    // Air-side layer composition (the column itself without the two-layer option).
    Real bt=_two_layer?_top_b[q]:b,pt=_two_layer?_top_p[q]:p,st=_two_layer?1-bt-pt:s;
    if(_two_layer && !(bt>1e-13 && pt>=0 && st>1e-13))
    {
      partitionCell(q);
      bt=_top_b[q]; pt=_top_p[q]; st=1-bt-pt;
      if(!(bt>1e-13 && pt>=0 && st>1e-13))
      {
        pt=std::clamp(pt,0.,1.-2e-12);
        bt=std::clamp(bt,1e-12,1.-pt-1e-12);
        st=1.-bt-pt;
      }
    }
    const Real order=_cell_order[q],se=_sum[q],se2=_cell_se2[q],wells=_cell_wells[q];
    const auto fl=CoatingTernaryThermo::liquid(bt,pt,_ternary);
    const auto fc=CoatingTernaryThermo::ordered(bt,pt,_beta_offset,_ternary);
    _fa[q]=fl.f;_fb[q]=fc.f;
    _df[q]=(1-order)*fl.db+order*fc.db;
    _dfP[q]=(1-order)*fl.dp+order*fc.dp;
    _f[q]=(1-order)*fl.f+order*fc.f+2.92*wells+5*(se*se-se2);
    const Real solventActivity=std::exp(_f[q]-bt*_df[q]-pt*_dfP[q]);
    // Lateral exchange potentials include the air-side layer average of the surface field.
    if(_two_layer){_df[q]+=_wall.WB*_psi2[q];_dfP[q]-=_wall.WP*_psi2[q];}
    auto lap=[&](bool polymer)
    {
      auto c=[&](unsigned int k){return polymer?_p[k]/_h[k]:_phi[k];};
      if(_binary_gradients)
        return (c(ip)+c(im)-2*c(q))/(_dx*_dx)+(c(jp)+c(jm)-2*c(q))/(_dy*_dy);
      return (.5*(_h[ip]+_h[q])*(c(ip)-c(q))-.5*(_h[im]+_h[q])*(c(q)-c(im)))/(_dx*_dx*_h[q])+
        (.5*(_h[jp]+_h[q])*(c(jp)-c(q))-.5*(_h[jm]+_h[q])*(c(q)-c(jm)))/(_dy*_dy*_h[q]);
    };
    _mu[q]=_df[q]-.39*lap(false);_muP[q]=_dfP[q]-.39*lap(true);
    // Gas-phase solvent vapor boundary layer (D_vap ~ 8e6 um^2/s, delta_vap ~ 180 um >> A_osc)
    // follows mean shroud translation without high-frequency sub-Nyquist grid-cell stepping:
    const Real border=(_xeb+_speed*(_time*_tau))/_lambda;
    Real sigma=_ke/(1+std::exp(_gate_inv*((i+.5)*_dx-border)))*solventActivity;
    if(_kinetic_h_um>0){const Real K=_kinetic_h_um/_lambda;sigma*=(_h0+K)/(_h[q]+K);}
    sigma*=std::clamp((st-_solvent_floor)/.025,0.,1.);
    // v7: the gap under the blade is covered and does not evaporate
    if(_reservoir && (i+.5)*_dx>=(stageXUm(_time*_tau)+_res_off_um)/_lambda)sigma=0.;
    if(_qe_um2_s>0){_sig[q]=sigma;_hn[q]=_h[q];continue;}
    sigma=std::min(sigma,std::max(0.,_h[q]-(_a[q]+_p[q])/(1-_solvent_floor))/dt);
    sigma=std::min(sigma,std::max(0.,_h[q]-_hfloor_fraction*_h0)/dt);
    _hn[q]=_h[q]-dt*sigma;sigmatotal+=sigma;
  }
  if(_qe_um2_s>0)
  {
    // v7: each row loses Q_e per unit contact-line length; the local shape of the flux is kept.
    const Real target=_qe_um2_s*_tau/(_lambda*_lambda);
    #pragma omp for schedule(static)
    for(unsigned int j=0;j<_ny;++j)
    {
      // water-filling: shares follow the local flux shape; a cell that cannot lose its share (limiters) gives what it
      // can and the remainder goes to the others; cells that cannot evaporate at all take no share
      std::vector<Real> cap(_nx);std::vector<char> done(_nx,0);
      for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i;
        cap[i]=std::min(std::max(0.,_h[q]-(_a[q]+_p[q])/(1-_solvent_floor)),std::max(0.,_h[q]-_hfloor_fraction*_h0))/dt;
        if(!(_sig[q]>0) || !(cap[i]>0))done[i]=2;
      }
      Real rem=target,scale=0;
      for(unsigned int pass=0;pass<=_nx;++pass)
      {
        Real w=0;for(unsigned int i=0;i<_nx;++i)if(!done[i])w+=_sig[j*_nx+i]*_dx;
        scale=w>0?std::max(rem,0.)/w:0.;bool capped=false;
        for(unsigned int i=0;i<_nx;++i)if(!done[i] && _sig[j*_nx+i]*scale>=cap[i]){done[i]=1;rem-=cap[i]*_dx;capped=true;}
        if(!capped)break;
      }
      for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i;const Real sigma=done[i]==1?cap[i]:done[i]==2?0.:_sig[q]*scale;
        _hn[q]=_h[q]-dt*sigma;sigmatotal+=sigma;
      }
    }
  }
  // Subcycled anisotropic Allen-Cahn order-parameter block with 2D (x, circular-y) active domain restriction
  const unsigned int khigh_ac = _continuous_grains ? _high_channel : _nc;
  unsigned int n_active_ac = 0;
  for (unsigned int k=0; k<khigh_ac; ++k) if (_channel_active[k]) ++n_active_ac;
  if (n_active_ac > 0)
  {
    std::vector<Real> jx_loc, jy_loc;
    const unsigned int n_eta = (_stab_guard && _cached_eta_rate > 0. && dt * _cached_eta_rate > _stab_limit)
      ? std::max(1u, static_cast<unsigned int>(std::ceil(dt * _cached_eta_rate / _stab_limit)))
      : 1u;
    const Real dt_eta = dt / n_eta;
    for (unsigned int sub = 0; sub < n_eta; ++sub)
    {
      if (sub > 0)
      {
        #pragma omp for schedule(static)
        for (unsigned int j=0; j<_ny; ++j)
        {
          const unsigned int row = j * _nx;
          for (unsigned int i=0; i<_nx; ++i) _sum[row + i] = 0.;
          for (unsigned int k=0; k<khigh_ac; ++k)
          {
            if (!_channel_active[k] || !inChanY(j, _chan_j0[k], _chan_jlen[k])) continue;
            const int ilo = std::max(0, _chan_ilo[k]);
            const int ihi = std::min(int(_nx)-1, _chan_ihi[k]);
            for (int ii=ilo; ii<=ihi; ++ii) _sum[row + static_cast<unsigned int>(ii)] += _eta[k*n + row + static_cast<unsigned int>(ii)];
          }
        }
      }

      if (n_active_ac >= 2 * _fv_threads)
      {
        // Many active grains (e.g., 50-300 ribbons on 200x300 um): outer-k parallelization with pre-allocated thread-local L1 buffer
        #pragma omp for schedule(dynamic, 2)
        for (unsigned int k=0; k<khigh_ac; ++k)
        {
          if (!_channel_active[k]) continue;
          const int ilo_w = std::max(0, _chan_ilo[k] - 2);
          const int ihi_w = std::min(int(_nx) - 1, _chan_ihi[k] + 2);
          if (ihi_w < ilo_w) continue;
          const int ilo_f = std::max(0, ilo_w - 1);
          const int nx_f = ihi_w - ilo_f + 1;
          const bool full_y = (_chan_jlen[k] + 4 >= int(_ny));
          const int j0_w = full_y ? 0 : ((_chan_j0[k] - 2 + int(_ny)) % int(_ny));
          const int ny_w = full_y ? int(_ny) : (_chan_jlen[k] + 4);
          const int j0_f = full_y ? 0 : ((j0_w - 1 + int(_ny)) % int(_ny));
          const int ny_f = full_y ? int(_ny) : (ny_w + 1);

          const std::size_t need_sz = static_cast<std::size_t>(ny_f * nx_f);
          if (jx_loc.size() < need_sz) { jx_loc.resize(need_sz); jy_loc.resize(need_sz); }
          const Real a=_angles[k]*libMesh::pi/180, ct=std::cos(a), st=std::sin(a);

          for (int rf=0; rf<ny_f; ++rf)
          {
            const unsigned int j = static_cast<unsigned int>(full_y ? rf : ((j0_f + rf) % int(_ny)));
            const unsigned int jp_row = ((j + 1) % _ny) * _nx;
            const unsigned int row = j * _nx;
            for (int ii=ilo_f; ii<=ihi_w; ++ii)
            {
              const unsigned int i = static_cast<unsigned int>(ii);
              const auto q = row + i, jp = jp_row + i, ip = row + std::min(i+1, _nx-1);
              const Real gx = (_eta[k*n+ip] - _eta[k*n+q]) / _dx;
              const Real gy = (_eta[k*n+jp] - _eta[k*n+q]) / _dy;
              Real jxv = 2*.217*gx, jyv = 2*.217*gy;
              if (_aniso && (gx!=0 || gy!=0))
              {
                const Real qx=ct*gx+st*gy, qy=-st*gx+ct*gy;
                const bool safely_tiny=std::max(std::abs(qx),std::abs(qy))<5e-141;
                const Real q2=safely_tiny?0:qx*qx+qy*qy;
                const bool tiny=safely_tiny || q2<1e-280;
                const Real qnorm=tiny?std::hypot(qx,qy):0;
                Real B=0,bx=0,by=0;
                for (std::size_t l=0;l<_generators.size();l+=2)
                {
                  const Real vx=_generators[l], vy=_generators[l+1];
                  const Real dot=vx*qx+vy*qy, rho2=_generator_rho2[l/2];
                  const Real s=std::max(1e-300,tiny?std::hypot(dot,std::sqrt(rho2)*qnorm):std::sqrt(dot*dot+rho2*q2));
                  B+=s; bx+=(dot*vx+rho2*qx)/s; by+=(dot*vy+rho2*qy)/s;
                }
                const Real jx_c=2*.217*B*bx/(_gradient_norm*_gradient_norm);
                const Real jy_c=2*.217*B*by/(_gradient_norm*_gradient_norm);
                jxv=ct*jx_c-st*jy_c; jyv=st*jx_c+ct*jy_c;
                if (i+1==_nx) jxv=0;
              }
              if(!_binary_gradients){jxv*=_h[q];jyv*=_h[q];}
              const std::size_t idx_f = static_cast<std::size_t>(rf * nx_f + (ii - ilo_f));
              jx_loc[idx_f] = jxv;
              jy_loc[idx_f] = jyv;
            }
          }

          for (int dw=0; dw<ny_w; ++dw)
          {
            const unsigned int j = static_cast<unsigned int>(full_y ? dw : ((j0_w + dw) % int(_ny)));
            const int rf_cur = full_y ? dw : (dw + 1);
            const int rf_jm = full_y ? ((dw + int(_ny) - 1) % int(_ny)) : dw;
            const unsigned int row = j * _nx;
            for (int ii=ilo_w; ii<=ihi_w; ++ii)
            {
              const unsigned int i = static_cast<unsigned int>(ii);
              const auto q = row + i;
              const int off_i = ii - ilo_f;
              const Real jx_cur = jx_loc[static_cast<std::size_t>(rf_cur * nx_f + off_i)];
              const Real jx_im  = ii > 0 ? jx_loc[static_cast<std::size_t>(rf_cur * nx_f + off_i - 1)] : 0.;
              const Real jy_cur = jy_loc[static_cast<std::size_t>(rf_cur * nx_f + off_i)];
              const Real jy_jm  = jy_loc[static_cast<std::size_t>(rf_jm  * nx_f + off_i)];
              Real div = (jy_cur - jy_jm) / _dy + jx_cur / _dx - (ii > 0 ? jx_im / _dx : 0.);
              if(!_binary_gradients) div /= _h[q];
              const Real e = _eta[k*n+q];
              if (e==0 && div<=10*_sum[q]) { _en[k*n+q]=0.; continue; }
              const Real de = 2*2.92*e*(1-e)*(1-2*e)+30*e*e*(1-e)*(1-e)*(_fb[q]-_fa[q])+10*(_sum[q]-e);
              const Real rate = -_growth_multiplier*std::sqrt(1-topB(q)-topP(q))/kineticViscosity(topB(q),topP(q))*(de-div);
              const Real val = e+dt_eta*((e<=0 && rate<0)?0:rate);
              _en[k*n+q] = val;
            }
          }
        }
      }
      else
      {
        // Few active channels (early nucleation or 24-channel Jeffery on 640x640): row-parallel over 2D active window!
        for (unsigned int k=0; k<khigh_ac; ++k)
        {
          if (!_channel_active[k]) continue;
          const int ilo_w = std::max(0, _chan_ilo[k] - 2);
          const int ihi_w = std::min(int(_nx) - 1, _chan_ihi[k] + 2);
          if (ihi_w < ilo_w) continue;
          const int ilo_f = std::max(0, ilo_w - 1);
          const bool full_y = (_chan_jlen[k] + 4 >= int(_ny));
          const int j0_w = full_y ? 0 : ((_chan_j0[k] - 2 + int(_ny)) % int(_ny));
          const int ny_w = full_y ? int(_ny) : (_chan_jlen[k] + 4);
          const int j0_f = full_y ? 0 : ((j0_w - 1 + int(_ny)) % int(_ny));
          const int ny_f = full_y ? int(_ny) : (ny_w + 1);
          const Real a=_angles[k]*libMesh::pi/180, ct=std::cos(a), st=std::sin(a);

          #pragma omp for schedule(static)
          for (int rf=0; rf<ny_f; ++rf)
          {
            const unsigned int j = static_cast<unsigned int>(full_y ? rf : ((j0_f + rf) % int(_ny)));
            const unsigned int row = j * _nx, jp_row = ((j + 1) % _ny) * _nx;
            for (int ii=ilo_f; ii<=ihi_w; ++ii)
            {
              const unsigned int i=static_cast<unsigned int>(ii);
              const auto q=row+i, jp=jp_row+i, ip=row+std::min(i+1,_nx-1);
              const Real gx=(_eta[k*n+ip]-_eta[k*n+q])/_dx, gy=(_eta[k*n+jp]-_eta[k*n+q])/_dy;
              _jx[q]=2*.217*gx; _jy[q]=2*.217*gy;
              if (_aniso && (gx!=0 || gy!=0))
              {
                const Real qx=ct*gx+st*gy, qy=-st*gx+ct*gy;
                const bool safely_tiny=std::max(std::abs(qx),std::abs(qy))<5e-141;
                const Real q2=safely_tiny?0:qx*qx+qy*qy;
                const bool tiny=safely_tiny || q2<1e-280;
                const Real qnorm=tiny?std::hypot(qx,qy):0;
                Real B=0,bx=0,by=0;
                for (std::size_t l=0;l<_generators.size();l+=2)
                {
                  const Real vx=_generators[l], vy=_generators[l+1];
                  const Real dot=vx*qx+vy*qy, rho2=_generator_rho2[l/2];
                  const Real s=std::max(1e-300,tiny?std::hypot(dot,std::sqrt(rho2)*qnorm):std::sqrt(dot*dot+rho2*q2));
                  B+=s; bx+=(dot*vx+rho2*qx)/s; by+=(dot*vy+rho2*qy)/s;
                }
                const Real jx_c=2*.217*B*bx/(_gradient_norm*_gradient_norm);
                const Real jy_c=2*.217*B*by/(_gradient_norm*_gradient_norm);
                _jx[q]=ct*jx_c-st*jy_c; _jy[q]=st*jx_c+ct*jy_c;
                if (i+1==_nx) _jx[q]=0;
              }
              if(!_binary_gradients){_jx[q]*=_h[q];_jy[q]*=_h[q];}
            }
          }
          #pragma omp for schedule(static)
          for (int dw=0; dw<ny_w; ++dw)
          {
            const unsigned int j = static_cast<unsigned int>(full_y ? dw : ((j0_w + dw) % int(_ny)));
            const unsigned int row = j * _nx, jm_row = ((j + _ny - 1) % _ny) * _nx;
            for (int ii=ilo_w; ii<=ihi_w; ++ii)
            {
              const unsigned int i=static_cast<unsigned int>(ii);
              const auto q=row+i, jm=jm_row+i;
              Real div=(_jy[q]-_jy[jm])/_dy+_jx[q]/_dx-(i?_jx[q-1]/_dx:0);
              if(!_binary_gradients)div/=_h[q];
              const Real e=_eta[k*n+q];
              if (e==0 && div<=10*_sum[q]) { _en[k*n+q]=0.; continue; }
              const Real de=2*2.92*e*(1-e)*(1-2*e)+30*e*e*(1-e)*(1-e)*(_fb[q]-_fa[q])+10*(_sum[q]-e);
              const Real rate=-_growth_multiplier*std::sqrt(1-topB(q)-topP(q))/kineticViscosity(topB(q),topP(q))*(de-div);
              const Real val=e+dt_eta*((e<=0 && rate<0)?0:rate);
              _en[k*n+q]=val;
            }
          }
        }
      }

      // Single-pass row-parallel simplex projection over active 2D windows
      #pragma omp for schedule(static)
      for (unsigned int j=0;j<_ny;++j)
      {
        const unsigned int row=j*_nx;
        for (unsigned int i=0;i<_nx;++i) _cell_tot[row+i]=0.;
        for (unsigned int k=0;k<khigh_ac;++k)
        {
          if (!_channel_active[k]) continue;
          const bool fy = (_chan_jlen[k] + 4 >= int(_ny));
          const int j0w = fy ? 0 : ((_chan_j0[k] - 2 + int(_ny)) % int(_ny));
          const int nyw = fy ? int(_ny) : (_chan_jlen[k] + 4);
          if (!inChanY(j, j0w, nyw)) continue;
          const int ilo_w = std::max(0, _chan_ilo[k] - 2);
          const int ihi_w = std::min(int(_nx) - 1, _chan_ihi[k] + 2);
          for (int ii=ilo_w;ii<=ihi_w;++ii)
          {
            const Real v = _en[k*n + row + static_cast<unsigned int>(ii)];
            if (v > 0.) _cell_tot[row + static_cast<unsigned int>(ii)] += v;
          }
        }
        for (unsigned int k=0;k<khigh_ac;++k)
        {
          if (!_channel_active[k]) continue;
          const bool fy = (_chan_jlen[k] + 4 >= int(_ny));
          const int j0w = fy ? 0 : ((_chan_j0[k] - 2 + int(_ny)) % int(_ny));
          const int nyw = fy ? int(_ny) : (_chan_jlen[k] + 4);
          if (!inChanY(j, j0w, nyw)) continue;
          const int ilo_w = std::max(0, _chan_ilo[k] - 2);
          const int ihi_w = std::min(int(_nx) - 1, _chan_ihi[k] + 2);
          for (int ii=ilo_w;ii<=ihi_w;++ii)
          {
            const unsigned int q=row+static_cast<unsigned int>(ii);
            const auto v=k*n+q;
            const Real raw=_en[v];
            if(raw<=0.){_en[v]=0.;_eta[v]=0.;continue;}
            const Real projected=raw/std::max(1.,_cell_tot[q]);
            projection=std::max(projection,std::abs(projected-raw));
            _en[v]=projected;
            if(projected>=.8)onset=1;
            if(projected<=1e-13){_en[v]=0.;_eta[v]=0.;}
          }
        }
      }

      // Parallel tight 2D (x, circular-y) bounding-box update for all active channels
      #pragma omp for schedule(dynamic, 4)
      for (unsigned int k=0;k<khigh_ac;++k)
      {
        if (!_channel_active[k]) continue;
        const int ilo_w = std::max(0, _chan_ilo[k] - 2);
        const int ihi_w = std::min(int(_nx) - 1, _chan_ihi[k] + 2);
        const bool fy = (_chan_jlen[k] + 4 >= int(_ny));
        const int j0w = fy ? 0 : ((_chan_j0[k] - 2 + int(_ny)) % int(_ny));
        const int nyw = fy ? int(_ny) : (_chan_jlen[k] + 4);
        int new_ilo = int(_nx), new_ihi = -1;
        int d_min = nyw, d_max = -1;
        for (int dw=0; dw<nyw; ++dw)
        {
          const unsigned int j = static_cast<unsigned int>(fy ? dw : ((j0w + dw) % int(_ny)));
          const unsigned int row = j * _nx;
          bool row_hit = false;
          for (int ii=ilo_w; ii<=ihi_w; ++ii)
            if (_en[k*n + row + static_cast<unsigned int>(ii)] > 1e-13)
            {
              if (ii < new_ilo) new_ilo = ii;
              if (ii > new_ihi) new_ihi = ii;
              row_hit = true;
            }
          if (row_hit)
          {
            if (dw < d_min) d_min = dw;
            if (dw > d_max) d_max = dw;
          }
        }
        if (new_ihi < new_ilo)
        {
          _channel_active[k] = false;
          _chan_ilo[k] = int(_nx);
          _chan_ihi[k] = -1;
          _chan_j0[k] = 0;
          _chan_jlen[k] = 0;
        }
        else
        {
          _chan_ilo[k] = new_ilo;
          _chan_ihi[k] = new_ihi;
          if (fy)
          {
            _chan_j0[k] = 0;
            _chan_jlen[k] = int(_ny);
          }
          else
          {
            _chan_j0[k] = (j0w + d_min) % int(_ny);
            _chan_jlen[k] = d_max - d_min + 1;
          }
        }
      }
      #pragma omp single
      {
        _eta.swap(_en);
      }
    }
  }
  // Physical pair-exchange mobilities: B<->S, P<->S and B<->P.
  #pragma omp for schedule(static)
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
    auto edge=[&](unsigned int r,Real spacing,Real & fb,Real & fp)
    {
      const Real b=.5*(_phi[q]+_phi[r]),p=.5*(_p[q]/_h[q]+_p[r]/_h[r]),s=1-b-p;
      const Real h=.5*(_h[q]+_h[r]);
      const Real mobility=_diffusion_multiplier*.577*15*std::pow(15.,-1./3)*h/
        kineticViscosity(b,p);
      const Real gb=(_mu[r]-_mu[q])/spacing,gp=(_muP[r]-_muP[q])/spacing;
      // Binary option: average the CELL mobilities h*g(b,s) on the face, exactly as the
      // binary solver does. Evaluating g at the face-averaged composition is ~10x larger
      // across a crystal/liquid interface and made the explicit step odd-even unstable.
      auto layerBS=[&](Real hh,Real bb,Real pp)
      {const Real ss=1-bb-pp;return hh*bb*ss*std::sqrt(ss)*(ss+bb*std::pow(15.,-2./3))/kineticViscosity(bb,pp);};
      // Two-layer columns conduct through both layers in parallel.
      auto cellBS=[&](unsigned int k)
      {
        if(!_two_layer || !(_p[k]>0))return layerBS(_h[k],_phi[k],_p[k]/_h[k]);
        const Real h1=_layer_u[k]*_h[k];
        return layerBS(h1,_layer_b1[k],_layer_p1[k])+layerBS(_h[k]-h1,_top_b[k],_top_p[k]);
      };
      const Real mBS=_binary_BS_mobility?_diffusion_multiplier*.577*15*std::pow(15.,-1./3)*.5*(cellBS(q)+cellBS(r)):mobility*b*s;
      if(!_two_layer)
      {
        fb=mBS*gb+mobility*_BP_mobility*b*p*(gb-gp);
        fp=mobility*(_P_mobility*p*s*gp-_BP_mobility*b*p*(gb-gp));
      }
      else
      {
        // In a stratified column C8-PS and PS-solvent exchange happen within each layer:
        // face averages of sum_k h_k b_k p_k and sum_k h_k p_k s_k replace h*b*p and h*p*s.
        auto layered=[&](unsigned int k,bool bp)
        {
          const Real hh=_h[k],h1=_layer_u[k]*hh;
          if(!(_p[k]>0))return 0.;
          auto w=[&](Real hl,Real bl,Real pl){return hl*(bp?bl*pl:pl*(1-bl-pl))/kineticViscosity(bl,pl);};
          return w(h1,_layer_b1[k],_layer_p1[k])+w(hh-h1,_top_b[k],_top_p[k]);
        };
        const Real m0=_diffusion_multiplier*.577*15*std::pow(15.,-1./3);
        const Real wBP=m0*.5*(layered(q,true)+layered(r,true)),wPS=m0*.5*(layered(q,false)+layered(r,false));
        fb=mBS*gb+_BP_mobility*wBP*(gb-gp);
        fp=_P_mobility*wPS*gp-_BP_mobility*wBP*(gb-gp);
      }
    };
    if(i+1<_nx)
      edge(q+1,_dx,_fx[q],_px[q]);
    else {_fx[q]=0;_px[q]=0;}
    edge(jp,_dy,_fy[q],_py[q]);
  }
  #pragma omp for schedule(static)
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
    for(unsigned int species=0;species<3;++species)
    {
      auto flux=[&](bool x,unsigned int r){const Real b=x?_fx[r]:_fy[r],p=x?_px[r]:_py[r];return species==0?b:species==1?p:-b-p;};
      const Real right=flux(true,q),left=i?flux(true,q-1):0,up=flux(false,q),down=flux(false,jm);
      const Real outgoing=(std::max(-right,0.)+std::max(left,0.))/_dx+(std::max(-up,0.)+std::max(down,0.))/_dy;
      const Real available=species==0?_a[q]:species==1?_p[q]:_hn[q]-_a[q]-_p[q];
      Real reserve=available>0?std::min(1e-12*_hn[q],.01*available):0;
      if(_binary_reserves && species!=1)reserve=(species==0?1e-7:1e-5)*_hn[q];
      _donor[species*n+q]=std::min(1.,std::max(0.,available-reserve)/(dt*outgoing+1e-300));
    }
  }
  #pragma omp for schedule(static)
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
    auto limit_edge=[&](unsigned int r,Real & fb,Real & fp)
    {
      const Real flux[3]={fb,fp,-fb-fp};Real factor=1;
      for(unsigned int s=0;s<3;++s)if(flux[s]!=0)factor=std::min(factor,_donor[s*n+(flux[s]>0?r:q)]);
      fb*=factor;fp*=factor;limit=std::max(limit,1-factor);
    };
    if(i+1<_nx)limit_edge(q+1,_fx[q],_px[q]);
    limit_edge(jp,_fy[q],_py[q]);
  }
  #pragma omp for schedule(static)
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const auto q=j*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
    _an[q]=_a[q]+dt*((_fx[q]-(i?_fx[q-1]:0))/_dx+(_fy[q]-_fy[jm])/_dy);
    _pn[q]=_p[q]+dt*((_px[q]-(i?_px[q-1]:0))/_dx+(_py[q]-_py[jm])/_dy);
    if(!(_an[q]>0 && _pn[q]>=0 && _an[q]+_pn[q]<_hn[q]))bad=std::min(bad,q);
  }
  }
  if(bad<n)
  {
    Real eta=0;for(unsigned int k=0;k<(_continuous_grains?_high_channel:_nc);++k)if(_channel_active[k])eta=std::max(eta,_en[k*n+bad]);
    mooseError("Ternary simplex/positivity failed; no concentrations clipped. time=",_time*_tau," cell=",bad,
      " old a,p,h=",_a[bad],",",_p[bad],",",_h[bad]," new a,p,h=",_an[bad],",",_pn[bad],",",_hn[bad]," max eta=",eta);
  }
  _projection=std::max(_projection,projection);if(_onset<0 && onset)_onset=(_time+dt)*_tau;
  _evaporated+=dt*sigmatotal*_dx*_dy;_maxlimit=std::max(_maxlimit,limit);_limited+=limit>1e-8;
  _a.swap(_an);_p.swap(_pn);_h.swap(_hn);
}

Real CoatingFV::relativeViscosity(Real b,Real p) const
{return CoatingTernaryThermo::viscosityRatio(b,p,_phi0,_ps0,_viscosity_alpha,_alphaP);}
Real CoatingFV::kineticViscosity(Real b,Real p) const
{return _kinetic_viscosity?relativeViscosity(b,p):1.;}

Real CoatingFV::ternaryEnergy() const
{
  Real value=0;const unsigned int n=_nx*_ny;
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const unsigned int q=j*_nx+i,ip=j*_nx+std::min(i+1,_nx-1),jp=((j+1)%_ny)*_nx+i;
    const Real b=_a[q]/_h[q],p=_p[q]/_h[q];Real order=0,se=0,se2=0,wells=0;
    for(unsigned int k=0;k<(_continuous_grains?_high_channel:_nc);++k)
    {
      if(!_channel_active[k])continue;
      const Real e=_eta[k*n+q];order+=e*e*e*(10-15*e+6*e*e);se+=e;se2+=e*e;wells+=e*e*(1-e)*(1-e);
      const Real gx=(_eta[k*n+ip]-e)/_dx,gy=(_eta[k*n+jp]-e)/_dy;
      Real gradient=std::hypot(gx,gy);
      if(_aniso)
      {
        const Real angle=_angles[k]*libMesh::pi/180,ct=std::cos(angle),st=std::sin(angle);
        const Real qx=ct*gx+st*gy,qy=-st*gx+ct*gy;gradient=0;
        for(std::size_t l=0;l<_generators.size();l+=2)
          gradient+=std::hypot(_generators[l]*qx+_generators[l+1]*qy,_rounding*std::hypot(_generators[l],_generators[l+1])*std::hypot(qx,qy));
        gradient/=_gradient_norm;
      }
      value+=_h[q]*.217*gradient*gradient;
    }
    value+=_h[q]*((1-order)*CoatingTernaryThermo::liquid(b,p,_ternary).f+
      order*CoatingTernaryThermo::ordered(b,p,_beta_offset,_ternary).f+2.92*wells+5*(se*se-se2));
    for(unsigned int r:{ip,jp})
    {
      const Real spacing=r==ip?_dx:_dy;
      value+=.195*.5*(_h[q]+_h[r])*(std::pow((_a[r]/_h[r]-b)/spacing,2)+std::pow((_p[r]/_h[r]-p)/spacing,2));
    }
  }
  return value*_dx*_dy;
}

Real CoatingFV::sample(const Point & point,const std::string & quantity,unsigned int grain) const
{
  const auto i=std::min(_nx-1,unsigned(std::max(0.,point(0)/(_dx*_lambda))));
  const auto j=std::min(_ny-1,unsigned(std::max(0.,point(1)/(_dy*_lambda))));
  const auto q=j*_nx+i,n=_nx*_ny;
  if(quantity=="vertical_shear_s" || quantity=="inplane_gradient_s")
  {
    const auto a=orientationFluid(_ori_times.size(),point(0),point(1));const auto g=precursorGradient(a);
    return quantity=="vertical_shear_s"?std::hypot(g[2],g[5]):std::sqrt(g[0]*g[0]+g[1]*g[1]+g[3]*g[3]+g[4]*g[4]);
  }
  if (quantity=="flow_u_um_s") return _flow_u[q];
  if (quantity=="flow_v_um_s") return _flow_v[q];
  if (quantity=="flow_speed_um_s") return std::hypot(_flow_u[q],_flow_v[q]);
  if (quantity=="flow_pressure_Pa") return _flow_p[q];
  if(quantity=="PS")return _p[q]/_h[q];
  if(quantity=="top_C8")return topB(q);
  if(quantity=="top_PS")return topP(q);
  if(quantity=="bottom_C8")return _two_layer?_layer_b1[q]:_a[q]/_h[q];
  if(quantity=="bottom_PS")return _two_layer?_layer_p1[q]:_p[q]/_h[q];
  if(quantity=="bottom_thickness_um")return _two_layer?_layer_u[q]*_h[q]*_lambda:0.;
  if(quantity=="CB")return 1-(_a[q]+_p[q])/_h[q];
  if(quantity=="viscosity_Pa_s")return _viscosity*relativeViscosity(_a[q]/_h[q],_p[q]/_h[q]);
  if (quantity=="phi") return _a[q]/_h[q];
  if (quantity=="height_um") return _h[q]*_lambda;
  if (quantity=="eta") return _eta[grain*n+q];
  if (quantity=="border_um") return stageXUm(_time*_tau);
  if (quantity=="stage_x_um") return stageXUm(_time*_tau);
  if (quantity=="meniscus_x_um") return _ve_x_men;
  if (quantity=="meniscus_eq_x_um") return _ve_x_dry_eq;
  if (quantity=="ve_pin_stress") return _ve_pin_state*_ve_cy_factor*_ve_phi_ps_factor;
  if (quantity=="ve_cy_factor") return _ve_cy_factor;
  if (quantity=="ve_stretch_um") return _ve_stretch_um;
  if (quantity=="ve_is_pinned") return _ve_is_pinned ? 1. : 0.;
  if (quantity=="temperature_K") return temperature(point(0),point(1),_time*_tau);
  if (_cnt && (quantity=="supersaturation" || quantity=="nucleation_rate_um2_s" ||
      quantity=="nucleation_barrier_kT" || quantity=="critical_radius_nm"))
  {
    const auto state=nucleationState(topB(q),
      temperature((i+.5)*_dx*_lambda,(j+.5)*_dy*_lambda,_time*_tau),topP(q));
    if (quantity=="supersaturation") return state.S;
    if (quantity=="nucleation_barrier_kT") return state.barrier_kT;
    if (quantity=="critical_radius_nm") return state.critical_nm;
    Real sum=0;
    for (const auto k : make_range(_continuous_grains ? _high_channel : _nc)) if(_channel_active[k]) sum+=_eta[k*n+q];
    return sum>_cnt_occupancy?0.:state.rate_um2_s;
  }
  Real maximum=0,sum=0; unsigned int channel=0;
  const int iq=int(q%_nx);
  const unsigned int jq=q/_nx;
  for (const auto k : make_range(_continuous_grains ? _high_channel : _nc))
  {
    if(!_channel_active[k] || iq<_chan_ilo[k] || iq>_chan_ihi[k] || !inChanY(jq,_chan_j0[k],_chan_jlen[k]))continue;
    const Real v=_eta[k*n+q]; sum+=v; if(v>maximum) { maximum=v;channel=k+1; }
  }
  if (quantity=="sum_eta") return sum;
  if (quantity=="channel") return maximum>=.8?channel:0;
  if (quantity=="orientation_deg") return maximum>=.8 && channel?_angles[channel-1]:-1;
  if (quantity=="grain_id" && _continuous_grains) return maximum>=.8 && channel?_grain_ids[channel-1]:0;
  if (quantity=="grain_id") return _track_lineage && maximum>=.8?_lineage[q]:0;
  if (quantity=="grain_birth_s" && _continuous_grains)
  {
    const unsigned long id=maximum>=.8 && channel?_grain_ids[channel-1]:0;
    return id && id<_birth_times.size()?_birth_times[id]:-1;
  }
  if (quantity=="grain_birth_s") return _track_lineage && maximum>=.8 && _lineage[q] && _lineage[q]<_birth_times.size()?_birth_times[_lineage[q]]:-1;
  return maximum;
}

Real CoatingFV::metric(const std::string & quantity) const
{
  const Real mass=std::accumulate(_a.begin(),_a.end(),0.)*_dx*_dy;
  const Real polymer=std::accumulate(_p.begin(),_p.end(),0.)*_dx*_dy;
  const Real solvent=std::accumulate(_h.begin(),_h.end(),0.)*_dx*_dy-mass-polymer;
  if(quantity=="PS_mass_error")return _psmass0>0?(polymer-_res_ps)/_psmass0-1:polymer-_res_ps;
  if(quantity=="ternary_free_energy")return ternaryEnergy();
  if(quantity=="PS_equivalent_nm")return polymer/(_a.size()*_dx*_dy)*_lambda*1000;
  if(quantity=="C8_equivalent_nm")return mass/(_a.size()*_dx*_dy)*_lambda*1000;
  if(quantity=="CB_min" || quantity=="PS_min" || quantity=="PS_max" || quantity=="viscosity_max_Pa_s")
  {
    Real result=(quantity=="CB_min" || quantity=="PS_min")?1.:0.;
    for(unsigned int q=0;q<_a.size();++q)
    {const Real b=_a[q]/_h[q],p=_p[q]/_h[q];
     if(quantity=="CB_min")result=std::min(result,1-b-p);
     if(quantity=="PS_min")result=std::min(result,p);
     if(quantity=="PS_max")result=std::max(result,p);
     if(quantity=="viscosity_max_Pa_s")result=std::max(result,_viscosity*relativeViscosity(b,p));}
    return result;
  }
  if (quantity=="mass_error") return (mass-_res_a)/_mass0-1;
  if (quantity=="partition_residual_max") return _partition_residual;
  if (quantity=="partition_unconverged") return _partition_unconverged;
  if (quantity=="bottom_PS_equivalent_nm" || quantity=="top_C8_equivalent_nm")
  {
    const bool is_bot = (quantity=="bottom_PS_equivalent_nm");
    Real v=0;
    #pragma omp parallel for num_threads(_fv_threads) reduction(+:v) schedule(static)
    for(unsigned int q=0;q<_a.size();++q)
    {const Real h1=_two_layer?_layer_u[q]*_h[q]:0.;
     v+=is_bot?h1*(_two_layer?_layer_p1[q]:0.):(_h[q]-h1)*topB(q);}
    return v/_a.size()*_lambda*1000;
  }
  if (quantity=="solvent_error") return (solvent+_evaporated-_res_s)/_solvent0-1;
  if (quantity=="remaining_solvent") return solvent/_solvent0;
  if (quantity=="reservoir_C8_supplied_nm") return _res_a/(_a.size()*_dx*_dy)*_lambda*1000;
  if (quantity=="reservoir_solvent_supplied_um") return _res_s/(_a.size()*_dx*_dy)*_lambda;
  if (quantity=="onset_s") return _onset;
  if (quantity=="steps") return _steps;
  if (quantity=="attempts") return _cnt?_cnt_events:_cursor;
  if (quantity=="insertions") return _insertions;
  if (quantity=="projection") return _projection;
  if (quantity=="max_flux_limit") return _maxlimit;
  if (quantity=="limited_steps") return _limited;
  if (quantity=="border_um") return stageXUm(_time*_tau);
  if (quantity=="stage_x_um") return stageXUm(_time*_tau);
  if (quantity=="meniscus_x_um") return _ve_x_men;
  if (quantity=="meniscus_eq_x_um") return _ve_x_dry_eq;
  if (quantity=="ve_pin_stress") return _ve_pin_state*_ve_cy_factor*_ve_phi_ps_factor;
  if (quantity=="ve_cy_factor") return _ve_cy_factor;
  if (quantity=="ve_stretch_um") return _ve_stretch_um;
  if (quantity=="ve_is_pinned") return _ve_is_pinned ? 1. : 0.;
  if (quantity=="mean_height_um") return std::accumulate(_h.begin(),_h.end(),0.)/_h.size()*_lambda;
  if (quantity=="eta_max") return *std::max_element(_eta.begin(),_eta.end());
  if (quantity=="accepted_grain_fields") return std::count(_channel_active.begin(),_channel_active.end(),true);
  if(quantity=="precursor_trajectories")return _ori_trajectories;
  if(quantity=="precursor_substeps")return _ori_substeps;
  if(quantity=="orientation_history_frames")return _ori_times.size();
  if (quantity=="flow_steps") return _flow_steps;
  if (quantity=="flow_rejected_steps") return _flow_rejects;
  if (quantity=="flow_refinements") return _flow_refinements;
  if (quantity=="stability_limited_steps") return _stab_limited_steps;
  if (quantity=="stability_number_max") return _stab_number_max;
  if (quantity=="stability_dt_min_tilde") return _stab_limited_steps?_stab_dt_min:_step;
  if (quantity=="flow_linear_residual_max") return _flow_residual;
  if (quantity=="flow_max_speed_um_s")
  { Real v=0;for (unsigned int q=0;q<_nx*_ny;++q) v=std::max(v,std::hypot(_flow_u[q],_flow_v[q]));return v; }
  if (quantity=="capillary_energy_J")
  {
    Real e=0;for (unsigned int j=0;j<_ny;++j) for (unsigned int i=0;i<_nx;++i)
    { const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
      if(i+1<_nx)e+=std::pow((_h[q+1]-_h[q])/_dx,2);
      e+=std::pow((_h[jp]-_h[q])/_dy,2); }
    return .5*_surface_tension*e*_dx*_dy*_lambda*_lambda*1e-12;
  }
  if (quantity=="cnt_events") return _cnt_events;
  if (quantity=="cnt_rejections") return _cnt_rejections;
  if (quantity=="cnt_expected_events") return _cnt_expected;
  if (quantity=="cnt_first_event_s") return _cnt_first;
  if (quantity=="cnt_represented_density_mm2") return _insertions/(_lx*_ly)*1e6;
  if (quantity=="cnt_event_density_mm2") return _cnt_events/(_lx*_ly)*1e6;
  if (_cnt && (quantity=="supersaturation_max" || quantity=="supersaturation_min" ||
      quantity=="temperature_min_K" || quantity=="temperature_max_K" || quantity=="cnt_rate_per_s"))
  {
    Real result=quantity=="supersaturation_min" || quantity=="temperature_min_K"?
      std::numeric_limits<Real>::max():0.;
    for (const auto q : make_range(_a.size()))
    {
      const Real T=temperature((q%_nx+.5)*_dx*_lambda,(q/_nx+.5)*_dy*_lambda,_time*_tau);
      if (quantity=="temperature_min_K") { result=std::min(result,T); continue; }
      if (quantity=="temperature_max_K") { result=std::max(result,T); continue; }
      const auto state=nucleationState(topB(q),T,topP(q));
      if (quantity=="supersaturation_min") result=std::min(result,state.S);
      else if (quantity=="supersaturation_max") result=std::max(result,state.S);
      else
      {
        Real sum=0;
        for (const auto k : make_range(_continuous_grains ? _high_channel : _nc)) if(_channel_active[k]) sum+=_eta[k*_a.size()+q];
        if (sum<=_cnt_occupancy) result+=state.rate_um2_s*_dx*_dy*_lambda*_lambda;
      }
    }
    return result;
  }
  const unsigned int khigh_m = _continuous_grains ? _high_channel : _nc;
  if (quantity=="phi_min")
  {
    Real vmin=1.;
    #pragma omp parallel for num_threads(_fv_threads) reduction(min:vmin) schedule(static)
    for (unsigned int q=0;q<_a.size();++q) vmin=std::min(vmin,_a[q]/_h[q]);
    return vmin;
  }
  if (quantity=="phi_max")
  {
    Real vmax=0.;
    #pragma omp parallel for num_threads(_fv_threads) reduction(max:vmax) schedule(static)
    for (unsigned int q=0;q<_a.size();++q) vmax=std::max(vmax,_a[q]/_h[q]);
    return vmax;
  }
  if (quantity=="order_integral")
  {
    Real value=0.;
    #pragma omp parallel for num_threads(_fv_threads) reduction(+:value) schedule(static)
    for (unsigned int j=0;j<_ny;++j)
    {
      const unsigned int row=j*_nx;
      for (unsigned int k=0;k<khigh_m;++k)
      {
        if (!_channel_active[k] || !inChanY(j,_chan_j0[k],_chan_jlen[k])) continue;
        const int ilo=std::max(0,_chan_ilo[k]), ihi=std::min(int(_nx)-1,_chan_ihi[k]);
        for (int ii=ilo;ii<=ihi;++ii) value+=_eta[k*_a.size()+row+static_cast<unsigned int>(ii)]*_dx*_dy;
      }
    }
    return value;
  }
  Real cov_count=0.;
  #pragma omp parallel for num_threads(_fv_threads) reduction(+:cov_count) schedule(static)
  for (unsigned int j=0;j<_ny;++j)
  {
    const unsigned int row=j*_nx;
    for (unsigned int i=0;i<_nx;++i)
    {
      Real maximum=0.;
      for (unsigned int k=0;k<khigh_m;++k)
      {
        if (!_channel_active[k] || int(i)<_chan_ilo[k] || int(i)>_chan_ihi[k] || !inChanY(j,_chan_j0[k],_chan_jlen[k])) continue;
        maximum=std::max(maximum,_eta[k*_a.size()+row+i]);
      }
      cov_count += (maximum >= .8 ? 1. : 0.);
    }
  }
  return cov_count/_a.size();
}

InputParameters CoatingFVAux::validParams()
{
  auto p=AuxKernel::validParams();
  p.addRequiredParam<UserObjectName>("model","Coating solver");
  p.addRequiredParam<std::string>("quantity","Field quantity");
  p.addParam<unsigned int>("grain",0,"Channel index"); return p;
}
CoatingFVAux::CoatingFVAux(const InputParameters & p)
  : AuxKernel(p), _model(getUserObject<CoatingFV>("model")), _quantity(getParam<std::string>("quantity")),
    _grain(getParam<unsigned int>("grain")) {}
Real CoatingFVAux::computeValue() { return _model.sample(_q_point[_qp],_quantity,_grain); }
InputParameters CoatingFVMetric::validParams()
{
  auto p=GeneralPostprocessor::validParams();
  p.addRequiredParam<UserObjectName>("model","Coating solver");
  p.addRequiredParam<std::string>("quantity","Scalar diagnostic"); return p;
}
CoatingFVMetric::CoatingFVMetric(const InputParameters & p)
  : GeneralPostprocessor(p), _model(getUserObject<CoatingFV>("model")), _quantity(getParam<std::string>("quantity")) {}
Real CoatingFVMetric::getValue() const { return _model.metric(_quantity); }

// Lengths below use um, pressure Pa, hydrodynamic time seconds.
// p = -gamma*1e6*Laplacian(H), Q = -H^3/(3*mu)*permeability*grad(p).
// Backward Euler in H with mobility frozen per hydrodynamic substep.
// Conservative donor-cell advection uses the SAME Q for total volume and solute.
// Grains are substrate-pinned, so their order parameters are not advected.
CoatingFV::~CoatingFV()
{
  if (_flow_solver) KSPDestroy(&_flow_solver);
  if (_flow_rhs) VecDestroy(&_flow_rhs);
  if (_flow_solution) VecDestroy(&_flow_solution);
  if (_flow_matrix) MatDestroy(&_flow_matrix);
}

bool CoatingFV::capillaryTrial(Real dt,std::vector<Real> & qx,std::vector<Real> & qy)
{
  const PetscInt n=_nx*_ny;
  const Real dx=_dx*_lambda,dy=_dy*_lambda;
  auto check=[&](PetscErrorCode e){if(e)mooseError("PETSc thin-film operation failed: ",e);};
  if (!_flow_matrix)
  {
    _flow_lap.resize(n);_flow_height.resize(n);_flow_mx.resize(n);_flow_my.resize(n);
    for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
    {
      const PetscInt q=j*_nx+i;
      auto & s=_flow_lap[q];Real diag=0;
      auto add=[&](PetscInt col,Real w){s.columns.push_back(col);s.values.push_back(-w);diag+=w;};
      if(i)add(q-1,1/(dx*dx));if(i+1<_nx)add(q+1,1/(dx*dx));
      add(((j+1)%_ny)*_nx+i,1/(dy*dy));add(((j+_ny-1)%_ny)*_nx+i,1/(dy*dy));
      s.columns.push_back(q);s.values.push_back(diag);
    }
    check(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,13,nullptr,&_flow_matrix));
    check(MatSetOption(_flow_matrix,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    check(VecCreateSeq(PETSC_COMM_SELF,n,&_flow_rhs));check(VecDuplicate(_flow_rhs,&_flow_solution));
    check(KSPCreate(PETSC_COMM_SELF,&_flow_solver));check(KSPSetType(_flow_solver,KSPPREONLY));
    PC pc;check(KSPGetPC(_flow_solver,&pc));check(PCSetType(pc,PCLU));
    check(PCFactorSetMatSolverType(pc,MATSOLVERMUMPS));
    check(PCFactorSetReuseOrdering(pc,PETSC_TRUE));
  }
  std::vector<Real> mobility(n);
  #pragma omp parallel for num_threads(_fv_threads) schedule(static)
  for(PetscInt q=0;q<n;++q)
  {
    const Real P=_cell_order[q];
    const Real H=_h[q]*_lambda,phi=_a[q]/_h[q],pq=_p[q]/_h[q];
    Real ve_mob_gate = 1.0;
    if(_ve_meniscus && _ve_initialized && _ve_is_pinned && _ve_phi_ps_factor>1e-6)
    {
      const Real x_q_um = (Real(q % _nx) + .5) * dx;
      const Real w_skin = std::max(14.0, 4.5 * dx);
      const Real dx_men = (x_q_um - _ve_x_men) / w_skin;
      if(dx_men > -2.6 && dx_men < 1.8)
      {
        const Real dp_q = std::max(0., pq - 0.0033);
        if(dp_q > 0.)
        {
          const Real phi_loc = (dp_q * dp_q) / (dp_q * dp_q + 0.0014 * 0.0014);
          const Real env = std::exp(-0.5 * (dx_men > 0. ? dx_men * dx_men : 0.35 * dx_men * dx_men));
          // Unyielded viscoelastic polymer skin in receding meniscus arrests capillary leveling during stick phase; fluidizes upon yield/oscillation!
          ve_mob_gate = std::max(0.015, 1.0 - 0.980 * _ve_cy_factor * phi_loc * env);
        }
      }
    }
    const Real blocking=std::pow(std::max(0.,1-std::clamp(P,0.,1.)),_blocking_power)*ve_mob_gate;
    if(_two_layer && _p[q]>0)
    {
      // Stokes in two stacked layers: no slip at the substrate, stress-free top,
      // continuous velocity and shear stress at the interface. Q_k = -M_k dp/dx.
      const Real H1=_layer_u[q]*H,H2=H-H1;
      const Real mu1=_viscosity*relativeViscosity(_layer_b1[q],_layer_p1[q]);
      const Real mu2=_viscosity*relativeViscosity(_top_b[q],_top_p[q]);
      const Real M1=(H*H1*H1/2-H1*H1*H1/6)/mu1,M2=(H*H1-H1*H1/2)*H2/mu1+H2*H2*H2/(3*mu2);
      const Real Msum=M1+M2;
      if(!(Msum>0.) || !std::isfinite(Msum) || H2<0.) { mobility[q]=0.; _flow_fa[q]=phi; _flow_fp[q]=_p[q]/_h[q]; }
      else { mobility[q]=Msum*blocking; _flow_fa[q]=(M1*_layer_b1[q]+M2*_top_b[q])/Msum; _flow_fp[q]=(M1*_layer_p1[q]+M2*_top_p[q])/Msum; }
    }
    else
    {
      const Real mu=_viscosity*relativeViscosity(phi,_p[q]/_h[q]);
      mobility[q]=H*H*H/(3*mu)*blocking;
      if(_two_layer){_flow_fa[q]=phi;_flow_fp[q]=_p[q]/_h[q];}
    }
  }
  auto harmonic=[](Real a,Real b){return a+b>0?2*a*b/(a+b):0.;};
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
   _flow_mx[q]=i+1<_nx?harmonic(mobility[q],mobility[q+1]):0.;
   _flow_my[q]=harmonic(mobility[q],mobility[jp]);}
  // v7: the gap under the blade is confined by the blade and has no free surface. Its cells keep their height
  // (identity rows; applyReservoir refills them) and hold the reservoir pressure, a known boundary value for the free
  // cells next to them, so the meniscus is pinned at the first gap cell with height g.
  std::vector<char> gap;std::vector<Real> divoff;
  std::vector<Real> p_ve;
  if(_ve_meniscus && _ve_initialized && _ve_G_Pa>0. && _ve_phi_ps_factor>1e-6)
  {
    p_ve.assign(n,0.);
    divoff.assign(n,0.);
    const Real x_m = _ve_x_men;
    const Real w_ve = std::max(3.0, 1.85 * dx);
    const Real amp = _ve_G_Pa * _ve_pin_state * _ve_cy_factor * _ve_phi_ps_factor;
    for(unsigned int j=0;j<_ny;++j)
      for(unsigned int i=0;i<_nx;++i)
      {
        const unsigned int q=j*_nx+i;
        const Real x_um=(i+.5)*_dx*_lambda;
        const Real dist=(x_um-x_m)/w_ve;
        if(std::abs(dist)<4.5)
        {
          const Real pq=_p[q]/_h[q];
          const Real dp=std::max(0., pq - 0.0060);
          if(dp>0.) p_ve[q] = -amp * ((dp*dp)/(dp*dp + 0.0075*0.0075)) * std::exp(-0.5*dist*dist);
        }
      }
  }
  int cur_gap_i = -1;
  if(_reservoir)
  {
    gap.assign(n,0);if(divoff.empty())divoff.assign(n,0.);
    const Real edge=(stageXUm(_time*_tau)+_res_off_um)/_lambda;
    for(unsigned int i=0;i<_nx;++i)if((i+.5)*_dx>=edge){cur_gap_i=int(i);break;}
    if(cur_gap_i>=0)
      for(unsigned int j=0;j<_ny;++j)for(unsigned int i=static_cast<unsigned int>(cur_gap_i);i<_nx;++i)gap[j*_nx+i]=1;
  }
  check(MatZeroEntries(_flow_matrix));
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {
    const PetscInt q=j*_nx+i;
    PetscInt r_col[5]; Real r_val[5]; int nr_r=0; Real diag=0;
    auto add=[&](PetscInt col,Real w){r_col[nr_r]=col;r_val[nr_r]=-w;++nr_r;diag+=w;};
    if(i)add(q-1,_flow_mx[q-1]/(dx*dx));
    if(i+1<_nx)add(q+1,_flow_mx[q]/(dx*dx));
    add(((j+1)%_ny)*_nx+i,_flow_my[q]/(dy*dy));
    add(((j+_ny-1)%_ny)*_nx+i,_flow_my[((j+_ny-1)%_ny)*_nx+i]/(dy*dy));
    r_col[nr_r]=q; r_val[nr_r]=diag; ++nr_r;
    const bool fixed=!gap.empty() && gap[q];
    if(!gap.empty() && !fixed){Real d=0;for(int ri=0;ri<nr_r;++ri)if(gap[r_col[ri]])d+=r_val[ri]*_res_p;divoff[q]+=d;}
    if(!p_ve.empty() && !fixed){Real dve=0;for(int ri=0;ri<nr_r;++ri)if(gap.empty() || !gap[r_col[ri]])dve-=r_val[ri]*p_ve[r_col[ri]];divoff[q]+=dve;}
    PetscInt c13[16]; PetscScalar v13[16]; int n13=0;
    auto add13=[&](PetscInt col, PetscScalar val)
    {
      for(int ci=0;ci<n13;++ci) if(c13[ci]==col){v13[ci]+=val;return;}
      c13[n13]=col; v13[n13]=val; ++n13;
    };
    add13(q, 1.0);
    const Real scale_dt = dt*_surface_tension*1e6;
    for(int ri=0;ri<nr_r;++ri)
    {
      const PetscInt k=r_col[ri]; const Real m=r_val[ri];
      const bool zero=fixed || (!gap.empty() && gap[k]);
      const auto & s=_flow_lap[k];
      for(std::size_t l=0;l<s.columns.size();++l)
        add13(s.columns[l], zero ? 0. : scale_dt * m * s.values[l]);
    }
    check(MatSetValues(_flow_matrix,1,&q,n13,c13,v13,ADD_VALUES));
  }
  check(MatAssemblyBegin(_flow_matrix,MAT_FINAL_ASSEMBLY));check(MatAssemblyEnd(_flow_matrix,MAT_FINAL_ASSEMBLY));
  check(MatSetOption(_flow_matrix,MAT_KEEP_NONZERO_PATTERN,PETSC_TRUE));
  PetscScalar * rhs;check(VecGetArray(_flow_rhs,&rhs));
  // Solve only height deviations: the constant mode has exactly zero pressure.
  // This avoids subtracting large, nearly equal values in the capillary solve.
  const Real reference=_h[0]*_lambda;Real deviation=0;
  for(PetscInt q=0;q<n;++q)deviation+=_h[q]*_lambda-reference;
  const Real mean=reference+deviation/n;
  for(PetscInt q=0;q<n;++q)rhs[q]=_h[q]*_lambda-mean;
  if(!divoff.empty())for(PetscInt q=0;q<n;++q)rhs[q]-=dt*divoff[q];
  check(VecRestoreArray(_flow_rhs,&rhs));
  check(KSPSetOperators(_flow_solver,_flow_matrix,_flow_matrix));
  check(KSPSolve(_flow_solver,_flow_rhs,_flow_solution));
  KSPConvergedReason reason;check(KSPGetConvergedReason(_flow_solver,&reason));
  if(reason<0)return false;
  Vec residual;check(VecDuplicate(_flow_rhs,&residual));
  check(MatMult(_flow_matrix,_flow_solution,residual));check(VecAXPY(residual,-1.,_flow_rhs));
  PetscReal nr,nb;check(VecNorm(residual,NORM_2,&nr));check(VecNorm(_flow_rhs,NORM_2,&nb));
  if(nr>1e-6*std::max(nb,1e-30))
  {
    Vec delta;check(VecDuplicate(_flow_rhs,&delta));
    for(int it=0;it<4 && nr>1e-6*std::max(nb,1e-30);++it)
    {
      check(KSPSolve(_flow_solver,residual,delta));check(VecAXPY(_flow_solution,-1.,delta));
      check(MatMult(_flow_matrix,_flow_solution,residual));check(VecAXPY(residual,-1.,_flow_rhs));
      check(VecNorm(residual,NORM_2,&nr));++_flow_refinements;
    }
    check(VecDestroy(&delta));
  }
  check(VecDestroy(&residual));
  if(std::isfinite(nr))_flow_residual=std::max(_flow_residual,nr/std::max(nb,1e-30));
  if(!std::isfinite(nr) || nr>1e-5*std::max(nb,1e-30))return false;
  const PetscScalar * solution;check(VecGetArrayRead(_flow_solution,&solution));
  for(PetscInt q=0;q<n;++q)_flow_height[q]=PetscRealPart(solution[q]);
  check(VecRestoreArrayRead(_flow_solution,&solution));
  for(PetscInt q=0;q<n;++q)
  {
    Real lap=0;const auto & s=_flow_lap[q];
    for(std::size_t l=0;l<s.columns.size();++l)lap+=s.values[l]*_flow_height[s.columns[l]];
    _flow_p[q]=_surface_tension*1e6*lap + (!p_ve.empty() ? p_ve[q] : 0.);
    if(!gap.empty() && gap[q])_flow_p[q]=_res_p;
  }
  for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
  {const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
   qx[q]=i+1<_nx?-_flow_mx[q]*(_flow_p[q+1]-_flow_p[q])/dx:0.;
   qy[q]=-_flow_my[q]*(_flow_p[jp]-_flow_p[q])/dy;}
  return true;
}

// v7 moving reservoir: the gap under the blade (x >= evaporation border + offset) stays full at the gap height and
// holds no crystals. Each row is refilled by upwind plug flow from the far end of the domain, where ink of the initial
// composition enters, so the solute boundary layer of the meniscus can extend under the blade. The net C8, PS and
// solvent crossing the far end are accumulated for the balances.
void CoatingFV::applyReservoir()
{
  if(!_reservoir)return;
  const auto n=_nx*_ny;
  const Real edge=(stageXUm(_time*_tau)+_res_off_um)/_lambda,Hr=_res_h_um/_lambda;
  unsigned int first=_nx;
  for(unsigned int i=0;i<_nx;++i)if((i+.5)*_dx>=edge){first=i;break;}
  if(first==_nx)return;
  Real da=0,dp=0,ds=0;
  std::vector<Real> F(_nx),cA(_nx),cP(_nx);
  for(unsigned int j=0;j<_ny;++j)
  {
    // Face i lies between cells i and i+1 (i = nx-1: the far end). F>0 carries ink towards the blade edge.
    Real acc=0;
    for(unsigned int i=first;i<_nx;++i)
    {
      const auto q=j*_nx+i;acc+=Hr-_h[q];F[i]=acc;
      const bool far=i+1==_nx;
      if(F[i]>0){cA[i]=far?_phi0:_a[q+1]/_h[q+1];cP[i]=far?_ps0:_p[q+1]/_h[q+1];}
      else{cA[i]=_a[q]/_h[q];cP[i]=_p[q]/_h[q];}
    }
    for(unsigned int i=first;i<_nx;++i)
    {
      const auto q=j*_nx+i;
      _a[q]+=F[i]*cA[i]-(i>first?F[i-1]*cA[i-1]:0.);
      _p[q]+=F[i]*cP[i]-(i>first?F[i-1]*cP[i-1]:0.);
      _h[q]=Hr;
      for(unsigned int k=0;k<(_continuous_grains?_high_channel:_nc);++k)if(_channel_active[k]){_eta[k*n+q]=0.;_en[k*n+q]=0.;}
    }
    const Real last=F[_nx-1];
    da+=last*cA[_nx-1];dp+=last*cP[_nx-1];ds+=last*(1-cA[_nx-1]-cP[_nx-1]);
  }
  _res_a+=da*_dx*_dy;_res_ps+=dp*_dx*_dy;_res_s+=ds*_dx*_dy;
}

void CoatingFV::advanceFlow(Real seconds)
{
  const auto n=_nx*_ny;const Real dx=_dx*_lambda,dy=_dy*_lambda;
  std::vector<Real> qx(n),qy(n),ax(n),ay(n),px(n),py(n),nextH(n),nextA(n),nextP(n);
  Real remaining=seconds;
  while(remaining>1e-13)
  {
    refreshCellOrder();
    partitionLayers(false);
    Real dt=remaining;bool accepted=false;
    if(_flow_try>0)dt=std::min(dt,_flow_try);
    for(unsigned int retry=0;retry<40 && !accepted;++retry)
    {
      if(!capillaryTrial(dt,qx,qy)){dt*=.5;++_flow_rejects;_flow_try=dt;continue;}
      Real cfl=0;
      for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
        const Real out=(std::max(qx[q],0.)+std::max(i?-qx[q-1]:0.,0.))/dx+
                       (std::max(qy[q],0.)+std::max(-qy[jm],0.))/dy;
        cfl=std::max(cfl,dt*out/(_h[q]*_lambda));
      }
      if(cfl>_flow_cfl){dt*=.5;++_flow_rejects;_flow_try=dt;continue;}
      for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i,jp=((j+1)%_ny)*_nx+i;
        const auto fromX=qx[q]>=0?q:std::min(q+1,n-1),fromY=qy[q]>=0?q:jp;
        // Each layer carries its own composition with its own share of the flux; columns
        // without PS keep the one-layer arithmetic (q*a/h) exactly.
        auto adv=[&](unsigned int k,Real flux,bool polymer)
        {
          if(_two_layer && _p[k]>0)return flux*(polymer?_flow_fp[k]:_flow_fa[k]);
          return flux*(polymer?_p[k]:_a[k])/_h[k];
        };
        ax[q]=adv(fromX,qx[q],false);ay[q]=adv(fromY,qy[q],false);
        px[q]=adv(fromX,qx[q],true);py[q]=adv(fromY,qy[q],true);
      }
      bool valid=true;
      for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
        nextH[q]=_h[q]-dt/_lambda*((qx[q]-(i?qx[q-1]:0.))/dx+(qy[q]-qy[jm])/dy);
        nextA[q]=_a[q]-dt/_lambda*((ax[q]-(i?ax[q-1]:0.))/dx+(ay[q]-ay[jm])/dy);
        nextP[q]=_p[q]-dt/_lambda*((px[q]-(i?px[q-1]:0.))/dx+(py[q]-py[jm])/dy);
        if(!(nextH[q]>0 && nextA[q]>0 && nextP[q]>=0 && nextA[q]+nextP[q]<nextH[q] && std::isfinite(nextH[q])))valid=false;
      }
      if(!valid){dt*=.5;++_flow_rejects;_flow_try=dt;continue;}
      for(unsigned int j=0;j<_ny;++j)for(unsigned int i=0;i<_nx;++i)
      {
        const auto q=j*_nx+i,jm=((j+_ny-1)%_ny)*_nx+i;
        const Real H=.5*(_h[q]+nextH[q])*_lambda;
        _flow_u[q]=.5*(qx[q]+(i?qx[q-1]:0.))/H;
        _flow_v[q]=.5*(qy[q]+qy[jm])/H;
      }
      _h.swap(nextH);_a.swap(nextA);_p.swap(nextP);remaining-=dt;++_flow_steps;accepted=true;
      if(_reservoir)_flow_try=cfl>0?std::min(2*dt,.9*dt*_flow_cfl/cfl):2*dt; else _flow_try=(retry>0)?dt:(cfl>0?std::min(1.5*dt,.9*dt*_flow_cfl/cfl):1.5*dt);
      applyReservoir();
    }
    if(!accepted)mooseError("Hydrodynamic positivity/CFL retries exhausted");
  }
  refreshCellOrder();
  partitionLayers();  // histories recorded after the flow see the advected state
}

// Lazy Lagrangian precursor orientation histories, evaluated only at CNT attempts.
// Stored liquid u_bar,v_bar,H,phi are restartable. No attached crystal is rotated.
void CoatingFV::recordOrientationHistory()
{
  if(!_shear_orientation)return;
  const Real t=_time*_tau;
  if(!_ori_times.empty() && t-_ori_times.back()<_ori_history_dt*(1-1e-9))return;
  const auto n=_nx*_ny;
  while(!_ori_times.empty() && (_ori_history.size()+4*n)*sizeof(Real)>_ori_budget_mb*1024*1024)
  {
    _ori_times.erase(_ori_times.begin());
    _ori_history.erase(_ori_history.begin(), _ori_history.begin() + 4*n);
  }
  partitionLayers();  // the frame stores the current air-side layer, not the pre-step partition
  _ori_times.push_back(t);
  const Real u_osc_rms = (_osc_amp_um > 0. && _osc_freq_hz > 0.) ? (0.045 * 2. * libMesh::pi * _osc_freq_hz * _osc_amp_um) : 0.;
  const Real x_st_now = _xeb + _speed * t;
  const Real w_sh = std::max(18.0, 5.0 * _dx * _lambda);
  for(unsigned int field=0;field<4;++field)for(unsigned int q=0;q<n;++q)
  {
    if(field==0)
    {
      Real u_eff = _flow_u[q];
      if(u_osc_rms > 0. && _cell_order[q] < 0.25)
      {
        const Real xq = (Real(q % _nx) + .5) * _dx * _lambda;
        const Real dxs = (xq - x_st_now) / w_sh;
        if(std::abs(dxs) < 3.5) u_eff -= u_osc_rms * std::exp(-0.5 * dxs * dxs);
      }
      _ori_history.push_back(u_eff);
    }
    else
      _ori_history.push_back(field==1?_flow_v[q]:field==2?_h[q]*_lambda:std::log(precursorViscosity(q)));
  }
}

std::array<Real,10> CoatingFV::orientationFluid(std::size_t frame,Real x,Real y) const
{
  const unsigned int n=_nx*_ny;
  const Real dx=_dx*_lambda,dy=_dy*_lambda;
  x=std::clamp(x,0.,_lx);y=std::fmod(y,_ly);if(y<0)y+=_ly;
  const Real xx=x/dx-.5,yy=y/dy-.5;
  const int i0=std::floor(xx),j0=std::floor(yy);
  const Real tx=xx-i0,ty=yy-j0;
  auto value=[&](unsigned int f,int i,int j)
  {
    const Real sign=(f==0 && (i<0 || i>=int(_nx)))?-1.:1.;
    i=std::clamp(i,0,int(_nx)-1);j=(j%int(_ny)+_ny)%_ny;
    const unsigned int q=j*_nx+i;
    if(frame<_ori_times.size())return sign*_ori_history[frame*4*n+f*n+q];
    return sign*(f==0?_flow_u[q]:f==1?_flow_v[q]:f==2?_h[q]*_lambda:std::log(precursorViscosity(q)));
  };
  std::array<Real,10> a{};
  for(unsigned int f=0;f<4;++f)
  {
    const Real v00=value(f,i0,j0),v10=value(f,i0+1,j0),v01=value(f,i0,j0+1),v11=value(f,i0+1,j0+1);
    a[f]=(1-ty)*((1-tx)*v00+tx*v10)+ty*((1-tx)*v01+tx*v11);
    if(f<3){a[4+2*f]=((1-ty)*(v10-v00)+ty*(v11-v01))/dx;
             a[5+2*f]=((1-tx)*(v01-v00)+tx*(v11-v10))/dy;}
  }
  return a; // u,v,H,phi,ux,uy,vx,vy,Hx,Hy
}

CoatingShearOrientation::G CoatingFV::precursorGradient(const std::array<Real,10> & a) const
{
  return CoatingShearOrientation::lubricationGradient(a[0],a[1],a[2],a[4],a[5],a[6],a[7],a[8],a[9],_ori_layer);
}

Real CoatingFV::precursorAngle(unsigned int cell,Real x,Real y)
{
  using namespace CoatingShearOrientation;
  struct Segment { Real dt,Dr;G g; };
  std::vector<Segment> path;
  Real right=_time*_tau;
  std::size_t upper=_ori_times.size(); // virtual current-fluid snapshot
  const Real f=1.5*_ori_layer*(2-_ori_layer);
  _ori_birth_strain=0;_ori_birth_steps=0;_ori_birth_maxPe=0;
  _ori_birth_surface_shear=0;
  for(std::size_t k=_ori_times.size();k>0;--k)
  {
    const std::size_t lower=k-1;const Real dt=right-_ori_times[lower];
    if(dt<=1e-13){upper=lower;right=_ori_times[lower];continue;}
    auto midFluid=[&](Real px,Real py)
    {
      const auto a=orientationFluid(lower,px,py),b=orientationFluid(upper,px,py);
      std::array<Real,10> m{};for(unsigned int z=0;z<10;++z)m[z]=.5*(a[z]+b[z]);return m;
    };
    const auto initial=midFluid(x,y);
    const Real mx=std::clamp(x-.5*dt*f*initial[0],0.,_lx),my=y-.5*dt*f*initial[1];
    const auto a=midFluid(mx,my);const auto g=precursorGradient(a);
    const Real T=temperature(mx,my,right-.5*dt);
    const Real Dr=_ori_Dr*(T/_film_K)*std::exp(-a[3]);
    Real norm=0;for(const auto z:g)norm+=z*z;norm=std::sqrt(norm);
    if(path.empty())_ori_birth_surface_shear=std::hypot(g[2],g[5]);
    _ori_birth_strain+=norm*dt;_ori_birth_maxPe=std::max(_ori_birth_maxPe,norm/Dr);
    path.push_back({dt,Dr,g});x=std::clamp(x-dt*f*a[0],0.,_lx);y-=dt*f*a[1];
    right=_ori_times[lower];upper=lower;
  }
  auto & rng=_ori_rng[cell];V p=isotropic(rng);
  const Real beta=(_ori_aspect*_ori_aspect-1)/(_ori_aspect*_ori_aspect+1);
  for(auto it=path.rbegin();it!=path.rend();++it)
  {
    Real norm=0;for(auto z:it->g)norm+=z*z;
    const Real step_rate=std::sqrt(norm)+it->Dr;
    auto gradient=it->g;for(auto & z:gradient)z*=_ori_coupling;
    _ori_birth_steps+=CoatingShearOrientation::advance(p,gradient,beta,it->Dr,it->dt,_ori_angular_step,rng,step_rate);
  }
  _ori_birth_pz2=p[2]*p[2];_ori_trajectories++;_ori_substeps+=_ori_birth_steps;
  return azimuth(p,_ori_offset,rng);
}
