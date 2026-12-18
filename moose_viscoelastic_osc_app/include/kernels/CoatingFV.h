#pragma once
#include "GeneralUserObject.h"
#include "AuxKernel.h"
#include "GeneralPostprocessor.h"
#include "CoatingNucleation.h"
#include "CoatingGrowth.h"
#include <fstream>
#include "petscksp.h"
#include "CoatingShearOrientation.h"
#include "CoatingTernaryThermo.h"
#include "CoatingTwoLayer.h"

/** Explicit conservative coating evolution owned and executed by MOOSE in C++. */
class CoatingFV : public GeneralUserObject
{
public:
  static InputParameters validParams();
  CoatingFV(const InputParameters & p);
  ~CoatingFV() override;
  void initialize() override {}
  void execute() override;
  void finalize() override {}
  Real sample(const Point &, const std::string &, unsigned int) const;
  Real metric(const std::string &) const;
protected:
  void advance(Real dt);
  Real relativeViscosity(Real b,Real p) const;
  Real kineticViscosity(Real b,Real p) const;
  Real ternaryEnergy() const;
  const CoatingTernaryThermo::Parameters _ternary;
  const bool _kinetic_viscosity,_binary_reserves,_binary_BS_mobility,_binary_gradients;
  const Real _ps0,_alphaP,_P_mobility,_BP_mobility,_solvent_floor;
  Real & _psmass0;
  std::vector<Real> & _p;
  std::vector<Real> _pn,_muP,_dfP,_px,_py,_donor;
  void advanceFlow(Real seconds);
  bool capillaryTrial(Real dt, std::vector<Real> & qx, std::vector<Real> & qy);
  void recordOrientationHistory();
  std::array<Real,10> orientationFluid(std::size_t frame,Real x,Real y) const;
  CoatingShearOrientation::G precursorGradient(const std::array<Real,10> &) const;
  Real precursorAngle(unsigned int cell,Real x_um,Real y_um);
  const bool _shear_orientation;
  const Real _ori_Dr,_ori_aspect,_ori_layer,_ori_offset,_ori_history_dt,_ori_angular_step,_ori_budget_mb,_ori_coupling;
  std::vector<Real> & _ori_times;
  std::vector<Real> & _ori_history;
  std::vector<std::uint64_t> & _ori_rng;
  unsigned long & _ori_trajectories;
  unsigned long & _ori_substeps;
  Real _ori_birth_strain=0,_ori_birth_pz2=0,_ori_birth_maxPe=0,_ori_birth_surface_shear=0;
  unsigned long _ori_birth_steps=0;
  const bool _flow;
  const Real _viscosity,_surface_tension,_flow_dt,_flow_cfl,_viscosity_alpha,_blocking_power;
  Real & _flow_pending;
  unsigned long & _flow_steps;
  unsigned long & _flow_rejects;
  Real & _flow_residual;
  std::vector<Real> & _flow_u;
  std::vector<Real> & _flow_v;
  std::vector<Real> & _flow_p;
  Mat _flow_matrix=nullptr;
  Vec _flow_rhs=nullptr,_flow_solution=nullptr;
  KSP _flow_solver=nullptr;
  bool _flow_mumps_configured=false;
  int _flow_last_gap_i=-2;
  bool _flow_last_pinned=true;
  Real _flow_last_dt=-1.0;
  unsigned int _flow_pc_age=9999;
  struct FlowStencil { std::vector<PetscInt> columns; std::vector<Real> values; };
  std::vector<FlowStencil> _flow_lap;
  std::vector<Real> _flow_mx,_flow_my,_flow_height;
  void insertEvents();
  void openNucleationLog();
  struct Event { Real t,x,y,r; unsigned int channel; unsigned long id=0; Real theta=0; };
  bool insertEmbryo(const Event &,unsigned int * actual_channel=nullptr);
  Real temperature(Real x_um,Real y_um,Real t_s) const;
  CoatingNucleation::State nucleationState(Real phi,Real T,Real ps) const;
  Real prepareNucleation(Real dt);
  void finishNucleation(Real dt);
  const unsigned int _fv_threads;
  const unsigned int _nx,_ny,_nc;
  const Real _lx,_ly,_dx,_dy,_step,_end,_phi0,_h0,_hfloor_fraction,_ke,_speed,_xeb,_lambda,_tau;
  const bool _aniso;
  const Real _growth_multiplier,_diffusion_multiplier;
  const bool _match_liquidus,_track_lineage;
  Real _beta_offset=-1.3;
  std::vector<unsigned long> & _lineage;
  std::vector<unsigned long> & _lineage_next;
  std::vector<unsigned int> & _owner;
  std::vector<unsigned int> & _owner_next;
  std::vector<Real> & _birth_times;
  std::vector<bool> & _channel_active;
  std::vector<Real> & _angles;
  std::vector<unsigned long> & _grain_ids;
  const bool _continuous_grains;
  const Real _birth_kappa,_birth_axis;
  // Segments generating a centrosymmetric Wulff polygon in crystal XY coordinates.
  std::vector<Real> _generators;
  std::vector<Real> _generator_rho2;
  const Real _rounding;
  const bool _cnt;
  CoatingNucleation::Parameters _nucleation;
  CoatingNucleation::Context _cnt_context;
  const Real _film_K,_Tgx,_Tgy,_Tramp,_cnt_radius;
  const Real _cnt_occupancy;
  std::vector<Real> & _cnt_rate;
  std::vector<Real> & _cnt_clock;
  std::vector<std::uint64_t> & _cnt_rng;
  std::ofstream _cnt_log;
  unsigned long & _cnt_events;
  unsigned long & _cnt_rejections;
  Real & _cnt_expected;
  Real & _cnt_first;
  Real _gradient_norm=0;
  Real & _time;
  Real & _mass0;
  Real & _solvent0;
  Real & _evaporated;
  Real & _onset;
  Real & _projection;
  Real & _maxlimit;
  unsigned long & _steps;
  unsigned long & _insertions;
  unsigned long & _limited;
  std::size_t & _cursor;
  std::vector<Event> _schedule;
  std::vector<Real> & _a;
  std::vector<Real> & _h;
  std::vector<Real> & _eta;
  std::vector<Real> & _phi;
  std::vector<Real> & _mu;
  std::vector<Real> & _M;
  std::vector<Real> & _f;
  std::vector<Real> & _df;
  std::vector<Real> & _sum;
  std::vector<Real> & _fa;
  std::vector<Real> & _fb;
  std::vector<Real> & _hn;
  std::vector<Real> & _an;
  std::vector<Real> & _en;
  std::vector<Real> & _jx;
  std::vector<Real> & _jy;
  std::vector<Real> & _fx;
  std::vector<Real> & _fy;
  std::vector<Real> & _incoming;
  std::vector<Real> & _outgoing;
  std::vector<Real> & _rin;
  std::vector<Real> & _rout;
  // Local-equilibrium two-layer partition (substrate layer 1, air-side layer 2).
  void partitionLayers(bool force=true);
  void partitionCell(unsigned int q);
  Real cellOrder(unsigned int q) const;
  Real topB(unsigned int q) const { return _two_layer?_top_b[q]:_a[q]/_h[q]; }
  Real topP(unsigned int q) const { return _two_layer?_top_p[q]:_p[q]/_h[q]; }
  // Precursors move in the air-side liquid; PS-free cells use the column exactly as before.
  Real precursorViscosity(unsigned int q) const
  { return _two_layer && _p[q]>0?relativeViscosity(_top_b[q],_top_p[q]):relativeViscosity(_a[q]/_h[q],_p[q]/_h[q]); }
  const bool _two_layer;
  const CoatingTwoLayer::Wall _wall;
  std::vector<Real> & _layer_u;
  std::vector<Real> & _layer_b1;
  std::vector<Real> & _layer_p1;
  Real & _partition_residual;
  unsigned long & _partition_unconverged;
  std::vector<Real> _top_b,_top_p,_psi2,_flow_fa,_flow_fp,_part_a,_part_p,_part_h,_part_ord;
  unsigned int _partition_reports=0;
  // Inverse width of the logistic evaporation onset (1/lambda); 0.1 reproduces v4.
  const Real _gate_inv;
  // One-sided evaporation kinetic height (um); 0 keeps the v5 flux.
  const Real _kinetic_h_um;
  // v7: moving ink reservoir under the blade and evaporation per unit width (both off by default).
  const bool _reservoir;
  const Real _res_h_um,_res_off_um,_res_p,_qe_um2_s;
  Real & _res_a;
  Real & _res_ps;
  Real & _res_s;
  std::vector<Real> _sig;
  void applyReservoir();
  // v7 step 2: static-meniscus start (film height, um; <0 keeps the flat h0 film) and remembered flow substep.
  const Real _res_film_um;
  Real & _flow_try;
  unsigned long _flow_refinements=0;
  // v8: explicit-step stability guard
  const bool _stab_guard;
  const Real _stab_limit;
  Real _aniso_gamma2=1;
  unsigned long _stab_limited_steps=0;
  Real _stab_number_max=0,_stab_dt_min=0;
  Real _cached_exp_rate=0,_cached_eta_rate=0;
  Real explicitRate() const;
  void computeExplicitRates(Real & comp_rate, Real & eta_rate) const;

  // Active-channel 2D (x, circular-y) bounding intervals & single-barrier O(1) cell order cache
  unsigned int _high_channel=0;
  std::vector<int> _chan_ilo,_chan_ihi,_chan_j0,_chan_jlen;
  std::vector<Real> _cell_order,_cell_se2,_cell_wells,_cell_tot;
  bool inChanY(unsigned int j, int j0, int jlen) const
  {
    if (jlen >= int(_ny)) return true;
    if (jlen <= 0) return false;
    const int dj = int(j) >= j0 ? (int(j) - j0) : (int(j) + int(_ny) - j0);
    return dj < jlen;
  }
  void refreshCellOrder();

  // Viscoelastic receding-meniscus pinning-depinning & periodic stage oscillation
  const bool _ve_meniscus;
  const Real _ve_tau_s,_ve_yield_um,_ve_G_Pa,_ve_cy_tau_s,_ve_cy_n;
  const Real _osc_amp_um,_osc_freq_hz;
  Real & _ve_x_men;
  Real & _ve_x_dry_eq;
  Real & _ve_stretch_um;
  Real & _ve_pin_state;
  Real & _ve_gammadot_eff;
  bool & _ve_is_pinned;
  bool & _ve_initialized;
  Real _ve_cy_factor=1.0,_ve_phi_ps_factor=0.0,_ve_p_men_cached=0.0;
  Real stageXUm(Real t_s) const;
  Real stageOscVelUmS(Real t_s) const;
  void advanceViscoelasticMeniscus(Real dt_s);
};

class CoatingFVAux : public AuxKernel
{
public:
  static InputParameters validParams();
  CoatingFVAux(const InputParameters & p);
protected:
  Real computeValue() override;
  const CoatingFV & _model;
  const std::string _quantity;
  const unsigned int _grain;
};

class CoatingFVMetric : public GeneralPostprocessor
{
public:
  static InputParameters validParams();
  CoatingFVMetric(const InputParameters & p);
  void initialize() override {}
  void execute() override {}
  Real getValue() const override;
protected:
  const CoatingFV & _model;
  const std::string _quantity;
};
