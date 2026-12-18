#include "CoatingEquation.h"
#include <fstream>
#include <algorithm>
#include <cmath>

registerMooseObject("CoatingApp", CoatingEquation);

InputParameters
CoatingEquation::validParams()
{
  auto p = ADKernel::validParams();
  p.addRequiredParam<MooseEnum>("equation", MooseEnum("mass potential height grain"), "Equation");
  p.addRequiredCoupledVar("concentration", "Thickness-averaged solute volume fraction");
  p.addRequiredCoupledVar("height", "Wet film height in micrometers");
  p.addRequiredCoupledVar("chemical_potential", "Dimensionless exchange chemical potential");
  p.addRequiredCoupledVar("grains", "Bounded crystal order parameters");
  p.addParam<unsigned int>("grain_index", 0, "Order parameter channel index");
  // Michels et al., SI Table S1, DOI 10.1038/s41563-020-0760-2.
  p.addParam<Real>("chi", 1.17, "chi parameter"); p.addParam<Real>("a0", -1.3, "a0 parameter"); p.addParam<Real>("a2", 2.5, "a2 parameter");
  p.addParam<Real>("W", 2.92, "W parameter"); p.addParam<Real>("omega", 10.0, "omega parameter");
  p.addParam<Real>("kappa", .0975, "kappa parameter"); p.addParam<Real>("epsilon", .217, "epsilon parameter");
  p.addParam<Real>("DB", .577, "DB parameter"); p.addParam<Real>("NA", 15.0, "NA parameter"); p.addParam<Real>("kc", 1.0, "kc parameter");
  p.addParam<Real>("lambda_um", 3.24, "lambda um parameter"); p.addParam<Real>("tau_s", .00607, "tau s parameter");
  p.addParam<Real>("evaporation", .0266, "evaporation parameter"); p.addParam<Real>("xi", .1, "xi parameter");
  p.addParam<Real>("initial_border_um", 32.4, "initial border um parameter"); p.addParam<Real>("speed_um_s", 258.35, "speed um s parameter");
  p.addParam<Real>("initial_height_um", 1.88892, "initial height um parameter");
  // Same dry-film regularization as the Python coating preview, not calibrated.
  p.addParam<Real>("height_floor_fraction", .02, "height floor fraction parameter");
  p.addParam<bool>("anisotropic", false, "anisotropic parameter");
  p.addParam<Real>("orientation_deg", 0.0, "orientation deg parameter");
  p.addParam<Real>("gamma_a", 1.05, "gamma a parameter"); p.addParam<Real>("gamma_b", .95, "gamma b parameter");
  p.addParam<Real>("rounding", .08, "rounding parameter");
  p.addParam<Real>("normalizer", 1.2924316725, "normalizer parameter");
  p.addParam<FileName>("events_file", "", "t(s) x(um) y(um) radius(um) channel, no header");
  // A finite pulse realizes an embryo attempt, then releases it to gradient flow.
  // Pulse sensitivity is checked separately; this is not an experimental rate.
  p.addParam<Real>("pulse_s", .0003035, "pulse s parameter");
  p.addParam<Real>("pulse_strength_s_inv", 16474.46458, "pulse strength s inv parameter");
  p.addParam<Real>("transverse_um", 75.0, "transverse um parameter");
  p.addParam<Real>("event_bin_um", 5.0, "event bin um parameter");
  return p;
}

CoatingEquation::CoatingEquation(const InputParameters & p)
  : ADKernel(p), _equation(getParam<MooseEnum>("equation")),
    _c(adCoupledValue("concentration")), _h(adCoupledValue("height")),
    _mu(adCoupledValue("chemical_potential")), _c_old(coupledValueOld("concentration")),
    _h_old(coupledValueOld("height")), _grain_old(coupledValueOld("grains", getParam<unsigned int>("grain_index"))), _gc(adCoupledGradient("concentration")),
    _gm(adCoupledGradient("chemical_potential")), 
    _grain(getParam<unsigned int>("grain_index")),
    _chi(getParam<Real>("chi")), _a0(getParam<Real>("a0")), _a2(getParam<Real>("a2")),
    _W(getParam<Real>("W")), _omega(getParam<Real>("omega")), _kap(getParam<Real>("kappa")),
    _eps(getParam<Real>("epsilon")), _DB(getParam<Real>("DB")), _NA(getParam<Real>("NA")),
    _kc(getParam<Real>("kc")), _lambda(getParam<Real>("lambda_um")), _tau(getParam<Real>("tau_s")),
    _ke(getParam<Real>("evaporation")), _xi(getParam<Real>("xi")),
    _xeb(getParam<Real>("initial_border_um")), _speed(getParam<Real>("speed_um_s")),
    _h0(getParam<Real>("initial_height_um")), _floor(getParam<Real>("height_floor_fraction")),
    _anisotropic(getParam<bool>("anisotropic")),
    _angle(getParam<Real>("orientation_deg") * libMesh::pi / 180),
    _ga(getParam<Real>("gamma_a")), _gb(getParam<Real>("gamma_b")),
    _rho(getParam<Real>("rounding")), _normalizer(getParam<Real>("normalizer")),
    _pulse(getParam<Real>("pulse_s")), _strength(getParam<Real>("pulse_strength_s_inv")),
    _ly(getParam<Real>("transverse_um")), _bin(getParam<Real>("event_bin_um"))
{
  for (const auto k : make_range(coupledComponents("grains")))
    _etas.push_back(&adCoupledValue("grains", k));
  if (_equation == "grain" && !getParam<FileName>("events_file").empty())
  {
    std::ifstream input(getParam<FileName>("events_file"));
    if (!input) mooseError("Cannot read nucleation event schedule");
    Event e; unsigned int channel;
    while (input >> e.t >> e.x >> e.y >> e.r >> channel)
      if (channel == _grain)
        for (int shift = -1; shift <= 1; ++shift)
        {
          Event copy = e; copy.y += shift * _ly;
          const Real reach = e.r + .6 * _lambda;
          for (int i = std::floor((e.x-reach)/_bin); i <= std::floor((e.x+reach)/_bin); ++i)
            for (int j = std::floor((copy.y-reach)/_bin); j <= std::floor((copy.y+reach)/_bin); ++j)
              _events[{i,j}].push_back(copy);
        }
    for (auto & [key, list] : _events)
      std::sort(list.begin(), list.end(), [](const auto & a, const auto & b) { return a.t < b.t; });
  }
}

Real
CoatingEquation::embryoWeight() const
{
  auto it = _events.find({int(std::floor(_q_point[_qp](0)/_bin)),
                          int(std::floor(_q_point[_qp](1)/_bin))});
  if (it == _events.end()) return 0;
  const auto & list = it->second;
  auto start = std::lower_bound(list.begin(), list.end(), _t-_dt-_pulse,
                               [](const Event & e, Real time) { return e.t < time; });
  Real weight = 0;
  for (auto e = start; e != list.end() && e->t <= _t; ++e)
  {
    const Real overlap = std::max(0.0, std::min(_t,e->t+_pulse)-std::max(_t-_dt,e->t));
    if (!overlap) continue;
    const Real radius = std::hypot(_q_point[_qp](0)-e->x, _q_point[_qp](1)-e->y);
    weight += overlap/_dt*.5*(1-std::tanh((radius-e->r)/(.15*_lambda)));
  }
  return weight;
}

ADReal
CoatingEquation::computeQpResidual()
{
  // Extend constitutive expressions during Newton iterations only. The field
  // is never clipped, and accepted-state bounds and mass are independently checked.
  const ADReal c = std::max(ADReal(1e-8), std::min(ADReal(1-1e-8), _c[_qp]));
  const ADReal base = sqrt(1-c);
  ADReal P=0, sum=0, sum2=0, wells=0;
  for (const auto * values : _etas)
  {
    const auto & e = (*values)[_qp];
    P += e*e*e*(10-15*e+6*e*e);
    sum += e; sum2 += e*e; wells += e*e*(1-e)*(1-e);
  }
  const ADReal fa = c*log(c)+(1-c)*log(1-c)+_chi*c*(1-c);
  const ADReal fb = _a0+_a2*(c-1)*(c-1);
  const ADReal df = (1-P)*(log(c)-log(1-c)+_chi*(1-2*c))+P*2*_a2*(c-1);
  if (_equation == "mass")
  {
    const ADReal M = _DB*base*((1-c)*(1-c)*c*_NA*std::pow(_NA,-1.0/3)+c*c*(1-c));
    return _test[_i][_qp]*(_h[_qp]*_c[_qp]-_h_old[_qp]*_c_old[_qp])/_dt
         + _lambda*_lambda/_tau*_h[_qp]*M*(_gm[_qp]*_grad_test[_i][_qp]);
  }
  if (_equation == "potential")
    return _test[_i][_qp]*(_mu[_qp]-df)-4*_kap*_lambda*_lambda*(_gc[_qp]*_grad_test[_i][_qp]);
  if (_equation == "height")
  {
    const ADReal f = (1-P)*fa+P*fb+_W*wells+.5*_omega*(sum*sum-sum2);
    const ADReal taper = std::max(ADReal(0),std::min(ADReal(1),(.995-c)/.025));
    const ADReal height_taper = std::max(ADReal(0), std::min(ADReal(1),
                               (_h[_qp]-_h0*_floor)/(.02*_h0)));
    const Real front = _xeb+_speed*_t;
    const Real ke = _ke/(1+std::exp(_xi*(_q_point[_qp](0)-front)/_lambda));
    const ADReal sigma = _lambda/_tau*ke*exp(f-c*df)*taper*height_taper;
    return _test[_i][_qp]*((_h[_qp]-_h_old[_qp])/_dt+sigma);
  }
  const ADReal e = _u[_qp];
  const ADReal de = 2*_W*e*(1-e)*(1-2*e)+30*e*e*(1-e)*(1-e)*(fb-fa)+_omega*(sum-e);
  ADRealVectorValue flux = 2*_eps*_lambda*_lambda*_grad_u[_qp];
  if (_anisotropic)
  {
    const Real ct = std::cos(_angle), st = std::sin(_angle), rr = _rho*_rho;
    const ADReal qx = ct*_grad_u[_qp](0)+st*_grad_u[_qp](1);
    const ADReal qy = -st*_grad_u[_qp](0)+ct*_grad_u[_qp](1);
    // Tiny positive regularization defines the zero-gradient derivative.
    const ADReal sa = sqrt((1+rr)*qx*qx+rr*qy*qy+1e-24);
    const ADReal sb = sqrt(rr*qx*qx+(1+rr)*qy*qy+1e-24);
    const ADReal B = (_ga*sa+_gb*sb)/_normalizer;
    const ADReal jx = 2*_eps*_lambda*_lambda*B*(_ga*(1+rr)*qx/sa+_gb*rr*qx/sb)/_normalizer;
    const ADReal jy = 2*_eps*_lambda*_lambda*B*(_ga*rr*qy/sa+_gb*(1+rr)*qy/sb)/_normalizer;
    flux(0) = ct*jx-st*jy; flux(1) = st*jx+ct*jy;
  }
  ADReal source = 0;
  // Attempts in other ordered channels are blocked; pulses do not reset grown grains.
  if (sum-e < .1 && e < .5)
    source = _strength*embryoWeight()*(.5-e);
  const ADReal rate = _kc*base/_tau;
  return _test[_i][_qp]*(((_u[_qp]-_grain_old[_qp])/_dt-source)/rate+de)
       + flux*_grad_test[_i][_qp];
}
