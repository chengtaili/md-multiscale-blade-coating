#include "CoatingIntegral.h"
#include <cmath>
registerMooseObject("CoatingApp", CoatingIntegral);
InputParameters CoatingIntegral::validParams()
{
  auto p = ElementIntegralPostprocessor::validParams();
  p.addRequiredParam<MooseEnum>("quantity", MooseEnum("mass solvent energy evaporation order area"), "Integral");
  p.addRequiredCoupledVar("concentration", "concentration field"); p.addRequiredCoupledVar("height", "height field");
  p.addRequiredCoupledVar("grains", "grains field");
  p.addParam<std::vector<Real>>("orientations", {0}); p.addParam<bool>("anisotropic", false, "anisotropic parameter");
  p.addParam<Real>("lambda_um", 3.24, "lambda um parameter"); p.addParam<Real>("tau_s", .00607, "tau s parameter");
  p.addParam<Real>("evaporation", .0266, "evaporation parameter"); p.addParam<Real>("xi", .1, "xi parameter");
  p.addParam<Real>("initial_border_um", 32.4, "initial border um parameter"); p.addParam<Real>("speed_um_s", 258.35, "speed um s parameter");
  p.addParam<Real>("initial_height_um", 1.88892, "initial height um parameter");
  p.addParam<Real>("normalizer", 1.2924316725, "normalizer parameter");
  return p;
}
CoatingIntegral::CoatingIntegral(const InputParameters & p)
  : ElementIntegralPostprocessor(p), _quantity(getParam<MooseEnum>("quantity")),
    _c(coupledValue("concentration")), _h(coupledValue("height")), _gc(coupledGradient("concentration")),
    _angles(getParam<std::vector<Real>>("orientations")), _aniso(getParam<bool>("anisotropic")),
    _lambda(getParam<Real>("lambda_um")), _tau(getParam<Real>("tau_s")),
    _ke(getParam<Real>("evaporation")), _xi(getParam<Real>("xi")),
    _xeb(getParam<Real>("initial_border_um")), _speed(getParam<Real>("speed_um_s")),
    _h0(getParam<Real>("initial_height_um")), _normalizer(getParam<Real>("normalizer"))
{
  for (const auto k : make_range(coupledComponents("grains")))
  { _eta.push_back(&coupledValue("grains",k)); _ge.push_back(&coupledGradient("grains",k)); }
}
Real CoatingIntegral::computeQpIntegral()
{
  const Real c = _c[_qp], h = _h[_qp];
  if (_quantity == "mass") return c*h;
  if (_quantity == "solvent") return (1-c)*h;
  Real P=0, sum=0, sum2=0, wells=0, gradients=0, maximum=0;
  for (const auto k : index_range(_eta))
  {
    const Real e = (*_eta[k])[_qp];
    P+=e*e*e*(10-15*e+6*e*e); sum+=e; sum2+=e*e; wells+=e*e*(1-e)*(1-e);
    maximum=std::max(maximum,e);
    const auto & g = (*_ge[k])[_qp];
    if (_aniso)
    {
      const Real angle=_angles[k]*libMesh::pi/180, ct=std::cos(angle), st=std::sin(angle);
      const Real qx=ct*g(0)+st*g(1), qy=-st*g(0)+ct*g(1), rr=.08*.08;
      const Real B=(1.05*std::sqrt((1+rr)*qx*qx+rr*qy*qy)+.95*std::sqrt(rr*qx*qx+(1+rr)*qy*qy))/_normalizer;
      gradients+=.217*_lambda*_lambda*B*B;
    }
    else gradients+=.217*_lambda*_lambda*g.norm_sq();
  }
  if (_quantity == "order") return sum;
  if (_quantity == "area") return maximum>=.8 ? 1 : 0;
  if (c<=0 || c>=1) mooseError("Accepted quadrature concentration outside (0,1)");
  // Defaults are the literature WBM parameters used by the generated inputs.
  const Real fa=c*std::log(c)+(1-c)*std::log(1-c)+1.17*c*(1-c), fb=-1.3+2.5*(c-1)*(c-1);
  const Real f=(1-P)*fa+P*fb+2.92*wells+5*(sum*sum-sum2);
  if (_quantity == "energy") return f+2*.0975*_lambda*_lambda*_gc[_qp].norm_sq()+gradients;
  const Real df=(1-P)*(std::log(c)-std::log(1-c)+1.17*(1-2*c))+P*5*(c-1);
  const Real taper=std::clamp((.995-c)/.025,0.0,1.0);
  const Real htaper=std::clamp((h-.02*_h0)/(.02*_h0),0.0,1.0);
  return _lambda/_tau*_ke/(1+std::exp(_xi*(_q_point[_qp](0)-_xeb-_speed*_t)/_lambda))
       *std::exp(f-c*df)*taper*htaper;
}
