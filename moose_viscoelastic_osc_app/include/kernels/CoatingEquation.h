#pragma once
#include "ADKernel.h"
#include <map>

/** Height-averaged WBM equations with a discrete conservative h*phi time term. */
class CoatingEquation : public ADKernel
{
public:
  static InputParameters validParams();
  CoatingEquation(const InputParameters & parameters);

protected:
  ADReal computeQpResidual() override;
  Real embryoWeight() const;
  struct Event { Real t, x, y, r; };
  const MooseEnum _equation;
  const ADVariableValue & _c;
  const ADVariableValue & _h;
  const ADVariableValue & _mu;
  const VariableValue & _c_old;
  const VariableValue & _h_old;
  const VariableValue & _grain_old;
  const ADVariableGradient & _gc;
  const ADVariableGradient & _gm;
  std::vector<const ADVariableValue *> _etas;
  const unsigned int _grain;
  const Real _chi, _a0, _a2, _W, _omega, _kap, _eps, _DB, _NA, _kc;
  const Real _lambda, _tau, _ke, _xi, _xeb, _speed, _h0, _floor;
  const bool _anisotropic;
  const Real _angle, _ga, _gb, _rho, _normalizer;
  const Real _pulse, _strength, _ly, _bin;
  std::map<std::pair<int, int>, std::vector<Event>> _events;
};
