#pragma once
#include "ElementIntegralPostprocessor.h"

/** Integrate products at quadrature points rather than nodal interpolations. */
class CoatingIntegral : public ElementIntegralPostprocessor
{
public:
  static InputParameters validParams();
  CoatingIntegral(const InputParameters & p);
protected:
  Real computeQpIntegral() override;
  const MooseEnum _quantity;
  const VariableValue & _c;
  const VariableValue & _h;
  const VariableGradient & _gc;
  std::vector<const VariableValue *> _eta;
  std::vector<const VariableGradient *> _ge;
  const std::vector<Real> _angles;
  const bool _aniso;
  const Real _lambda, _tau, _ke, _xi, _xeb, _speed, _h0, _normalizer;
};
