#pragma once
#include <cmath>
#include <stdexcept>

/** Common-tangent match of the retained effective wet-crystal branch.
 *  This matches a prescribed liquidus; it does not calibrate attachment rates
 *  or identify the actual C8-BTBT/solvent crystal composition.
 */
namespace CoatingGrowth
{
inline double liquid(double c) { return c*std::log(c)+(1-c)*std::log1p(-c)+1.17*c*(1-c); }
inline double chemical(double c) { return std::log(c)-std::log1p(-c)+1.17*(1-2*c); }
inline double betaOffset(double liquidus)
{
  if (!(liquidus>0 && liquidus<1)) throw std::domain_error("Liquidus must be in (0,1)");
  const double mu=chemical(liquidus),solid=1+mu/5.;
  if (!(solid>liquidus && solid<1))
    throw std::domain_error("Effective quadratic crystal branch cannot match this liquidus; use another thermodynamic model");
  return liquid(liquidus)+mu*(1-liquidus)+mu*mu/10.;
}
}
