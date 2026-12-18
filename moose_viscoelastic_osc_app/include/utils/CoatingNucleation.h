#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

/** Dimensional classical heterogeneous nucleation law. No fitted C8-BTBT
 *  solution constants are supplied implicitly. Rates refer to substrate area,
 *  with nucleation on a prescribed liquid free surface. The spherical-cap
 *  contact angle is an effective nucleation angle, not a solvent drop angle.
 */
namespace CoatingNucleation
{
constexpr double kb=1.380649e-23, gas=8.31446261815324, pi=3.14159265358979323846;
struct Parameters
{
  double reference_K=298.15, saturation_phi=0, dissolution_J_mol=0;
  double gamma_J_m2=0, gamma_slope=0, molecule_m3=0, angle_deg=90;
  double prefactor_um2_s=0, attachment_J_mol=0, activity_chi=0;
  std::vector<double> table_K,table_phi;
  void validate() const
  {
    for (double v : {reference_K,saturation_phi,dissolution_J_mol,gamma_J_m2,gamma_slope,
                     molecule_m3,angle_deg,prefactor_um2_s,attachment_J_mol,activity_chi})
      if (!std::isfinite(v)) throw std::invalid_argument("CNT parameters must be finite");
    if (!(reference_K>0 && gamma_J_m2>0 && molecule_m3>0 &&
          angle_deg>0 && angle_deg<=180 && prefactor_um2_s>0 &&
          attachment_J_mol>=0))
      throw std::invalid_argument("CNT requires positive dimensional gamma, molecular volume, prefactor and valid T/contact angle");
    if (table_K.empty())
    {
      if (!(saturation_phi>0 && saturation_phi<1))
        throw std::invalid_argument("CNT requires saturation_phi in (0,1) or a measured solubility table");
    }
    else
    {
      if (table_K.size()<2 || table_K.size()!=table_phi.size())
        throw std::invalid_argument("Solubility table needs at least two paired T,phi values");
      for (std::size_t i=0;i<table_K.size();++i)
        if (!(std::isfinite(table_K[i]) && std::isfinite(table_phi[i]) &&
              table_K[i]>0 && table_phi[i]>0 && table_phi[i]<1) ||
            (i && table_K[i]<=table_K[i-1]))
          throw std::invalid_argument("Solubility table must have increasing Kelvin temperatures and phi in (0,1)");
    }
  }
  double saturation(double T) const
  {
    if (!(T>0)) throw std::domain_error("Film temperature must be positive Kelvin");
    double value;
    if (table_K.empty())
      value=saturation_phi*std::exp(-dissolution_J_mol/gas*(1/T-1/reference_K));
    else
    {
      if (T<table_K.front()-1e-8 || T>table_K.back()+1e-8)
        throw std::domain_error("Temperature outside measured solubility table; extrapolation is disabled");
      const auto upper=std::upper_bound(table_K.begin(),table_K.end(),T);
      const std::size_t i=std::min(table_K.size()-2,
        std::size_t(upper-table_K.begin()-(upper!=table_K.begin())));
      const double w=(1/T-1/table_K[i])/(1/table_K[i+1]-1/table_K[i]);
      value=std::exp((1-w)*std::log(table_phi[i])+w*std::log(table_phi[i+1]));
    }
    if (!(value>0 && value<1 && std::isfinite(value)))
      throw std::domain_error("Predicted saturation volume fraction left (0,1); supply a valid solubility model");
    return value;
  }
};
struct State
{
  double saturation_phi=0,S=0,barrier_kT=-1,critical_nm=-1,rate_um2_s=0;
};
struct Context
{
  double saturation_phi=0,chi=0,barrier_factor=0,critical_factor_nm=0,log_prefactor=0;
};
inline Context context(const Parameters & p,double T)
{
  Context ctx;ctx.saturation_phi=p.saturation(T);ctx.chi=p.activity_chi;
  const double gamma=p.gamma_J_m2+p.gamma_slope*(T-p.reference_K);
  if (!(gamma>0 && std::isfinite(gamma))) throw std::domain_error("Crystal-solution interface energy must stay positive");
  const double c=std::cos(p.angle_deg*pi/180), shape=(2+c)*(1-c)*(1-c)/4;
  ctx.critical_factor_nm=2*gamma*p.molecule_m3/(kb*T)*1e9;
  ctx.barrier_factor=16*pi/3*gamma*gamma*gamma*p.molecule_m3*p.molecule_m3*shape/std::pow(kb*T,3);
  ctx.log_prefactor=std::log(p.prefactor_um2_s)-p.attachment_J_mol/gas*(1/T-1/p.reference_K);
  return ctx;
}
inline State evaluate(const Context & ctx,double phi)
{
  if (!(phi>0 && phi<1)) throw std::domain_error("CNT needs phi in (0,1)");
  State s;s.saturation_phi=ctx.saturation_phi;
  if (ctx.chi==0 && phi<=ctx.saturation_phi) {s.S=phi/ctx.saturation_phi;return s;}
  const double logS=std::log(phi/s.saturation_phi)+ctx.chi*
    ((1-phi)*(1-phi)-(1-s.saturation_phi)*(1-s.saturation_phi));
  s.S=std::exp(logS);
  if (logS<=0) return s; // Exactly zero nucleation at or below saturation.
  s.critical_nm=ctx.critical_factor_nm/logS;
  s.barrier_kT=ctx.barrier_factor/(logS*logS);
  const double logJ=ctx.log_prefactor-s.barrier_kT;
  if (logJ>std::log(std::numeric_limits<double>::max()))
    throw std::overflow_error("CNT rate overflow; check units and fitted parameters");
  s.rate_um2_s=std::exp(logJ);
  return s;
}
inline State evaluate(const Parameters & p,double phi,double T) { return evaluate(context(p,T),phi); }
inline double probability(double J,double area_um2,double seconds)
{
  if (J<0 || area_um2<0 || seconds<0) throw std::domain_error("Negative Poisson intensity");
  return -std::expm1(-J*area_um2*seconds);
}
// Cell-owned deterministic streams avoid a draw every integration step.
inline double uniform(std::uint64_t & state)
{
  std::uint64_t z=(state+=UINT64_C(0x9e3779b97f4a7c15));
  z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
  z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
  z^=z>>31;
  return (double(z>>12)+.5)/4503599627370496.; // 52 bits, strictly inside (0,1), including rounding.
}
inline double exponential(std::uint64_t & state) { return -std::log(uniform(state)); }
}
