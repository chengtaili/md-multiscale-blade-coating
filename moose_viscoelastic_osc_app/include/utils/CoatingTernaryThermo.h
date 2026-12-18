#pragma once
#include <cmath>
#include <algorithm>
#include <stdexcept>

/** Dimensionless FH free energies per solvent reference volume.
 *  Molecular activity is an EXTENSIVE partial derivative, not f_B alone.
 *  eta remains a nonconserved order parameter, never a crystal volume fraction.
 */
namespace CoatingTernaryThermo
{
struct Parameters { double NB=4.0286084,NP=1796.7785,chiBP=1,chiBS=.5,chiPS=.4,KP=10; bool idealC8Reference=false; };
struct State { double f,db,dp; };
inline double xlogx(double x){return x>0?x*std::log(x):0.;}
inline State liquid(double b,double p,const Parameters & a)
{
  const double s=1-b-p;
  if(!(b>0 && p>=0 && s>0))throw std::domain_error("Ternary liquid outside composition simplex");
  const double f=xlogx(b)/a.NB+xlogx(p)/a.NP+xlogx(s)+a.chiBP*b*p+a.chiBS*b*s+a.chiPS*p*s;
  const double db=(std::log(b)+1)/a.NB-(std::log(s)+1)+(a.chiBP-a.chiPS)*p+a.chiBS*(1-2*b-p);
  // This finite endpoint derivative is used only when P=0 and all P-bearing
  // Onsager mobilities are exactly zero; it never introduces polymer mass.
  const double dp=(std::log(std::max(p,1e-300))+1)/a.NP-(std::log(s)+1)+(a.chiBP-a.chiBS)*b+a.chiPS*(1-b-2*p);
  return {f,db,dp};
}
inline double moleculeChemical(double b,double p,const Parameters & a)
{const auto f=liquid(b,p,a);return a.NB*(f.f+(1-b)*f.db-p*f.dp);}
inline double betaOffset(double saturation,const Parameters & a)
{
  const auto l=liquid(saturation,0,a);
  const double solid=1+l.db/5.;
  if(!(solid>saturation && solid<1))throw std::domain_error("No admissible common tangent for effective ordered branch");
  return l.f+l.db*(1-saturation)+l.db*l.db/10.;
}
inline State ordered(double b,double p,double offset,const Parameters & a)
{return {offset+2.5*(b-1)*(b-1)+.5*a.KP*p*p,5*(b-1),a.KP*p};}
inline double logSupersaturation(double b,double p,double saturation,const Parameters & a)
{
  // Ideal reference: ln(b/b_sat) as in the binary CNT fit, plus the PS-induced
  // change of C8 activity at fixed C8 fraction. Exactly the binary value at p=0.
  if(a.idealC8Reference)return std::log(b/saturation)+moleculeChemical(b,p,a)-moleculeChemical(b,0,a);
  return moleculeChemical(b,p,a)-moleculeChemical(saturation,0,a);
}
inline double viscosityRatio(double b,double p,double b0,double p0,double alphaB,double alphaP)
{return std::exp(alphaB*(b-b0)+alphaP*(p-p0));}
}
