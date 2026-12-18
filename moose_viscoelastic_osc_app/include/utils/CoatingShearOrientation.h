#pragma once
// Passive, freely rotating precursor axis; NOT rotation of an attached crystal.
// Jeffery drift in 3D plus isotropic rotational Brownian diffusion on S^2.
// Shape, Dr and the mapping from this axis to the crystal a-axis need calibration.
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>

namespace CoatingShearOrientation
{
using V=std::array<double,3>;
using G=std::array<double,9>; // G_ij = partial_j u_i, units s^-1
constexpr double pi=3.14159265358979323846;
inline double dot(const V & a,const V & b)
{return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
inline V cross(const V & a,const V & b)
{return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
inline V unit(V p)
{
  const double n=std::sqrt(dot(p,p));
  if(!(n>0 && std::isfinite(n)))throw std::runtime_error("Invalid precursor orientation");
  for(auto & x:p)x/=n;
  return p;
}
inline std::uint64_t mix(std::uint64_t x)
{x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
 x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
inline double uniform(std::uint64_t & state)
{state=mix(state);return ((state>>11)+.5)*0x1.0p-53;}
inline double normal(std::uint64_t & state)
{return std::sqrt(-2*std::log(uniform(state)))*std::cos(2*pi*uniform(state));}
inline V isotropic(std::uint64_t & state)
{
  const double z=2*uniform(state)-1,a=2*pi*uniform(state),r=std::sqrt(1-z*z);
  return {r*std::cos(a),r*std::sin(a),z};
}
inline V drift(const V & p,const G & g,double beta)
{
  V ep{},wp{};
  for(int i=0;i<3;++i)for(int j=0;j<3;++j)
  {ep[i]+=.5*(g[3*i+j]+g[3*j+i])*p[j];wp[i]+=.5*(g[3*i+j]-g[3*j+i])*p[j];}
  const double pep=dot(p,ep);
  V result{};for(int i=0;i<3;++i)result[i]=wp[i]+beta*(ep[i]-pep*p[i]);
  return result;
}
inline V offset(const V & p,const V & f,double dt)
{return {p[0]+dt*f[0],p[1]+dt*f[1],p[2]+dt*f[2]};}
inline V deterministic(V p,const G & g,double beta,double dt)
{
  const auto a=drift(p,g,beta),b=drift(unit(offset(p,a,dt*.5)),g,beta);
  const auto c=drift(unit(offset(p,b,dt*.5)),g,beta),d=drift(unit(offset(p,c,dt)),g,beta);
  for(int i=0;i<3;++i)p[i]+=dt*(a[i]+2*b[i]+2*c[i]+d[i])/6;
  return unit(p);
}
inline V brownian(V p,double Dr,double dt,std::uint64_t & state)
{
  if(Dr==0)return p;
  const double s=std::sqrt(2*Dr*dt);
  V r{s*normal(state),s*normal(state),s*normal(state)};
  const double angle=std::sqrt(dot(r,r));
  if(angle==0)return p;
  for(auto & x:r)x/=angle;
  const auto v=cross(r,p);const double ca=std::cos(angle),sa=std::sin(angle),rp=dot(r,p);
  for(int i=0;i<3;++i)p[i]=ca*p[i]+sa*v[i]+(1-ca)*rp*r[i];
  return unit(p);
}
inline unsigned long advance(V & p,const G & g,double beta,double Dr,double seconds,
                             double angular_step,std::uint64_t & state,double stepping_rate=0)
{
  if(!(beta>=0 && beta<1 && Dr>=0 && seconds>=0 && angular_step>0))
    throw std::runtime_error("Invalid Jeffery/Brownian parameters");
  double norm=0;for(double x:g)norm+=x*x;norm=std::sqrt(norm);
  const unsigned long n=std::max(1UL,static_cast<unsigned long>(std::ceil(seconds*std::max(norm+Dr,stepping_rate)/angular_step)));
  if(n>10000000)throw std::runtime_error("Orientation substep budget exceeded");
  const double dt=seconds/n;
  for(unsigned long k=0;k<n;++k)
  {
    p=deterministic(p,g,beta,dt*.5);
    p=brownian(p,Dr,dt,state);
    p=deterministic(p,g,beta,dt*.5);
  }
  return n;
}
inline G lubricationGradient(double u,double v,double H,double ux,double uy,
                              double vx,double vy,double hx,double hy,double fraction)
{
  if(!(H>0 && fraction>=0 && fraction<=1))throw std::runtime_error("Invalid liquid layer");
  const double f=1.5*fraction*(2-fraction),df=3*(1-fraction);
  G g{f*ux-fraction*df*u*hx/H,f*uy-fraction*df*u*hy/H,df*u/H,
      f*vx-fraction*df*v*hx/H,f*vy-fraction*df*v*hy/H,df*v/H,0,0,0};
  // Leading thin-film incompressibility; lateral gradients of w are higher order.
  g[8]=-g[0]-g[4];return g;
}
inline double azimuth(const V & p,double offset_deg,std::uint64_t & state)
{
  double a=std::hypot(p[0],p[1])<1e-12?180*uniform(state):std::atan2(p[1],p[0])*180/pi;
  a=std::fmod(a+offset_deg,180.);if(a<0)a+=180.;return a;
}
} // namespace
