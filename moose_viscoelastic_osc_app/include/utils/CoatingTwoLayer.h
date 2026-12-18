#pragma once
#include <cmath>
#include <algorithm>
#include "CoatingTernaryThermo.h"

/** Local-equilibrium two-layer partition of a depth-averaged ternary film.
 *
 *  A column with C8, PS and solvent contents (A,P,S) per area (solver length units)
 *  is split into a substrate-side layer 1 with contents X1 and an air-side layer 2
 *  with X2 = Xt - X1, minimising
 *      F = g(X1) + g(X2) - sum_k (WP P_k - WB A_k) psi_k ,
 *  where g is the extensive Flory-Huggins energy of a layer (same g as
 *  CoatingTernaryThermo::liquid, times its thickness) and psi_k is the layer
 *  average of the surface field Vhat(z)=exp(-z/l)-exp(-(H-z)/l) used by the
 *  ternary Z model (WP>0 attracts PS to the substrate, WB>0 C8 to the air side).
 *  Both layers start with the same composition; stratification is an outcome.
 *  Mass is conserved exactly by construction. With no PS the partition is skipped
 *  and both layers equal the column composition, which reproduces the one-layer model.
 *  Crystals live in the air-side layer and exclude PS from it: with interpolated order P
 *  the layer-2 energy is g_liq + P h KP p^2/2 (the PS term of the ordered branch of
 *  CoatingTernaryThermo), so a growing crystal drives PS down instead of only sideways.
 *  The C8 part of the ordered branch is not used here; it would empty the air-side layer
 *  of solvent and is kept in the crystal growth and lateral potentials instead.
 */
namespace CoatingTwoLayer
{
struct Wall { double WP=0,WB=0,ell=1; };
struct Result { double h1,b1,p1,h2,b2,p2,psi2,residual; int iterations; bool converged; };

inline double surfaceIntegral(double H,double h1,double l)
{ return l*((1-std::exp(-h1/l))-(std::exp(-(H-h1)/l)-std::exp(-H/l))); }
inline double surfaceField(double H,double z,double l)
{ return std::exp(-z/l)-std::exp(-(H-z)/l); }

// Extensive energy and chemical potentials mu_i = dg/dX_i, i = C8, PS, solvent.
inline double energy(const double X[3],const CoatingTernaryThermo::Parameters & T)
{
  const double H=X[0]+X[1]+X[2];
  return X[0]/T.NB*std::log(X[0]/H)+X[1]/T.NP*std::log(X[1]/H)+X[2]*std::log(X[2]/H)
        +(T.chiBP*X[0]*X[1]+T.chiBS*X[0]*X[2]+T.chiPS*X[1]*X[2])/H;
}
inline void potentials(const double X[3],const CoatingTernaryThermo::Parameters & T,double mu[3],double hess[3][3])
{
  const double H=X[0]+X[1]+X[2],x[3]={X[0]/H,X[1]/H,X[2]/H},N[3]={T.NB,T.NP,1.};
  const double C[3][3]={{0,T.chiBP,T.chiBS},{T.chiBP,0,T.chiPS},{T.chiBS,T.chiPS,0}};
  double nbar=0,c[3]={0,0,0},e=0;
  for(int i=0;i<3;++i){nbar+=x[i]/N[i];for(int j=0;j<3;++j)c[i]+=C[i][j]*x[j];}
  for(int i=0;i<3;++i)e+=.5*x[i]*c[i];
  for(int i=0;i<3;++i)
  {
    mu[i]=(std::log(x[i])+1)/N[i]-nbar+c[i]-e;
    for(int j=0;j<3;++j)
      hess[i][j]=((i==j?1/(N[i]*x[i]):0.)-(1/N[i]+1/N[j])+nbar+C[i][j]-c[i]-c[j]+2*e)/H;
  }
}

// Extensive ordered-branch energy h*phi(b,p) of a layer, its potentials and Hessian.
inline double orderedEnergy(const double X[3],double offset,double KP)
{ const double h=X[0]+X[1]+X[2],b=X[0]/h,p=X[1]/h;return h*(offset+2.5*(b-1)*(b-1)+.5*KP*p*p); }
inline void orderedPotentials(const double X[3],double offset,double KP,double mu[3],double hess[3][3])
{
  const double h=X[0]+X[1]+X[2],b=X[0]/h,p=X[1]/h;
  const double phi=offset+2.5*(b-1)*(b-1)+.5*KP*p*p,pb=5*(b-1),pp=KP*p;
  const double u[3]={1-b,-b,-b},v[3]={-p,1-p,-p};
  for(int i=0;i<3;++i){mu[i]=phi+pb*u[i]+pp*v[i];for(int j=0;j<3;++j)hess[i][j]=(5*u[i]*u[j]+KP*v[i]*v[j])/h;}
}

// Extensive PS exclusion energy h KP p^2/2 of a crystal-bearing layer.
inline double exclusionEnergy(const double X[3],double KP)
{ const double h=X[0]+X[1]+X[2],p=X[1]/h;return .5*KP*h*p*p; }
inline void exclusionPotentials(const double X[3],double KP,double mu[3],double hess[3][3])
{
  const double h=X[0]+X[1]+X[2],p=X[1]/h,v[3]={-p,1-p,-p};
  for(int i=0;i<3;++i){mu[i]=.5*KP*p*p+KP*p*v[i];for(int j=0;j<3;++j)hess[i][j]=KP*v[i]*v[j]/h;}
}

struct Column
{
  double Xt[3],H;const CoatingTernaryThermo::Parameters & T;const Wall & W;double order=0,offset=0;
  // Objective and gradient at bottom contents X1 (all strictly inside (0,Xt)).
  double eval(const double X1[3],double grad[3],double hess[3][3]) const
  {
    const double X2[3]={Xt[0]-X1[0],Xt[1]-X1[1],Xt[2]-X1[2]};
    const double h1=X1[0]+X1[1]+X1[2],h2=H-h1;
    double m1[3],m2[3],H1[3][3],H2[3][3];
    potentials(X1,T,m1,H1);potentials(X2,T,m2,H2);
    double e2=energy(X2,T);
    if(order>0)
    {
      double mo[3],Ho[3][3];exclusionPotentials(X2,T.KP,mo,Ho);
      for(int i=0;i<3;++i){m2[i]+=order*mo[i];for(int j=0;j<3;++j)H2[i][j]+=order*Ho[i][j];}
      e2+=order*exclusionEnergy(X2,T.KP);
    }
    const double l=W.ell,E1=std::exp(-h1/l),E2=std::exp(-h2/l);
    const double I1=surfaceIntegral(H,h1,l),V=E1-E2,dV=-(E1+E2)/l;
    const double psi1=I1/h1,psi2=-I1/h2,dpsi1=(V-psi1)/h1,dpsi2=(-V+psi2)/h2;
    const double ddpsi1=(dV-2*dpsi1)/h1,ddpsi2=(-dV+2*dpsi2)/h2;
    const double c1=W.WP*X1[1]-W.WB*X1[0],c2=W.WP*X2[1]-W.WB*X2[0];
    // wall gradient G_j = a_j (psi1-psi2) - (c1 psi1' + c2 psi2'), a = (WB,-WP,0)
    const double a[3]={W.WB,-W.WP,0.},common=-(c1*dpsi1+c2*dpsi2),curv=-(c1*ddpsi1+c2*ddpsi2);
    for(int j=0;j<3;++j)
    {
      grad[j]=m1[j]-m2[j]+a[j]*(psi1-psi2)+common;
      for(int k=0;k<3;++k)hess[j][k]=H1[j][k]+H2[j][k]+(a[j]+a[k])*(dpsi1-dpsi2)+curv;
    }
    return energy(X1,T)+e2-c1*psi1-c2*psi2;
  }
};

inline bool solve3(double A[3][3],const double r[3],double x[3])
{
  const double det=A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
                  +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]);
  if(!(std::abs(det)>1e-300) || !std::isfinite(det))return false;
  for(int c=0;c<3;++c)
  {
    double M[3][3];for(int i=0;i<3;++i)for(int j=0;j<3;++j)M[i][j]=j==c?r[i]:A[i][j];
    x[c]=(M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
         +M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))/det;
  }
  return true;
}

inline Result partitionFrom(double A,double P,double H,double u,double b1,double p1,
                            const CoatingTernaryThermo::Parameters & T,const Wall & W,double tol,int maxit,double * energyOut,
                            double order=0,double offset=0)
{
  Result r;if(energyOut)*energyOut=0;
  // No polymer (or a PS fraction below 1e-12, e.g. traces leaving a crystal cell):
  // the layers are the column itself, exactly the one-layer limit.
  if(!(P>1e-12*H))
  { r.h1=u*H;r.h2=H-r.h1;r.b1=r.b2=A/H;r.p1=r.p2=P/H;r.psi2=0;r.residual=0;r.iterations=0;r.converged=true;return r; }
  Column col{{A,P,H-A-P},H,T,W,std::clamp(order,0.,1.),offset};
  // Every layer keeps at least 1e-6 of each column content, so 1-b-p of a solvent-poor
  // crystal layer stays far above round-off; an optimum below it is an active bound.
  const double floor=1e-6;
  auto inside=[&](const double X[3]){for(int j=0;j<3;++j)if(!(X[j]>=floor*col.Xt[j] && X[j]<=(1-floor)*col.Xt[j]))return false;return true;};
  u=std::clamp(std::isfinite(u)?u:.5,1e-3,1-1e-3);
  double X[3]={u*H*b1,u*H*p1,u*H*(1-b1-p1)};
  if(!(b1>0 && p1>0 && b1+p1<1) || !inside(X)){X[0]=.5*col.Xt[0];X[1]=.5*col.Xt[1];X[2]=.5*col.Xt[2];}
  double g[3],Hs[3][3],F=col.eval(X,g,Hs),lambda=1e-6,res=0;int it=0;
  bool active[3]={false,false,false};
  auto kkt=[&](){double m=0;for(int j=0;j<3;++j){
      const bool low=X[j]<=floor*col.Xt[j]*(1+1e-6) && g[j]>0,high=X[j]>=(1-floor*(1+1e-6))*col.Xt[j] && g[j]<0;
      active[j]=low||high;if(!active[j])m=std::max(m,std::abs(g[j]));}return m;};
  for(;it<maxit;++it)
  {
    res=kkt();if(res<tol)break;
    bool accepted=false;
    for(int tries=0;tries<30 && !accepted;++tries)
    {
      // Projected Newton: a content sitting on its bound whose Newton component points
      // outward is held fixed and the remaining components are re-solved.
      bool fixed[3]={active[0],active[1],active[2]},solved=false;double d[3];
      for(int pass=0;pass<3;++pass)
      {
        double M[3][3],rhs[3]={-g[0],-g[1],-g[2]};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)M[i][j]=Hs[i][j]+(i==j?lambda*(std::abs(Hs[i][i])+1e-12):0.);
        for(int i=0;i<3;++i)if(fixed[i]){for(int j=0;j<3;++j)M[i][j]=M[j][i]=0;M[i][i]=1;rhs[i]=0;}
        if(!(solved=solve3(M,rhs,d)))break;
        bool changed=false;
        for(int j=0;j<3;++j)if(!fixed[j])
        {
          const bool atLow=X[j]<=floor*col.Xt[j]*(1+1e-6),atHigh=X[j]>=(1-floor*(1+1e-6))*col.Xt[j];
          if((atLow && d[j]<0) || (atHigh && d[j]>0)){fixed[j]=true;changed=true;}
        }
        if(!changed)break;
      }
      if(!solved){lambda*=10;continue;}
      for(int j=0;j<3;++j)if(fixed[j])d[j]=0;
      double step=1;  // fraction to the boundary keeps every content strictly positive
      for(int j=0;j<3;++j)
      {
        // a content may land exactly on its floor so the active set can be reached
        if(d[j]<0)step=std::min(step,std::max(.9*(X[j]-floor*col.Xt[j])/(-d[j]),X[j]-floor*col.Xt[j]<1e-3*col.Xt[j]?(X[j]-floor*col.Xt[j])/(-d[j]):0.));
        if(d[j]>0){const double gap=(1-floor)*col.Xt[j]-X[j];step=std::min(step,std::max(.9*gap/d[j],gap<1e-3*col.Xt[j]?gap/d[j]:0.));}
      }
      double Y[3]={X[0]+step*d[0],X[1]+step*d[1],X[2]+step*d[2]},gy[3],Hy[3][3];
      for(int j=0;j<3;++j)Y[j]=std::clamp(Y[j],floor*col.Xt[j],(1-floor)*col.Xt[j]);
      if(!inside(Y)){lambda*=10;continue;}
      const double Fy=col.eval(Y,gy,Hy);
      // Below the round-off of F (sum of O(1) terms) accept steps that reduce the gradient.
      double gmax=0,gnew=0;for(int j=0;j<3;++j)if(!active[j]){gmax=std::max(gmax,std::abs(g[j]));gnew=std::max(gnew,std::abs(gy[j]));}
      const double noise=1e-13*(std::abs(F)+std::abs(col.Xt[0])+std::abs(col.Xt[2]));
      if(std::isfinite(Fy) && (Fy<F-noise || (Fy<=F+noise && gnew<gmax)))
      {for(int j=0;j<3;++j){X[j]=Y[j];g[j]=gy[j];for(int k=0;k<3;++k)Hs[j][k]=Hy[j][k];}F=Fy;lambda=std::max(1e-9,lambda/10);accepted=true;}
      else lambda*=10;
    }
    if(!accepted)break;
  }
  res=kkt();
  // Layer-2 contents are formed explicitly so both compositions lie inside the simplex
  // even when one layer holds nearly the whole column.
  const double X2[3]={A-X[0],P-X[1],col.Xt[2]-X[2]};
  const double h1=X[0]+X[1]+X[2],h2=X2[0]+X2[1]+X2[2];
  r.h1=h1;r.h2=h2;r.b1=X[0]/h1;r.p1=X[1]/h1;r.b2=X2[0]/h2;r.p2=X2[1]/h2;
  r.psi2=-surfaceIntegral(H,h1,W.ell)/h2;r.residual=res;r.iterations=it;r.converged=res<tol;
  if(energyOut)*energyOut=F;
  return r;
}

/** Partition column totals (A,P,H) using the previous split (u=h1/H,b1,p1) as a warm start.
 *  If the warm start does not converge, an equal split and a PS-at-substrate split are tried
 *  and the converged result with the lowest energy is kept (else the lowest residual). */
inline Result partition(double A,double P,double H,double u,double b1,double p1,
                        const CoatingTernaryThermo::Parameters & T,const Wall & W,double tol=1e-6,int maxit=100,
                        double order=0,double offset=0)
{
  double F0;Result best=partitionFrom(A,P,H,u,b1,p1,T,W,tol,maxit,&F0,order,offset);
  if(best.converged || !(P>1e-12*H))return best;
  const double S=H-A-P,starts[2][3]={{.5,.5,.5},{.5,1-1e-6,.5}};
  for(const auto & f:starts)
  {
    const double h1=f[0]*A+f[1]*P+f[2]*S;double F;
    const Result r=partitionFrom(A,P,H,h1/H,f[0]*A/h1,f[1]*P/h1,T,W,tol,maxit,&F,order,offset);
    if((r.converged && (!best.converged || F<F0)) || (!best.converged && !r.converged && r.residual<best.residual)){best=r;F0=F;}
  }
  return best;
}
}
