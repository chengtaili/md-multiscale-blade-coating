#pragma once
#include "MooseApp.h"
class CoatingApp : public MooseApp
{
public:
  static InputParameters validParams();
  CoatingApp(const InputParameters & parameters);
  static void registerApps();
  static void registerAll(Factory &, ActionFactory &, Syntax &);
};
