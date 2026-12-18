#include "CoatingApp.h"
#include "ModulesApp.h"
#include "AppFactory.h"
#include "MooseSyntax.h"
registerKnownLabel("CoatingApp");
InputParameters CoatingApp::validParams()
{
  auto p = MooseApp::validParams();
  p.set<bool>("use_legacy_material_output") = false;
  p.set<bool>("use_legacy_initial_residual_evaluation_behavior") = false;
  return p;
}
CoatingApp::CoatingApp(const InputParameters & p) : MooseApp(p)
{
  registerAll(_factory, _action_factory, _syntax);
}
void CoatingApp::registerAll(Factory & f, ActionFactory & a, Syntax & s)
{
  ModulesApp::registerAllObjects<CoatingApp>(f, a, s);
  Registry::registerObjectsTo(f, {"CoatingApp"});
  Registry::registerActionsTo(a, {"CoatingApp"});
}
void CoatingApp::registerApps() { registerApp(CoatingApp); }
extern "C" void CoatingApp__registerAll(Factory & f, ActionFactory & a, Syntax & s)
{ CoatingApp::registerAll(f, a, s); }
extern "C" void CoatingApp__registerApps() { CoatingApp::registerApps(); }
