//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#include "PorousFlowPointFluxBySubdomain.h"
#include "PorousFlowPointFluxQuantity.h"
#include "MooseMesh.h"

registerMooseObject("PorousFlowApp", PorousFlowPointFluxBySubdomain);

InputParameters
PorousFlowPointFluxBySubdomain::validParams()
{
  InputParameters params = GeneralReporter::validParams();
  params.addRequiredParam<UserObjectName>(
      "uo", "PorousFlowPointFluxQuantity user object name that holds the required information");
  params.addParam<std::vector<SubdomainName>>(
      "block", "The subdomains to report.  If not given, every subdomain of the mesh is reported");
  params.addClassDescription(
      "Reports the flux recorded by a PorousFlowPointFluxQuantity UserObject summed over the "
      "points of a line sink or Peaceman borehole in each subdomain, eg the flow to or from each "
      "layer a well crosses.  Each sum is a Reporter value named after its subdomain, an "
      "instantaneous rate (eg kg.s^-1) that is positive where fluid leaves the porespace.");
  return params;
}

PorousFlowPointFluxBySubdomain::PorousFlowPointFluxBySubdomain(const InputParameters & parameters)
  : GeneralReporter(parameters), _point_fluxes(getUserObject<PorousFlowPointFluxQuantity>("uo"))
{
  const auto & mesh = _fe_problem.mesh();
  std::set<SubdomainID> ids = mesh.meshSubdomains();
  if (isParamValid("block"))
  {
    const auto & names = getParam<std::vector<SubdomainName>>("block");
    const auto requested = mesh.getSubdomainIDs(names);
    for (const auto i : index_range(requested))
      if (!ids.count(requested[i]))
        paramError("block", "the subdomain ", names[i], " is not in the mesh");
    ids = std::set<SubdomainID>(requested.begin(), requested.end());
  }
  for (const auto id : ids)
  {
    const auto & name = mesh.getSubdomainName(id);
    _subdomain_fluxes[id] = &declareValueByName<Real>(name.empty() ? std::to_string(id) : name,
                                                      REPORTER_MODE_REPLICATED);
  }
}

void
PorousFlowPointFluxBySubdomain::execute()
{
  for (auto & [id, flux] : _subdomain_fluxes)
    *flux = 0.0;

  const auto & fluxes = _point_fluxes.getFluxes();
  const auto & subdomains = _point_fluxes.getSubdomainIDs();
  for (const auto i : index_range(fluxes))
  {
    const auto it = _subdomain_fluxes.find(subdomains[i]);
    if (it != _subdomain_fluxes.end())
      *it->second += fluxes[i];
  }
}
