//* This file is part of the MOOSE framework
//* https://mooseframework.inl.gov
//*
//* All rights reserved, see COPYRIGHT for full restrictions
//* https://github.com/idaholab/moose/blob/master/COPYRIGHT
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html

#pragma once

#include "GeneralReporter.h"

class PorousFlowPointFluxQuantity;

/**
 * Reports the flux recorded by a PorousFlowPointFluxQuantity summed over the points of a line sink
 * in each subdomain, eg the flow from each layer a well crosses: one Reporter value per subdomain
 */
class PorousFlowPointFluxBySubdomain : public GeneralReporter
{
public:
  static InputParameters validParams();

  PorousFlowPointFluxBySubdomain(const InputParameters & parameters);

  virtual void initialize() override {}
  virtual void execute() override;
  virtual void finalize() override {}

protected:
  /// The PorousFlowPointFluxQuantity userobject
  const PorousFlowPointFluxQuantity & _point_fluxes;

  /// The flux summed over the points in each subdomain, as Reporter values
  std::map<SubdomainID, Real *> _subdomain_fluxes;
};
