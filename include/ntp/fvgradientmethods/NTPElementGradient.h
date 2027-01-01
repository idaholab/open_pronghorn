//* This file is part of OpenPronghorn.
//* https://github.com/idaholab/open_pronghorn
//* https://mooseframework.inl.gov/open_pronghorn
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
//*
//* Copyright 2025, Battelle Energy Alliance, LLC
//* ALL RIGHTS RESERVED
//*

#pragma once

#include "FVGreenGaussGradient.h"

#include <set>
#include <unordered_map>

class RhieChowMassFlux;

/**
 * Green-Gauss pressure gradient at the interface of a free channel and a porous bed.
 * The two half cells have the same normal flux, so their conductances determine the
 * pressure at the face.
 */
class NTPElementGradient : public FVGreenGaussGradient
{
public:
  static InputParameters validParams();

  NTPElementGradient(const InputParameters & params);

  void resolveGradientMethodDependencies(FEProblemBase & problem) override;

  /// Restrict the face weights to the pressure variable of this flow system.
  void linkFlowSystem(const RhieChowMassFlux & rc);

  /// Update the pressure interpolation with the mobilities from the momentum predictor.
  void setFaceWeight(const FaceInfo & fi,
                     Real elem_mobility,
                     Real neighbor_mobility,
                     Real predictor_jump);

  /// Discard weights when the flow mesh changes.
  void clearWeights() { _weights.clear(); }

protected:
  InternalFaceValues internalFaceValues(const FaceInfo & fi,
                                        const ElemInfo & elem_info,
                                        const ElemInfo & neighbor_info,
                                        const MooseLinearVariableFV<Real> & variable,
                                        Real elem_value,
                                        Real neighbor_value) const override;

  const RhieChowMassFlux * _rc = nullptr;

  /// Free channels with one-sided velocity gradients at the frit interfaces.
  std::set<SubdomainID> _channel_blocks;

  struct FacePressure
  {
    Real elem_weight;
    Real offset;
  };
  std::unordered_map<dof_id_type, FacePressure> _weights;
};
