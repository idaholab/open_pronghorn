//* This file is part of OpenPronghorn.
//* https://github.com/idaholab/open_pronghorn
//* https://mooseframework.inl.gov/open_pronghorn
//*
//* OpenPronghorn is powered by the MOOSE Framework
//* https://mooseframework.inl.gov
//*
//* Licensed under LGPL 2.1, please see LICENSE for details
//* https://www.gnu.org/licenses/lgpl-2.1.html
//*
//* Copyright 2025, Battelle Energy Alliance, LLC
//* ALL RIGHTS RESERVED
//*

#include "NTPLaggedStateMixing.h"

#include "AuxiliarySystem.h"
#include "FEProblemBase.h"
#include "MooseVariableFieldBase.h"
#include "MooseMesh.h"
#include "libmesh/mesh_base.h"
#include "libmesh/numeric_vector.h"
#include "Eigen/Dense"

registerMooseObject("OpenPronghornApp", NTPLaggedStateMixing);

InputParameters
NTPLaggedStateMixing::validParams()
{
  auto params = GeneralUserObject::validParams();
  params.addClassDescription("Apply Anderson mixing to the lagged auxiliary state of a steady "
                             "segregated solve on a fixed mesh.");
  params.addRequiredParam<std::vector<AuxVariableName>>("fields", "Cell-centered auxiliary fields");
  params.addRequiredParam<std::vector<Real>>("scales", "Reference values for the residual norm");
  params.addParam<unsigned int>("start", 0, "Number of solves before starting the history");
  params.addRangeCheckedParam<unsigned int>("depth", 20, "depth>0", "Number of previous iterates");
  params.addRangeCheckedParam<Real>(
      "regularization", 1e-10, "regularization>0", "Relative diagonal shift");
  params.set<ExecFlagEnum>("execute_on") = EXEC_TIMESTEP_END;
  params.set<bool>("force_postaux") = true;
  return params;
}

NTPLaggedStateMixing::NTPLaggedStateMixing(const InputParameters & params)
  : GeneralUserObject(params),
    _start(getParam<unsigned int>("start")),
    _depth(getParam<unsigned int>("depth")),
    _regularization(getParam<Real>("regularization"))
{
  const auto & fields = getParam<std::vector<AuxVariableName>>("fields");
  const auto & scales = getParam<std::vector<Real>>("scales");
  if (fields.empty() || fields.size() != scales.size())
    paramError("scales", "Provide one positive scale for each field.");
  auto & aux = _fe_problem.getAuxiliarySystem();
  for (const auto i : index_range(fields))
  {
    if (!(scales[i] > 0))
      paramError("scales", "Expected positive scales.");
    const auto & var = aux.getVariable(_tid, fields[i]);
    if (var.isNodal())
      paramError("fields", "Expected elemental auxiliary variables.");
    _variables.emplace_back(var.number(), scales[i]);
  }
}

void
NTPLaggedStateMixing::execute()
{
  if (_iteration++ < _start)
    return;

  auto & aux = _fe_problem.getAuxiliarySystem();
  auto & sol = aux.solution();
  std::vector<std::pair<dof_id_type, Real>> dofs;
  std::vector<Real> state;
  for (const auto * elem : _fe_problem.mesh().getMesh().active_local_element_ptr_range())
    for (const auto & [var, scale] : _variables)
      if (elem->n_dofs(aux.number(), var))
      {
        if (elem->n_dofs(aux.number(), var) != 1)
          paramError("fields", "Expected one degree of freedom per cell.");
        auto id = elem->dof_number(aux.number(), var, 0);
        dofs.emplace_back(id, scale);
        state.push_back(sol(id) / scale);
      }

  if (_iteration == _start + 1)
  {
    _last = state;
    return;
  }
  if (_last.size() != state.size())
    mooseError("The lagged state requires a fixed mesh.");
  _states.push_back(state);
  auto & residual = _residuals.emplace_back(state.size());
  for (const auto i : index_range(state))
    residual[i] = state[i] - _last[i];

  // Minimize the norm of the affine combination of the fixed-point residuals.
  // The newest iterate takes the weight left over from all previous iterates.
  if (_states.size() > _depth + 1)
  {
    _states.pop_front();
    _residuals.pop_front();
  }
  const unsigned int n = _states.size() - 1;
  if (n)
  {
    Eigen::MatrixXd gram(n, n);
    Eigen::VectorXd rhs(n);
    for (const auto j : make_range(n))
      for (unsigned int k = j; k <= n; ++k)
      {
        Real dot = 0;
        for (const auto i : index_range(state))
          dot += (_residuals[j][i] - residual[i]) *
                 (k == n ? -residual[i] : _residuals[k][i] - residual[i]);
        gatherSum(dot);
        if (k == n)
          rhs(j) = dot;
        else
          gram(j, k) = gram(k, j) = dot;
      }
    gram.diagonal().array() += _regularization * std::max(gram.trace() / n, 1.e-30);
    const Eigen::VectorXd weights = gram.ldlt().solve(rhs);
    for (const auto i : index_range(state))
    {
      for (const auto j : make_range(n))
        state[i] += weights(j) * (_states[j][i] - _states.back()[i]);
      sol.set(dofs[i].first, dofs[i].second * state[i]);
    }
    sol.close();
    aux.update();
  }
  _last = std::move(state);
}
