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

#pragma once

#include "GeneralUserObject.h"
#include <deque>

/// Anderson mixing of the lagged, cell-centered state after a segregated solve.
class NTPLaggedStateMixing : public GeneralUserObject
{
public:
  static InputParameters validParams();
  NTPLaggedStateMixing(const InputParameters & parameters);

  void initialize() override {}
  void execute() override;
  void finalize() override {}

protected:
  const unsigned int _start;
  const unsigned int _depth;
  const Real _regularization;
  unsigned int _iteration = 0;
  std::vector<std::pair<unsigned int, Real>> _variables;
  std::vector<Real> _last;
  std::deque<std::vector<Real>> _states;
  std::deque<std::vector<Real>> _residuals;
};
