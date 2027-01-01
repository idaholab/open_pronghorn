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

#include "gtest/gtest.h"
#include "TurbulenceMethods.h"
#include "MooseFunctor.h"
#include "libmesh/elem.h"
#include "libmesh/node.h"

TEST(TurbulenceMethods, axisymmetricStrain)
{
  // A uniform velocity has only circumferential strain in RZ.
  using libMesh::Node;
  Node nodes[] = {Node(1, 3), Node(3, 3), Node(3, 5), Node(1, 5)};
  auto elem = libMesh::Elem::build(libMesh::QUAD4);
  for (const auto i : elem->node_index_range())
  {
    nodes[i].set_id(i);
    elem->set_node(i, &nodes[i]);
  }

  Moose::ConstantFunctor<Real> u_value(6), v_value(8);
  const Moose::Functor<Real> u(u_value), v(v_value);
  const Moose::ElemArg arg{elem.get(), false};
  const auto state = Moose::currentState();
  const auto cartesian = NS::computeStrainRotationInvariants(u, &v, nullptr, arg, state);
  EXPECT_EQ(cartesian.S2, 0);
  EXPECT_EQ(cartesian.div_u, 0);

  for (const unsigned int radial : {0, 1})
  {
    const auto inv = NS::computeStrainRotationInvariants(u, &v, nullptr, arg, state, radial);
    const Real strain = radial == 0 ? 3 : 2;
    EXPECT_EQ(inv.div_u, strain);
    EXPECT_EQ(inv.S2, 2 * strain * strain);
    EXPECT_EQ(inv.W2, 0);
  }
}
