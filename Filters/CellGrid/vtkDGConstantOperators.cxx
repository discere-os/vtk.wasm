// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGConstantOperators.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDebugLeaks.h"

#include "Basis_Constant_CellC0Basis.h"
#include "Basis_Constant_CellC0Gradient.h"

#include <cmath>
#include <limits>
#include <type_traits>

#define RealT double

#define vtkBasisHeader() \
  double rr = param[0]; \
  double ss = param[1]; \
  double tt = param[2]; \
  (void)rr; \
  (void)ss; \
  (void)tt

using FixedParams = vtkDGOperatorEntry::FixedParameters;

namespace vtk
{
namespace basis
{
namespace constant
{
VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

constexpr double eps = std::numeric_limits<RealT>::epsilon();

void CellC0Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/Constant/CellC0Basis.h"
}

void CellC0Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/Constant/CellC0Gradient.h"
}

bool UnregisterOperators()
{
  bool didUnregister = false;
  auto& opMap = vtkDGCell::GetOperators();
  auto basisIt = opMap.find("Basis"_token);
  if (basisIt != opMap.end())
  {
    didUnregister |= basisIt->second.erase("constant"_token);
  }
  auto gradientIt = opMap.find("BasisGradient"_token);
  if (gradientIt != opMap.end())
  {
    didUnregister |= gradientIt->second.erase("constant"_token);
  }
  return didUnregister;
}

bool RegisterOperators()
{
  auto& opMap = vtkDGCell::GetOperators();
  bool addFinalizer = false;
  if (opMap["Basis"_token].find("Bezier"_token) == opMap["Basis"_token].end())
  {
    addFinalizer = true;
  }
  auto& basisMap = opMap["Basis"_token]["constant"_token];
  auto& gradMap = opMap["BasisGradient"_token]["constant"_token];

  // clang-format off
  // # Basis functions
  basisMap["C"_token][0]["vtkDGCell"_token] = vtkDGOperatorEntry::Create( 1, 1, CellC0Basis, Basis_Constant_CellC0Basis);
  // # Gradients of basis functions
  gradMap["C"_token][0]["vtkDGCell"_token] = vtkDGOperatorEntry::Create( 1, 0, CellC0Gradient, Basis_Constant_CellC0Gradient);

  // clang-format on
  if (addFinalizer)
  {
    vtkDebugLeaks::AddFinalizer([]() { UnregisterOperators(); });
  }
  return true;
}

VTK_ABI_NAMESPACE_END
} // namespace constant
} // namespace basis
} // namespace vtk
