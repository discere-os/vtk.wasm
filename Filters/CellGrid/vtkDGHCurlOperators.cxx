// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGHCurlOperators.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDebugLeaks.h"

#include "Basis_HCurl_HexI1Basis.h"
#include "Basis_HCurl_QuadI1Basis.h"
#include "Basis_HCurl_TetI1Basis.h"
#include "Basis_HCurl_TriI1Basis.h"
#include "Basis_HCurl_WdgI1Basis.h"

#include <cmath>
#include <limits>
#include <type_traits>

using FixedParams = vtkDGOperatorEntry::FixedParameters;
using OrderParameters = vtkDGOperatorEntry::OrderParameters;

#define RealT double

#define vtkBasisHeader() \
  double rr = param[0]; \
  double ss = param[1]; \
  double tt = param[2]; \
  (void)rr; \
  (void)ss; \
  (void)tt

#define vtkBasisOrderHeader(fixedParams) \
  vtkBasisHeader(); \
  const auto& order(*static_cast<OrderParameters*>(fixedParams))

// Some kernels (esp. those of arbitrary order) need scratch space.
#define WORKSPACE(type, name, size) \
  static thread_local std::vector<type> name; \
  name.resize(size);

namespace vtk
{
namespace basis
{
namespace hcurl
{
VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

inline RealT abs(RealT x)
{
  return std::fabs(x);
}

// Make an eps constant available to basis functions on the CPU.
constexpr double eps = std::numeric_limits<RealT>::epsilon();

void HexI1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HCurl/HexI1Basis.h"
}

void QuadI1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HCurl/QuadI1Basis.h"
}

void TetI1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HCurl/TetI1Basis.h"
}

void TriI1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HCurl/TriI1Basis.h"
}

void WdgI1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HCurl/WdgI1Basis.h"
}

bool UnregisterOperators()
{
  bool didUnregister = false;
  auto& opMap = vtkDGCell::GetOperators();
  auto basisIt = opMap.find("Basis"_token);
  if (basisIt != opMap.end())
  {
    didUnregister |= basisIt->second.erase("HCURL"_token);
  }
  return didUnregister;
}

bool RegisterOperators()
{
  auto& opMap = vtkDGCell::GetOperators();
  bool addFinalizer = false;
  if (opMap["Basis"_token].find("HCURL"_token) == opMap["Basis"_token].end())
  {
    addFinalizer = true;
  }
  auto& basisMap = opMap["Basis"_token]["HCURL"_token];

  // clang-format off
  // # Basis functions
  basisMap["I"_token][1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create(12, 3,  HexI1Basis, Basis_HCurl_HexI1Basis );
  basisMap["I"_token][1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create( 4, 2, QuadI1Basis, Basis_HCurl_QuadI1Basis);
  basisMap["I"_token][1]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( 6, 3,  TetI1Basis, Basis_HCurl_TetI1Basis );
  basisMap["I"_token][1]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create( 3, 2,  TriI1Basis, Basis_HCurl_TriI1Basis );
  basisMap["I"_token][1]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 9, 3,  WdgI1Basis, Basis_HCurl_WdgI1Basis );

  if (addFinalizer)
  {
    vtkDebugLeaks::AddFinalizer([]() { UnregisterOperators(); });
  }
  return true;
}

VTK_ABI_NAMESPACE_END
} // namespace hcurl
} // namespace basis
} // namespace vtk
