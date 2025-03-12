// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGHGradOperators.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDebugLeaks.h"

// Also include the basis codes as strings we can pass as shader code.
#include "Basis_HGrad_EdgeC1Basis.h"
#include "Basis_HGrad_EdgeC1Gradient.h"
#include "Basis_HGrad_EdgeC2Basis.h"
#include "Basis_HGrad_EdgeC2Gradient.h"
#include "Basis_HGrad_EdgeCnBasis.h"
#include "Basis_HGrad_EdgeCnGradient.h"
#include "Basis_HGrad_HexC1Basis.h"
#include "Basis_HGrad_HexC1Gradient.h"
#include "Basis_HGrad_HexC2Basis.h"
#include "Basis_HGrad_HexC2Gradient.h"
#include "Basis_HGrad_HexI2Basis.h"
#include "Basis_HGrad_HexI2Gradient.h"
#include "Basis_HGrad_HexCnBasis.h"
#include "Basis_HGrad_HexCnGradient.h"
#include "Basis_HGrad_PyrC1Basis.h"
#include "Basis_HGrad_PyrC1Gradient.h"
#include "Basis_HGrad_PyrC2Basis.h"
#include "Basis_HGrad_PyrC2Gradient.h"
#include "Basis_HGrad_PyrF2Basis.h"
#include "Basis_HGrad_PyrF2Gradient.h"
#include "Basis_HGrad_PyrI2Basis.h"
#include "Basis_HGrad_PyrI2Gradient.h"
#include "Basis_HGrad_QuadC1Basis.h"
#include "Basis_HGrad_QuadC1Gradient.h"
#include "Basis_HGrad_QuadC2Basis.h"
#include "Basis_HGrad_QuadC2Gradient.h"
#include "Basis_HGrad_QuadCnBasis.h"
#include "Basis_HGrad_QuadCnGradient.h"
#include "Basis_HGrad_TetC1Basis.h"
#include "Basis_HGrad_TetC1Gradient.h"
#include "Basis_HGrad_TetC2Basis.h"
#include "Basis_HGrad_TetC2Gradient.h"
#include "Basis_HGrad_TetF2Basis.h"
#include "Basis_HGrad_TetF2Gradient.h"
#include "Basis_HGrad_TriC1Basis.h"
#include "Basis_HGrad_TriC1Gradient.h"
#include "Basis_HGrad_TriC2Basis.h"
#include "Basis_HGrad_TriC2Gradient.h"
#include "Basis_HGrad_WdgC1Basis.h"
#include "Basis_HGrad_WdgC1Gradient.h"
#include "Basis_HGrad_WdgC2Basis.h"
#include "Basis_HGrad_WdgC2Gradient.h"
#include "Basis_HGrad_WdgF2Basis.h"
#include "Basis_HGrad_WdgF2Gradient.h"
#include "Basis_HGrad_WdgI2Basis.h"
#include "Basis_HGrad_WdgI2Gradient.h"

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
namespace hgrad
{
VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

// Make a binomial(n, k) function available to basis functions on the CPU.
inline double binomial(int n, int k)
{
  return vtkMath::DoubleBinomial(n, k);
}

// Make an abs(x) function available to basis functions on the CPU.
inline RealT abs(RealT x)
{
  return std::fabs(x);
}

// Make an eps constant available to basis functions on the CPU.
// This is used by pyramid elements to handle degeneracies near its tip.
constexpr double eps = std::numeric_limits<RealT>::epsilon();

void EdgeC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/EdgeC1Basis.h"
}
void EdgeC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/EdgeC1Gradient.h"
}

void EdgeC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/EdgeC2Basis.h"
}
void EdgeC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/EdgeC2Gradient.h"
}

void EdgeCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/EdgeCnBasis.h"
}
void EdgeCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/EdgeCnGradient.h"
}

void HexC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexC1Basis.h"
}
void HexC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexC1Gradient.h"
}

void HexI2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexI2Basis.h"
}
void HexI2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexI2Gradient.h"
}

void HexC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexC2Basis.h"
}
void HexC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/HexC2Gradient.h"
}

void HexCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/HexCnBasis.h"
}
void HexCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/HexCnGradient.h"
}

void PyrC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrC1Basis.h"
}
void PyrC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrC1Gradient.h"
}

void PyrI2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrI2Basis.h"
}
void PyrI2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrI2Gradient.h"
}

void PyrC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrC2Basis.h"
}
void PyrC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrC2Gradient.h"
}

void PyrF2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrF2Basis.h"
}
void PyrF2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/PyrF2Gradient.h"
}

void QuadC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/QuadC1Basis.h"
}
void QuadC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/QuadC1Gradient.h"
}

void QuadC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/QuadC2Basis.h"
}
void QuadC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/QuadC2Gradient.h"
}

void QuadCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/QuadCnBasis.h"
}
void QuadCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/HGrad/QuadCnGradient.h"
}

void TetC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetC1Basis.h"
}
void TetC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetC1Gradient.h"
}

void TetC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetC2Basis.h"
}
void TetC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetC2Gradient.h"
}

void TetF2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetF2Basis.h"
}
void TetF2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TetF2Gradient.h"
}

void TriC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TriC1Basis.h"
}
void TriC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TriC1Gradient.h"
}

void TriC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TriC2Basis.h"
}
void TriC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/TriC2Gradient.h"
}

void WdgC1Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgC1Basis.h"
}
void WdgC1Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgC1Gradient.h"
}

void WdgI2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgI2Basis.h"
}
void WdgI2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgI2Gradient.h"
}

void WdgC2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgC2Basis.h"
}
void WdgC2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgC2Gradient.h"
}

void WdgF2Basis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgF2Basis.h"
}
void WdgF2Gradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisHeader();
#include "Basis/HGrad/WdgF2Gradient.h"
}

bool UnregisterOperators()
{
  bool didUnregister = false;
  auto& opMap = vtkDGCell::GetOperators();
  auto basisIt = opMap.find("Basis"_token);
  if (basisIt != opMap.end())
  {
    didUnregister |= basisIt->second.erase("HGRAD"_token);
  }
  auto gradientIt = opMap.find("BasisGradient"_token);
  if (gradientIt != opMap.end())
  {
    didUnregister |= gradientIt->second.erase("HGRAD"_token);
  }
  return didUnregister;
}

bool RegisterOperators()
{
  auto& opMap = vtkDGCell::GetOperators();
  bool addFinalizer = false;
  if (opMap["Basis"_token].find("HGRAD"_token) == opMap["Basis"_token].end())
  {
    addFinalizer = true;
  }
  auto& basisMap = opMap["Basis"_token]["HGRAD"_token];
  auto& gradMap = opMap["BasisGradient"_token]["HGRAD"_token];

  // clang-format off
  // # Basis functions
  basisMap["C"_token][ 1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create(  2, 1, EdgeC1Basis, Basis_HGrad_EdgeC1Basis);
  basisMap["C"_token][ 2]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create(  3, 1, EdgeC2Basis, Basis_HGrad_EdgeC2Basis);
  basisMap["C"_token][-1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create( -1, 1, EdgeCnBasis, Basis_HGrad_EdgeCnBasis);

  basisMap["C"_token][ 1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create(  8, 1, HexC1Basis,  Basis_HGrad_HexC1Basis);
  basisMap["I"_token][ 2]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( 20, 1, HexI2Basis,  Basis_HGrad_HexI2Basis);
  basisMap["C"_token][ 2]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( 27, 1, HexC2Basis,  Basis_HGrad_HexC2Basis);

  basisMap["C"_token][ 1]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create(  5, 1, PyrC1Basis,  Basis_HGrad_PyrC1Basis);
  basisMap["I"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 13, 1, PyrI2Basis,  Basis_HGrad_PyrI2Basis);
  basisMap["C"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 18, 1, PyrC2Basis,  Basis_HGrad_PyrC2Basis);
  basisMap["F"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 19, 1, PyrF2Basis,  Basis_HGrad_PyrF2Basis);

  basisMap["C"_token][ 1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create(  4, 1, QuadC1Basis, Basis_HGrad_QuadC1Basis);
  basisMap["C"_token][ 2]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create(  9, 1, QuadC2Basis, Basis_HGrad_QuadC2Basis);
  basisMap["C"_token][-1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create( -1, 1, QuadCnBasis, Basis_HGrad_QuadCnBasis);

  basisMap["C"_token][ 1]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create(  4, 1, TetC1Basis,  Basis_HGrad_TetC1Basis);
  basisMap["C"_token][ 2]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( 10, 1, TetC2Basis,  Basis_HGrad_TetC2Basis);
  basisMap["F"_token][ 2]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( 15, 1, TetF2Basis,  Basis_HGrad_TetF2Basis);

  basisMap["C"_token][ 1]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create(  3, 1, TriC1Basis,  Basis_HGrad_TriC1Basis);
  basisMap["C"_token][ 2]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create(  6, 1, TriC2Basis,  Basis_HGrad_TriC2Basis);

  basisMap["C"_token][ 1]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create(  6, 1, WdgC1Basis,  Basis_HGrad_WdgC1Basis);
  basisMap["I"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 15, 1, WdgI2Basis,  Basis_HGrad_WdgI2Basis);
  basisMap["C"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 18, 1, WdgC2Basis,  Basis_HGrad_WdgC2Basis);
  basisMap["F"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 21, 1, WdgF2Basis,  Basis_HGrad_WdgF2Basis);

  // # Gradients of basis functions
  gradMap["C"_token][ 1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create(  2, 1, EdgeC1Gradient, Basis_HGrad_EdgeC1Gradient);
  gradMap["C"_token][ 2]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create(  3, 1, EdgeC2Gradient, Basis_HGrad_EdgeC2Gradient);
  gradMap["C"_token][-1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create( -1, 1, EdgeCnGradient, Basis_HGrad_EdgeCnGradient);

  gradMap["C"_token][ 1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create(  8, 3, HexC1Gradient,  Basis_HGrad_HexC1Gradient);
  gradMap["I"_token][ 2]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( 20, 3, HexI2Gradient,  Basis_HGrad_HexI2Gradient);
  gradMap["C"_token][ 2]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( 27, 3, HexC2Gradient,  Basis_HGrad_HexC2Gradient);
  gradMap["C"_token][-1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( -1, 3, HexCnGradient,  Basis_HGrad_HexCnGradient);

  gradMap["C"_token][ 1]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create(  5, 3, PyrC1Gradient,  Basis_HGrad_PyrC1Gradient);
  gradMap["I"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 13, 3, PyrI2Gradient,  Basis_HGrad_PyrI2Gradient);
  gradMap["C"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 18, 3, PyrC2Gradient,  Basis_HGrad_PyrC2Gradient);
  gradMap["F"_token][ 2]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( 19, 3, PyrF2Gradient,  Basis_HGrad_PyrF2Gradient);

  gradMap["C"_token][ 1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create(  4, 2, QuadC1Gradient, Basis_HGrad_QuadC1Gradient);
  gradMap["C"_token][ 2]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create(  9, 2, QuadC2Gradient, Basis_HGrad_QuadC2Gradient);
  gradMap["C"_token][-1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create( -1, 2, QuadCnGradient, Basis_HGrad_QuadCnGradient);

  gradMap["C"_token][ 1]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create(  4, 3, TetC1Gradient,  Basis_HGrad_TetC1Gradient);
  gradMap["C"_token][ 2]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( 10, 3, TetC2Gradient,  Basis_HGrad_TetC2Gradient);
  gradMap["F"_token][ 2]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( 15, 3, TetF2Gradient,  Basis_HGrad_TetF2Gradient);

  gradMap["C"_token][ 1]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create(  3, 2, TriC1Gradient,  Basis_HGrad_TriC1Gradient);
  gradMap["C"_token][ 2]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create(  6, 2, TriC2Gradient,  Basis_HGrad_TriC2Gradient);

  gradMap["C"_token][ 1]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create(  6, 3, WdgC1Gradient,  Basis_HGrad_WdgC1Gradient);
  gradMap["I"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 15, 3, WdgI2Gradient,  Basis_HGrad_WdgI2Gradient);
  gradMap["C"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 18, 3, WdgC2Gradient,  Basis_HGrad_WdgC2Gradient);
  gradMap["F"_token][ 2]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( 21, 3, WdgF2Gradient,  Basis_HGrad_WdgF2Gradient);

  // clang-format on
  if (addFinalizer)
  {
    vtkDebugLeaks::AddFinalizer([]() { UnregisterOperators(); });
  }
  return true;
}

using LagrangePointMapType = std::map<
  vtkDGCell::Shape,
  std::unordered_map<
    vtkStringToken,
    std::unordered_map<
      int,
      std::vector<std::vector<double>>
    >
  >
>;
static LagrangePointMapType lagrangePointMap;

void fillLagrangePointMap()
{
  // clang-format off
  lagrangePointMap[vtkDGCell::Shape::Edge]["C"_token][1] = {{ -1. }, { +1. }};
  lagrangePointMap[vtkDGCell::Shape::Edge]["C"_token][2] = {{ -1. }, { +1. }, { 0. }};

  lagrangePointMap[vtkDGCell::Shape::Hexahedron]["C"_token][1] = {
    { -1., -1., -1. },
    { +1., -1., -1. },
    { +1., +1., -1. },
    { -1., +1., -1. },
    { -1., -1., +1. },
    { +1., -1., +1. },
    { +1., +1., +1. },
    { -1., +1., +1. }};
  lagrangePointMap[vtkDGCell::Shape::Hexahedron]["C"_token][2] = {
    // corners
    { -1., -1., -1. },
    { +1., -1., -1. },
    { +1., +1., -1. },
    { -1., +1., -1. },
    { -1., -1., +1. },
    { +1., -1., +1. },
    { +1., +1., +1. },
    { -1., +1., +1. },
    // t=-1 edges
    {  0., -1., -1. },
    { +1.,  0., -1. },
    {  0., +1., -1. },
    { -1.,  0., -1. },
    // t=0 edges
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    // t=+1 edges
    {  0., -1., +1. },
    { +1.,  0., +1. },
    {  0., +1., +1. },
    { -1.,  0., +1. },
    // body center
    {  0.,  0.,  0. },
    // faces: -t, +t, -r, +r, -s, +s
    {  0.,  0., -1. },
    {  0.,  0., +1. },
    { -1.,  0.,  0. },
    { +1.,  0.,  0. },
    {  0., -1.,  0. },
    {  0., +1.,  0. }
  };
  lagrangePointMap[vtkDGCell::Shape::Hexahedron]["I"_token][2] = {
    // corners
    { -1., -1., -1. },
    { +1., -1., -1. },
    { +1., +1., -1. },
    { -1., +1., -1. },
    { -1., -1., +1. },
    { +1., -1., +1. },
    { +1., +1., +1. },
    { -1., +1., +1. },
    // t=-1 edges
    {  0., -1., -1. },
    { +1.,  0., -1. },
    {  0., +1., -1. },
    { -1.,  0., -1. },
    // t=0 edges
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    // t=+1 edges
    {  0., -1., +1. },
    { +1.,  0., +1. },
    {  0., +1., +1. },
    { -1.,  0., +1. }
  };

  lagrangePointMap[vtkDGCell::Shape::Pyramid]["C"_token][1] = {
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    {  0.,  0., +1. }
  };
  lagrangePointMap[vtkDGCell::Shape::Pyramid]["I"_token][2] = {
    // corners
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    {  0.,  0., +1. },
    // mid-edge nodes of base
    {  0., -1.,  0. },
    { +1.,  0.,  0. },
    {  0., +1.,  0. },
    { -1.,  0.,  0. },
    // mid-edge nodes of center
    { -.5, -.5,  .5 },
    { +.5, -.5,  .5 },
    { +.5, +.5,  .5 },
    { -.5, +.5,  .5 },
  };
  lagrangePointMap[vtkDGCell::Shape::Pyramid]["C"_token][2] = {
    // corners
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    {  0.,  0., +1. },
    // mid-edge nodes of base
    {  0., +1.,  0. },
    { -1.,  0.,  0. },
    {  0., -1.,  0. },
    { +1.,  0.,  0. },
    // mid-edge nodes of center
    { +0.5, +0.5, 0.5 },
    { -0.5, +0.5, 0.5 },
    { -0.5, -0.5, 0.5 },
    { +0.5, -0.5, 0.5 },
    // mid-face (bottom)
    {  0.,  0.,  0. },
    // mid-face (sides)
    {   0.,  2/3., 1/3. },
    { -2/3.,  0,   1/3. },
    {   0,  -2/3., 1/3. },
    {  2/3.,  0.,  1/3. },
  };
  lagrangePointMap[vtkDGCell::Shape::Pyramid]["F"_token][2] = {
    // corners
    { +1., +1.,  0. },
    { -1., +1.,  0. },
    { -1., -1.,  0. },
    { +1., -1.,  0. },
    {  0.,  0., +1. },
    // mid-edge nodes of base
    {  0., +1.,  0. },
    { -1.,  0.,  0. },
    {  0., -1.,  0. },
    { +1.,  0.,  0. },
    // mid-edge nodes of center
    { +0.5, +0.5, 0.5 },
    { -0.5, +0.5, 0.5 },
    { -0.5, -0.5, 0.5 },
    { +0.5, -0.5, 0.5 },
    // mid-face (bottom)
    {  0.,  0.,  0. },
    // mid-face (sides)
    {   0.,  2/3., 1/3. },
    { -2/3.,  0,   1/3. },
    {   0,  -2/3., 1/3. },
    {  2/3.,  0.,  1/3. },
    // body center
    {   0.,   0.,  0.25 }
  };

  lagrangePointMap[vtkDGCell::Shape::Quadrilateral]["C"_token][1] = {
    { -1., -1. },
    { +1., -1. },
    { +1., +1. },
    { -1., +1. }
  };
  lagrangePointMap[vtkDGCell::Shape::Quadrilateral]["C"_token][2] = {
    // corners
    { -1., -1. },
    { +1., -1. },
    { +1., +1. },
    { -1., +1. },
    // mid-edge
    {  0., -1. },
    { +1.,  0. },
    {  0., +1. },
    { -1.,  0. },
    // body center
    {  0.,  0. }
  };

  lagrangePointMap[vtkDGCell::Shape::Tetrahedron]["C"_token][1] = {
    {  0.,  0.,  0. },
    { +1.,  0.,  0. },
    {  0., +1.,  0. },
    {  0.,  0., +1. } 
  };
  lagrangePointMap[vtkDGCell::Shape::Tetrahedron]["C"_token][2] = {
    // corners
    {  0.,  0.,  0. },
    { +1.,  0.,  0. },
    {  0., +1.,  0. },
    {  0.,  0., +1. },
    // mid-edge
    {  .5,  0.,  0. },
    {  .5,  .5,  0. },
    {  0.,  .5,  0. },
    {  0.,  0.,  .5 },
    {  .5,  0.,  .5 },
    {  0.,  .5,  .5 }
  };
  lagrangePointMap[vtkDGCell::Shape::Tetrahedron]["F"_token][2] = {
    // corners
    {  0.,  0.,  0. },
    { +1.,  0.,  0. },
    {  0., +1.,  0. },
    {  0.,  0., +1. },
    // mid-edge
    {  .5,  0.,  0. },
    {  .5,  .5,  0. },
    {  0.,  .5,  0. },
    {  0.,  0.,  .5 },
    {  .5,  0.,  .5 },
    {  0.,  .5,  .5 },
    // mid-face
    { 1/3., 1/3., 0.   },
    { 1/3., 0.,   1/3. },
    { 1/3., 1/3., 1/3. },
    { 0.,   1/3., 1/3. },
    // mid-body
    { 0.25, 0.25, 0.25 }
  };

  lagrangePointMap[vtkDGCell::Shape::Triangle]["C"_token][1] = {
    { 0., 0. },
    { 1., 0. },
    { 0., 1. }
  };
  lagrangePointMap[vtkDGCell::Shape::Triangle]["C"_token][2] = {
    // corners
    { 0., 0. },
    { 1., 0. },
    { 0., 1. },
    // mid-edge
    { .5, 0. },
    { .5, .5 },
    { 0., .5 }
  };

  lagrangePointMap[vtkDGCell::Shape::Wedge]["C"_token][1] = {
    {  0.,  0., -1. },
    { +1.,  0., -1. },
    {  0., +1., -1. },
    {  0.,  0., +1. },
    { +1.,  0., +1. },
    {  0., +1., +1. }
  };
  lagrangePointMap[vtkDGCell::Shape::Wedge]["I"_token][2] = {
    // corner
    {  0.,   0.,  -1. },
    { +1.,   0.,  -1. },
    {  0.,  +1.,  -1. },
    {  0.,   0.,  +1. },
    { +1.,   0.,  +1. },
    {  0.,  +1.,  +1. },
    // mid-edge, t=-1
    {  .5,   0.,  -1. },
    {  .5,   .5,  -1. },
    {  0.,   .5,  -1. },
    // mid-edge, t=+1
    {  .5,   0.,  +1. },
    {  .5,   .5,  +1. },
    {  0.,   .5,  +1. },
    // mid-edge, t=0
    {  0.,   0.,   0. },
    { +1.,   0.,   0. },
    {  0.,  +1.,   0. },
  };
  lagrangePointMap[vtkDGCell::Shape::Wedge]["C"_token][2] = {
    // corner
    {  0.,   0.,  -1. },
    { +1.,   0.,  -1. },
    {  0.,  +1.,  -1. },
    {  0.,   0.,  +1. },
    { +1.,   0.,  +1. },
    {  0.,  +1.,  +1. },
    // mid-edge, t=-1
    {  .5,   0.,  -1. },
    {  .5,   .5,  -1. },
    {  0.,   .5,  -1. },
    // mid-edge, t=+1
    {  .5,   0.,  +1. },
    {  .5,   .5,  +1. },
    {  0.,   .5,  +1. },
    // mid-edge, t=0
    {  0.,   0.,   0. },
    { +1.,   0.,   0. },
    {  0.,  +1.,   0. },
    // mid-face R/RS/S normal
    {  .5,   0.,   0. },
    {  .5,   .5,   0. },
    {  0.,   .5,   0. }
  };
  lagrangePointMap[vtkDGCell::Shape::Wedge]["F"_token][2] = {
    // corner
    {  0.,   0.,  -1. },
    { +1.,   0.,  -1. },
    {  0.,  +1.,  -1. },
    {  0.,   0.,  +1. },
    { +1.,   0.,  +1. },
    {  0.,  +1.,  +1. },
    // mid-edge, t=-1
    {  .5,   0.,  -1. },
    {  .5,   .5,  -1. },
    {  0.,   .5,  -1. },
    // mid-edge, t=+1
    {  .5,   0.,  +1. },
    {  .5,   .5,  +1. },
    {  0.,   .5,  +1. },
    // mid-edge, t=0
    {  0.,   0.,   0. },
    { +1.,   0.,   0. },
    {  0.,  +1.,   0. },
    // mid-face, T normal
    { 1/3., 1/3., -1. },
    { 1/3., 1/3., +1. },
    // mid-face R/RS/S normal
    {  .5,   0.,   0. },
    {  .5,   .5,   0. },
    {  0.,   .5,   0. },
    // body center
    { 1/3., 1/3.,  0. }
  };
  // clang-format on
}

bool fixedLagrangePoints(
  vtkDGCell::Shape shape,
  vtkStringToken basis,
  int nominalOrder,
  std::vector<std::vector<double>>& points)
{
  if (lagrangePointMap.empty())
  {
    fillLagrangePointMap();
  }
  points.clear();
  if (nominalOrder == 0)
  {
    // Constant cells have a single parametric point (the origin)
    // where the value for the entire cell is specified.
    std::vector<double> onePoint(vtkDGCell::GetShapeDimension(shape), 0.0);
    points.push_back(onePoint);
    return true;
  }

  // The simple cases are handled above. Now deal with non-simple
  // shape+order combinations via table lookup.
  auto shapeIt = lagrangePointMap.find(shape);
  if (shapeIt == lagrangePointMap.end())
  {
    return false;
  }
  auto basisIt = shapeIt->second.find(basis);
  if (basisIt == shapeIt->second.end())
  {
    return false;
  }
  auto orderIt = basisIt->second.find(nominalOrder);
  if (orderIt == basisIt->second.end())
  {
    return false;
  }
  points = orderIt->second;
  return true;
}

VTK_ABI_NAMESPACE_END
} // namespace hgrad
} // namespace basis
} // namespace vtk
