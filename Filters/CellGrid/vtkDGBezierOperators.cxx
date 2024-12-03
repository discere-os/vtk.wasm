// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGBezierOperators.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDebugLeaks.h"
#include "vtkMath.h"

// Also include the basis codes as strings we can pass as shader code.
#include "Basis_Bezier_EdgeCnBasis.h"
#include "Basis_Bezier_EdgeCnGradient.h"
#include "Basis_Bezier_HexCnBasis.h"
#include "Basis_Bezier_HexCnGradient.h"
// #include "Basis_Bezier_PyrCnBasis.h"
// #include "Basis_Bezier_PyrCnGradient.h"
#include "Basis_Bezier_QuadCnBasis.h"
#include "Basis_Bezier_QuadCnGradient.h"
// #include "Basis_Bezier_TetCnBasis.h"
// #include "Basis_Bezier_TetCnGradient.h"
// #include "Basis_Bezier_TriCnBasis.h"
// #include "Basis_Bezier_TriCnGradient.h"
// #include "Basis_Bezier_WdgCnBasis.h"
// #include "Basis_Bezier_WdgCnGradient.h"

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
// For GPU compilation, this must be handled differently.
#define WORKSPACE(type, name, size) \
  static thread_local std::vector<type> name; \
  name.resize(size);

namespace vtk
{
namespace basis
{
namespace bezier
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

void EdgeCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/EdgeCnBasis.h"
}
void EdgeCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/EdgeCnGradient.h"
}

void HexCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/HexCnBasis.h"
}
void HexCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/HexCnGradient.h"
}

#if 0
void PyrCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/PyrCnBasis.h"
}
void PyrCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/PyrCnGradient.h"
}
#endif

void QuadCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/QuadCnBasis.h"
}
void QuadCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams* fp)
{
  vtkBasisOrderHeader(fp);
#include "Basis/Bezier/QuadCnGradient.h"
}

#if 0
void TetCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/TetCnBasis.h"
}
void TetCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/TetCnGradient.h"
}

void TriCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/TriCnBasis.h"
}
void TriCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/TriCnGradient.h"
}

void WdgCnBasis(const std::array<double, 3>& param, std::vector<double>& basis, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/WdgCnBasis.h"
}
void WdgCnGradient(const std::array<double, 3>& param, std::vector<double>& basisGradient, FixedParams*)
{
  vtkBasisOrderHeader();
#include "Basis/Bezier/WdgCnGradient.h"
}
#endif // 0

bool UnregisterOperators()
{
  bool didUnregister = false;
  auto& opMap = vtkDGCell::GetOperators();
  auto basisIt = opMap.find("Basis"_token);
  if (basisIt != opMap.end())
  {
    didUnregister |= basisIt->second.erase("Bezier"_token);
  }
  auto gradientIt = opMap.find("BasisGradient"_token);
  if (gradientIt != opMap.end())
  {
    didUnregister |= gradientIt->second.erase("Bezier"_token);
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
  auto& basisMap = opMap["Basis"_token]["Bezier"_token];
  auto& gradMap = opMap["BasisGradient"_token]["Bezier"_token];

  // clang-format off
  // # Basis functions
  basisMap["C"_token][-1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create( -1, 1, EdgeCnBasis, Basis_Bezier_EdgeCnBasis);
  basisMap["C"_token][-1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( -1, 1, HexCnBasis,  Basis_Bezier_HexCnBasis);
  // basisMap["C"_token][-1]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( -1, 1, PyrCnBasis,  Basis_Bezier_PyrCnBasis);
  basisMap["C"_token][-1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create( -1, 1, QuadCnBasis, Basis_Bezier_QuadCnBasis);
  // basisMap["C"_token][-1]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( -1, 1, TetCnBasis,  Basis_Bezier_TetCnBasis);
  // basisMap["C"_token][-1]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create( -1, 1, TriCnBasis,  Basis_Bezier_TriCnBasis);
  // basisMap["C"_token][-1]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( -1, 1, WdgCnBasis,  Basis_Bezier_WdgCnBasis);

  // # Gradients of basis functions
  gradMap["C"_token][-1]["vtkDGEdge"_token] = vtkDGOperatorEntry::Create( -1, 1, EdgeCnGradient, Basis_Bezier_EdgeCnGradient);
  gradMap["C"_token][-1]["vtkDGHex"_token]  = vtkDGOperatorEntry::Create( -1, 3, HexCnGradient,  Basis_Bezier_HexCnGradient);
  // gradMap["C"_token][-1]["vtkDGPyr"_token]  = vtkDGOperatorEntry::Create( -1, 3, PyrCnGradient,  Basis_Bezier_PyrCnGradient);
  gradMap["C"_token][-1]["vtkDGQuad"_token] = vtkDGOperatorEntry::Create( -1, 2, QuadCnGradient, Basis_Bezier_QuadCnGradient);
  // gradMap["C"_token][-1]["vtkDGTet"_token]  = vtkDGOperatorEntry::Create( -1, 3, TetCnGradient,  Basis_Bezier_TetCnGradient);
  // gradMap["C"_token][-1]["vtkDGTri"_token]  = vtkDGOperatorEntry::Create( -1, 2, TriCnGradient,  Basis_Bezier_TriCnGradient);
  // gradMap["C"_token][-1]["vtkDGWdg"_token]  = vtkDGOperatorEntry::Create( -1, 3, WdgCnGradient,  Basis_Bezier_WdgCnGradient);

  // clang-format on
  if (addFinalizer)
  {
    vtkDebugLeaks::AddFinalizer([]() { UnregisterOperators(); });
  }
  return true;
}

VTK_ABI_NAMESPACE_END
} // namespace bezier
} // namespace basis
} // namespace vtk
