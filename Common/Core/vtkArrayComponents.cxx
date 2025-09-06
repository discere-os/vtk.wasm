// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkArrayComponents.h"

namespace vtk
{

VTK_ABI_NAMESPACE_BEGIN

int arrayComponents(const std::string& enumerantStr)
{
  if (enumerantStr == "vtkArrayComponents::L1Norm" || enumerantStr == "L1Norm" ||
    enumerantStr == "L₁norm" || enumerantStr == "L₁ norm" || enumerantStr == "||·||₁")
  {
    return static_cast<int>(vtkArrayComponents::L1Norm);
  }
  else if (enumerantStr == "vtkArrayComponents::L2Norm" || enumerantStr == "L2Norm" ||
    enumerantStr == "L₂norm" || enumerantStr == "L₂ norm" || enumerantStr == "||·||₂")
  {
    return static_cast<int>(vtkArrayComponents::L2Norm);
  }
  else if (enumerantStr == "vtkArrayComponents::LInfNorm" || enumerantStr == "LInfNorm" ||
    enumerantStr == "L∞norm" || enumerantStr == "L∞ norm" || enumerantStr == "||·||∞")
  {
    return static_cast<int>(vtkArrayComponents::LInfNorm);
  }
  else if (enumerantStr == "vtkArrayComponents::AllComponents" || enumerantStr == "AllComponents" ||
    enumerantStr == "all components")
  {
    return static_cast<int>(vtkArrayComponents::AllComponents);
  }
  else if (enumerantStr == "vtkArrayComponents::Requested" || enumerantStr == "Requested" ||
    enumerantStr == "requested" || enumerantStr == "requested components")
  {
    return static_cast<int>(vtkArrayComponents::Requested);
  }
  // No enumerants match; assume it is an integer.
  return std::stoi(enumerantStr);
}

std::string to_string(vtkArrayComponents enumerant)
{
  switch (enumerant)
  {
    case AllComponents:
      return "all components";
    case Requested:
      return "requested";
    case L1Norm:
      return "L₁ norm";
    case L2Norm:
      return "L₂ norm";
    case LInfNorm:
      return "L∞ norm";
    default:
      break;
  }
  return std::to_string(static_cast<int>(enumerant));
}

VTK_ABI_NAMESPACE_END

} // namespace vtk
