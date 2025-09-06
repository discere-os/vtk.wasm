// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkArrayComponents_h
#define vtkArrayComponents_h

#include "vtkCommonCoreModule.h" // For export macros
#include "vtkCompiler.h"         // For VTK_ALWAYS_EXPORT

#include <string>

VTK_ABI_NAMESPACE_BEGIN

/**
 * An enumeration for specifying components of a vtkAbstractArray's tuples.
 *
 * Values from this enumeration are passed to methods which expect a component index
 * when you wish to indicate either (1) the entire tuple be considered instead of a
 * single component or (2) a norm or other scalar function computed from the entire
 * tuple be considered as a "virtual" component.
 *
 * Values in this enumeration are accepted by the vtkAlgorithm::SetInputArrayToProcess()
 * and vtkAlgorithm::GetInputArray() methods.
 *
 * The Requested enumerant is used to indicate that the component specified by
 * vtkAlgorithm::SetInputArrayToProcess() should be used rather than overriding
 * it by a component-id passed to vtkAlgorithm::GetInputArray().
 */
enum vtkArrayComponents : int
{
  L1Norm = -1,          // Take the L₁ norm of all components and treat it as a virtual component.
  L2Norm = -2,          // Take the L₂ norm of all components and treat it as a virtual component.
  LInfNorm = -99,       // Take the L∞ norm of all components and treat it as a virtual component.
  AllComponents = -100, // Do not isolate a single component; use the entire tuple value.
  Requested = -101      // Use whatever component(s) a filter was requested to process.
};

VTK_ABI_NAMESPACE_END

namespace vtk
{

VTK_ABI_NAMESPACE_BEGIN

/// Given a string, return an "array component" enumerant.
int VTKCOMMONCORE_EXPORT arrayComponents(const std::string& enumerantStr);

/// Given an enumerant, return a human-presentable string with its value.
///
/// The returned string is encoded as UTF-8 unicode data.
std::string VTKCOMMONCORE_EXPORT to_string(vtkArrayComponents enumerant);

/// A generic template to convert strings to enumerant values.
template <typename T>
T VTK_ALWAYS_EXPORT to_enumerant(const std::string&);

/// A specialization of the generic template above.
template <>
inline vtkArrayComponents to_enumerant<vtkArrayComponents>(const std::string& enumerantStr)
{
  return static_cast<vtkArrayComponents>(arrayComponents(enumerantStr));
}

VTK_ABI_NAMESPACE_END

} // vtk namespace

#endif // vtkArrayComponents_h
// VTK-HeaderTest-Exclude: vtkArrayComponents.h
