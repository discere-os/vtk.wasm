// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class vtkCountingImplicitBackend
 * @brief A backend for the `vtkImplicitArray` to get counting values efficiently.
 *
 * A backend for the `vtkImplicitArray` to get counting values efficiently.
 *
 * @sa
 * vtkImplicitArray vtkCountingArray
 */

#ifndef vtkCountingImplicitBackend_h
#define vtkCountingImplicitBackend_h

#include "vtkCommonCoreModule.h" // For export macro
#include "vtkDataArrayRange.h"   // For vtkDataArrayRange

VTK_ABI_NAMESPACE_BEGIN
//------------------------------------------------------------------------------
template <typename ValueType>
struct VTKCOMMONCORE_EXPORT vtkCountingImplicitBackend final
{
public:
  vtkCountingImplicitBackend(ValueType start, ValueType step)
    : Start(start)
    , Step(step)
  {
  }

  /**
   * The main call method for the backend
   *
   * \return the counting value
   */
  ValueType operator()(vtkIdType index) const
  {
    return this->Start + static_cast<ValueType>(index) * this->Step;
  }

  /**
   * The starting value stored in the backend
   */
  const ValueType Start;
  /**
   * The step value stored in the backend
   */
  const ValueType Step;
};
VTK_ABI_NAMESPACE_END

#endif // vtkCountingImplicitBackend_h

#if defined(VTK_COUNTING_BACKEND_INSTANTIATING)

#define VTK_INSTANTIATE_COUNTING_BACKEND(ValueType)                                                \
  VTK_ABI_NAMESPACE_BEGIN                                                                          \
  template struct VTKCOMMONCORE_EXPORT vtkCountingImplicitBackend<ValueType>;                      \
  VTK_ABI_NAMESPACE_END

#elif defined(VTK_USE_EXTERN_TEMPLATE)

#ifndef VTK_COUNTING_BACKEND_TEMPLATE_EXTERN
#define VTK_COUNTING_BACKEND_TEMPLATE_EXTERN
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4910) // extern and dllexport incompatible
#endif
VTK_ABI_NAMESPACE_BEGIN
vtkExternTemplateMacro(extern template struct VTKCOMMONCORE_EXPORT vtkCountingImplicitBackend);
VTK_ABI_NAMESPACE_END
#ifdef _MSC_VER
#pragma warning(pop)
#endif
#endif // VTK_COUNTING_IMPLICIT_BACKEND_TEMPLATE_EXTERN

#endif
