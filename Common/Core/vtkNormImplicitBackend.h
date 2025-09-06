// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkNormImplicitBackend_h
#define vtkNormImplicitBackend_h

/**
 * \class vtkNormImplicitBackend
 *
 * A backend for the `vtkImplicitArray` framework that presents each
 * tuple of an input array as a new array with a single component whose
 * value is the L₁ or L₂ norm of the tuple.
 *
 * For example, if an input array produced a tuple (-3, 0, 4) then
 * the vtkImplicitArray<vtkNormImplicitBackend<double, L2Norm>> would
 * produce a value of 5 (= sqrt(-3*-3 + 0*0 + 4*4)). Similarly, the L₁
 * norm would produce a value of 7 and the L∞ norm a value of 4.
 *
 * An example of potential usage in a `vtkImplicitArray`:
 * ```
 * vtkNew<vtkDoubleArray> baseArray;
 * baseArray->SetNumberOfComponents(3);
 * baseArray->SetNumberOfTuples(100);
 * auto range = vtk::DataArrayValueRange<3>(baseArray);
 * std::iota(range.begin(), range.end(), 0);
 *
 * vtkNew<
 *   vtkImplicitArray<
 *     vtkNormImplicitBackend<double, vtkArrayComponents::L2Norm>>> normArray;
 * normArray->SetBackend(
 *   std::make_shared<
 *     vtkNormImplicitBackend<double, vtkArrayComponents::L2Norm>>(baseArray));
 * ```
 *
 * @sa
 * vtkImplicitArray
 */

#include "vtkCommonCoreModule.h"

#include "vtkArrayComponents.h" // For enumeration.
#include "vtkType.h"

#include <memory>

VTK_ABI_NAMESPACE_BEGIN
class vtkDataArray;
class vtkIdList;
template <typename ValueType, vtkArrayComponents NormType = vtkArrayComponents::L2Norm>
class VTKCOMMONCORE_EXPORT vtkNormImplicitBackend final
{
public:
  ///@{
  /**
   * Constructor
   * @param source is a data-array with n components (n > 0).
   */
  vtkNormImplicitBackend(vtkDataArray* source);
  ///@}
  ~vtkNormImplicitBackend();

  /**
   * Return the norm of the \a idx-th tuple.
   */
  ValueType operator()(vtkIdType idx) const;

  /**
   * Returns the smallest integer memory size in KiB needed to store the array.
   * Used to implement GetActualMemorySize on `vtkNormImplicitBackend`.
   */
  unsigned long getMemorySize() const;

private:
  struct Internals;
  std::unique_ptr<Internals> Internal;
};
VTK_ABI_NAMESPACE_END

#endif // vtkNormImplicitBackend_h

#if defined(VTK_NORM_BACKEND_INSTANTIATING)

#define VTK_INSTANTIATE_NORM_BACKEND(ValueType)                                                    \
  VTK_ABI_NAMESPACE_BEGIN                                                                          \
  template class VTKCOMMONCORE_EXPORT                                                              \
    vtkNormImplicitBackend<ValueType, vtkArrayComponents::L1Norm>;                                 \
  template class VTKCOMMONCORE_EXPORT                                                              \
    vtkNormImplicitBackend<ValueType, vtkArrayComponents::L2Norm>;                                 \
  template class VTKCOMMONCORE_EXPORT                                                              \
    vtkNormImplicitBackend<ValueType, vtkArrayComponents::LInfNorm>;                               \
  VTK_ABI_NAMESPACE_END

#elif defined(VTK_USE_EXTERN_TEMPLATE)

#ifndef VTK_NORM_BACKEND_TEMPLATE_EXTERN
#define VTK_NORM_BACKEND_TEMPLATE_EXTERN
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4910) // extern and dllexport incompatible
#endif
VTK_ABI_NAMESPACE_BEGIN
vtkExternTemplateMacro(extern template class VTKCOMMONCORE_EXPORT vtkNormImplicitBackend);
VTK_ABI_NAMESPACE_END
#ifdef _MSC_VER
#pragma warning(pop)
#endif
#endif // VTK_NORM_IMPLICIT_BACKEND_TEMPLATE_EXTERN

#endif
