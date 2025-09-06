// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkComponentImplicitBackend_h
#define vtkComponentImplicitBackend_h

/**
 * \class vtkComponentImplicitBackend
 *
 * A backend for the `vtkImplicitArray` framework that presents one
 * component of an input array as a new array with a single component.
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
 *     vtkComponentImplicitBackend<double>>> singleComponentArray;
 * singleComponentArray->SetBackend(
 *   std::make_shared<
 *     vtkComponentImplicitBackend<int>>(baseArray, 1));
 * CHECK(singleComponentArray->GetValue(30) == baseArray->GetValue(30 * 3 + 1));
 * ```
 *
 * @sa
 * vtkImplicitArray
 */

#include "vtkCommonCoreModule.h"

#include "vtkType.h"

#include <memory>

VTK_ABI_NAMESPACE_BEGIN
class vtkDataArray;
class vtkIdList;
template <typename ValueType>
class VTKCOMMONCORE_EXPORT vtkComponentImplicitBackend final
{
public:
  ///@{
  /**
   * Constructor
   * @param source is an array with n components (n > 0).
   * @param component is a component number in [0, n[
   */
  vtkComponentImplicitBackend(vtkDataArray* source, int component);
  ///@}
  ~vtkComponentImplicitBackend();

  /**
   * Return the requested \a component of the \a idx-th tuple.
   */
  ValueType operator()(vtkIdType idx) const;

  /**
   * Returns the smallest integer memory size in KiB needed to store the array.
   * Used to implement GetActualMemorySize on `vtkComponentImplicitBackend`.
   */
  unsigned long getMemorySize() const;

private:
  struct Internals;
  std::unique_ptr<Internals> Internal;
};
VTK_ABI_NAMESPACE_END

#endif // vtkComponentImplicitBackend_h

#if defined(VTK_COMPONENT_BACKEND_INSTANTIATING)

#define VTK_INSTANTIATE_COMPONENT_BACKEND(ValueType)                                               \
  VTK_ABI_NAMESPACE_BEGIN                                                                          \
  template class VTKCOMMONCORE_EXPORT vtkComponentImplicitBackend<ValueType>;                      \
  VTK_ABI_NAMESPACE_END

#elif defined(VTK_USE_EXTERN_TEMPLATE)

#ifndef VTK_COMPONENT_BACKEND_TEMPLATE_EXTERN
#define VTK_COMPONENT_BACKEND_TEMPLATE_EXTERN
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4910) // extern and dllexport incompatible
#endif
VTK_ABI_NAMESPACE_BEGIN
vtkExternTemplateMacro(extern template class VTKCOMMONCORE_EXPORT vtkComponentImplicitBackend);
VTK_ABI_NAMESPACE_END
#ifdef _MSC_VER
#pragma warning(pop)
#endif
#endif // VTK_COMPONENT_IMPLICIT_BACKEND_TEMPLATE_EXTERN

#endif
