// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkImplicitArray.h"
#include "vtkDataArray.h"
#include "vtkGenericDataArray.h"

#include "vtkArrayDispatch.h"
#include "vtkArrayDispatch.txx"
#include "vtkComponentImplicitBackend.h"
#include "vtkComponentImplicitBackend.txx"
#include "vtkNormImplicitBackend.h"
#include "vtkNormImplicitBackend.txx"

namespace
{

struct ComponentSelector
{
  template <typename ArrayT>
  bool Prepare(vtkDataArray* source, int sourceCompOrNorm) const
  {
    if (source)
    {
      switch (sourceCompOrNorm)
      {
        case vtkArrayComponents::L1Norm:
        {
          if (source->IsIntegral())
          {
            vtkNew<vtkImplicitArray<vtkNormImplicitBackend<double, vtkArrayComponents::L1Norm>>>
              array;

            array->SetBackend(
              std::make_shared<vtkNormImplicitBackend<double, vtkArrayComponents::L1Norm>>(source));
            this->ArrayView = array;
          }
          else
          {
            vtkNew<vtkImplicitArray<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::L1Norm>>>
              array;

            array->SetBackend(
              std::make_shared<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::L1Norm>>(source));

            this->ArrayView = array;
          }
        }
          return true;

        case vtkArrayComponents::L2Norm:
        {
          if (source->IsIntegral())
          {
            vtkNew<vtkImplicitArray<vtkNormImplicitBackend<double, vtkArrayComponents::L2Norm>>>
              array;

            array->SetBackend(
              std::make_shared<vtkNormImplicitBackend<double, vtkArrayComponents::L2Norm>>(source));
            this->ArrayView = array;
          }
          else
          {
            vtkNew<vtkImplicitArray<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::L2Norm>>>
              array;

            array->SetBackend(
              std::make_shared<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::L2Norm>>(source));
            this->ArrayView = array;
          }
        }
          return true;

        case vtkArrayComponents::LInfNorm:
        {
          vtkNew<vtkImplicitArray<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::LInfNorm>>>
            array;

          array->SetBackend(
            std::make_shared<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::LInfNorm>>(source));
          this->ArrayView = array;
        }
          return true;

        case vtkArrayComponents::All:
          this->ArrayView = source;
          return true;

        default:
        {
          if (sourceCompOrNorm < 0 || sourceCompOrNorm >= source->GetNumberOfComponents())
          {
            break;
          }
          vtkNew<vtkImplicitArray<vtkComponentImplicitBackend<ArrayT>>> array;
          array->SetBackend(
            std::make_shared<vtkComponentImplicitBackend<ArrayT>>(source, sourceCompOrNorm));
          this->ArrayView = array;
          return true;
        }
      }
    }
    return false;
  }

  mutable vtkSmartPointer<vtkDataArray> ArrayView;
};

} // anonymous namespace

namespace vtk
{
VTK_ABI_NAMESPACE_BEGIN

vtkSmartPointer<vtkDataArray> ComponentOrNormAsArray(vtkDataArray* array, int compOrNorm)
{
  // We use vtkTemplateMacro here as vtkArrayDispatch would require us to enumerate
  // all possible vtkDataArray subclasses that we wish to handle (that might include
  // other vtkImplicitArrays – which are not easily enumerated).
  ComponentSelector componentSelector;
  switch (array->GetDataType())
  {
    vtkTemplateMacro(componentSelector.Prepare<VTK_TT>(array, compOrNorm));
  }

  return componentSelector.ArrayView;
}

VTK_ABI_NAMESPACE_END
} // namespace vtk
