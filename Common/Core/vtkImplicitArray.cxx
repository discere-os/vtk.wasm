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

std::string arrayName(vtkAbstractArray* array)
{
  std::string aname;
  if (array->GetName())
  {
    aname = array->GetName();
  }
  if (aname.empty())
  {
    aname = "unnamed";
  }
  return aname;
}

std::string componentName(vtkAbstractArray* array, int component)
{
  std::string cname;
  if (array->HasAComponentName())
  {
    auto* compName = array->GetComponentName(component);
    if (compName && compName[0])
    {
      cname = compName;
    }
  }
  if (cname.empty())
  {
    cname = std::to_string(component);
  }
  return cname;
}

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
          this->ArrayView->SetName((arrayName(source) + "_L1Norm").c_str());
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
          this->ArrayView->SetName((arrayName(source) + "_L2Norm").c_str());
        }
          return true;

        case vtkArrayComponents::LInfNorm:
        {
          vtkNew<vtkImplicitArray<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::LInfNorm>>>
            array;

          array->SetBackend(
            std::make_shared<vtkNormImplicitBackend<ArrayT, vtkArrayComponents::LInfNorm>>(source));
          this->ArrayView = array;
          this->ArrayView->SetName((arrayName(source) + "_LInfNorm").c_str());
        }
          return true;

        case vtkArrayComponents::AllComponents:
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
          array->SetName(
            (arrayName(source) + "_" + componentName(source, sourceCompOrNorm)).c_str());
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

vtkSmartPointer<vtkAbstractArray> ComponentOrNormAsArray(vtkAbstractArray* array, int compOrNorm)
{
  vtkSmartPointer<vtkAbstractArray> result;
  if (auto dataArray = vtkDataArray::SafeDownCast(array))
  {
    // We use vtkTemplateMacro here as vtkArrayDispatch would require us to enumerate
    // all possible vtkDataArray subclasses that we wish to handle (that might include
    // other vtkImplicitArrays – which are not easily enumerated).
    ComponentSelector componentSelector;
    switch (dataArray->GetDataType())
    {
      vtkTemplateMacro(componentSelector.Prepare<VTK_TT>(dataArray, compOrNorm));
    }

    result = componentSelector.ArrayView;
  }
  else
  {
    // Variant and string arrays do not provide a norm nor allow an out-of-range component.
    if (compOrNorm < 0 || compOrNorm >= array->GetNumberOfComponents())
    {
      vtkErrorWithObjectMacro(
        array, "Invalid component requested (or a norm on an array that does not support it.");
      return result;
    }

    // If the input has only one component or all components are requested,
    // the output is the input:
    if (array->GetNumberOfComponents() == 1 || compOrNorm == vtkArrayComponents::AllComponents)
    {
      result = array;
    }
    else
    {
      // For variant and string arrays, we must create a new single-component array
      // and perform a copy as vtkImplicitArray does not work for those types yet.
      result = vtkSmartPointer<vtkAbstractArray>::Take(
        vtkAbstractArray::CreateArray(array->GetDataType()));
      std::string aname = arrayName(array);
      std::string cname = componentName(array, compOrNorm);
      result->SetName((aname + "_" + cname).c_str());
      result->SetNumberOfComponents(1);
      result->SetNumberOfTuples(array->GetNumberOfTuples());
      result->CopyComponent(0, array, compOrNorm);
    }
  }
  return result;
}

VTK_ABI_NAMESPACE_END
} // namespace vtk
