// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkDGFixedParameterProducer_h
#define vtkDGFixedParameterProducer_h

#include "vtkFixedParameterProducer.h"

VTK_ABI_NAMESPACE_BEGIN

/**\brief Produce fixed parameters to pass to a vtkDGOperatorEntry functor.
 *
 * This producer handles all types of vtkDGCell for the following function spaces:
 * + Bezier
 * + HGRAD
 *
 * In the future, it may handle HDIV and HCURL function spaces.
 */
class VTKFILTERSCELLGRID_EXPORT vtkDGFixedParameterProducer : public vtkFixedParameterProducer
{
public:
  vtkTypeMacro(vtkDGFixedParameterProducer, vtkFixedParameterProducer);
  void PrintSelf(ostream& os, vtkIndent indent) override;
  static vtkDGFixedParameterProducer* New();

  /// Return an instance of this class customized to \a cell and \a field.
  vtkSmartPointer<vtkCellAttributeCalculator> PrepareForGrid(
    vtkCellMetadata* cell, vtkCellAttribute* field) override;

  /// Produce a shared pointer to a vtkDGOperatorEntry::OrderParameters as needed.
  ///
  /// This will only produce a non-null result if the vtkCellAttribute::CellTypeInfo
  /// has a negative "nominal" order or an array in the "order" role is present.
  std::shared_ptr<vtkDGOperatorEntry::FixedParameters> GetFixedParameters() const override;

protected:
  vtkDGFixedParameterProducer() = default;
  ~vtkDGFixedParameterProducer() override = default;

  std::vector<int> Order;

private:
  vtkDGFixedParameterProducer(const vtkDGFixedParameterProducer&) = delete;
  void operator=(const vtkDGFixedParameterProducer&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkDGFixedParameterProducer_h
