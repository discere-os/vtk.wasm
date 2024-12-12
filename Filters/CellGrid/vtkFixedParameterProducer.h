// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkFixedParameterProducer_h
#define vtkFixedParameterProducer_h

#include "vtkCellAttributeCalculator.h"
#include "vtkDGOperatorEntry.h" // For API.

#include <memory>

VTK_ABI_NAMESPACE_BEGIN

/**\brief Produce fixed parameters to pass to an operator-entry functor.
 *
 */
class VTKFILTERSCELLGRID_EXPORT vtkFixedParameterProducer : public vtkCellAttributeCalculator
{
public:
  vtkTypeMacro(vtkFixedParameterProducer, vtkCellAttributeCalculator);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  /// @name FixedParameters Fixed Parameters
  ///@{
  /// Subclasses must override this method to produce parameters.
  ///
  /// When vtkCellAttributeCalculator::PrepareForGrid() is invoked,
  /// it should provide enough information to produce parameters for
  /// the specified attribute on the given cell type.
  virtual std::shared_ptr<vtkDGOperatorEntry::FixedParameters> GetFixedParameters() const = 0;
  ///@}

protected:
  vtkFixedParameterProducer() = default;
  ~vtkFixedParameterProducer() override = default;

private:
  vtkFixedParameterProducer(const vtkFixedParameterProducer&) = delete;
  void operator=(const vtkFixedParameterProducer&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkFixedParameterProducer_h
