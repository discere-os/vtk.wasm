// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkDGReferenceCell_h
#define vtkDGReferenceCell_h

#include "vtkReferenceCell.h"

VTK_ABI_NAMESPACE_BEGIN

/**\brief Query information about a reference cell's shape.
 *
 * Not all vtkCellMetadata subclasses implement the concept of a reference
 * cell (i.e., a cell of fixed shape in a reference coordinate system).
 * Be sure to check whether vtkCellGridResponder::AttributeCalculator<vtkDGReferenceCell>()
 * returns a non-null object.
 */
class VTKFILTERSCELLGRID_EXPORT vtkDGReferenceCell : public vtkReferenceCell
{
public:
  vtkTypeMacro(vtkDGReferenceCell, vtkReferenceCell);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  vtkSmartPointer<vtkCellAttributeCalculator> PrepareForGrid(
    vtkCellMetadata* cell, vtkCellAttribute* field) override;

  /// Determine whether a given parametric coordinate is inside or outside the reference cell.
  ///
  /// Subclasses may override this to provide a more efficient test.
  /// If not overridden, ClosestPoint() will be invoked.
  Classification ClassifyPoint(const std::vector<double>& coord) const override;

  /// Find the closest point in the reference cell to the \a input parametric coordinate.
  ///
  /// Note that \a distance is measured in parametric coordinates, not world coordinates.
  /// The closest point in world coordinates is generally different.
  ///
  /// Subclasses may override this to provide a more efficient test.
  /// If not overridden, ClosestSide() will be invoked.
  Classification ClosestPoint(
    const std::vector<double>& input,
    std::vector<double>& closest,
    double* distance) const override;
  using vtkReferenceCell::ClosestPoint;

  /// Given a parametric coordinate, find the closest boundary side of the cell.
  ///
  /// If the point is equidistant (in reference coordinates) to multiple boundaries,
  /// subclasses are free to report any of the boundaries.
  // Classification ClosestSide(
  //   const std::vector<double>& input,
  //   std::vector<double>& closest,
  //   int& closestSideId,
  //   int sideOfDimension,
  //   double* distance) const override;

protected:
  vtkDGReferenceCell() = default;
  ~vtkDGReferenceCell() override = default;

private:
  vtkDGReferenceCell(const vtkDGReferenceCell&) = delete;
  void operator=(const vtkDGReferenceCell&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkDGReferenceCell_h
