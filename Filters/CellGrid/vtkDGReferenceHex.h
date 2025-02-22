// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkDGReferenceHex_h
#define vtkDGReferenceHex_h

#include "vtkDGReferenceCell.h"

VTK_ABI_NAMESPACE_BEGIN

/**\brief Query information about a vertex's parameter space.
 */
class VTKFILTERSCELLGRID_EXPORT vtkDGReferenceHex : public vtkDGReferenceCell
{
public:
  vtkTypeMacro(vtkDGReferenceHex, vtkDGReferenceCell);
  void PrintSelf(ostream& os, vtkIndent indent) override;
  static vtkDGReferenceHex* New();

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

  /// Given a parametric coordinate, find the closest boundary side of the cell.
  ///
  /// If the point is equidistant (in reference coordinates) to multiple boundaries,
  /// subclasses are free to report any of the boundaries.
  Classification ClosestSide(
    const std::vector<double>& input,
    std::vector<double>& closest,
    int& closestSideId,
    int sideOfDimension,
    double* distanceToSide) const override;

protected:
  vtkDGReferenceHex() = default;
  ~vtkDGReferenceHex() override = default;

private:
  vtkDGReferenceHex(const vtkDGReferenceHex&) = delete;
  void operator=(const vtkDGReferenceHex&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkDGReferenceHex_h
