// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkReferenceCell_h
#define vtkReferenceCell_h

#include "vtkCellAttributeCalculator.h"
#include "vtkDGOperatorEntry.h" // For API.

#include <memory>

VTK_ABI_NAMESPACE_BEGIN

/**\brief Query information about a reference cell's shape.
 *
 * Not all vtkCellMetadata subclasses implement the concept of a reference
 * cell (i.e., a cell of fixed shape in a reference coordinate system).
 * Be sure to check whether vtkCellGridResponder::AttributeCalculator<vtkReferenceCell>()
 * returns a non-null object.
 *
 * Subclasses need only override one method: the pure virtual version of ClosestSide().
 * All the other methods will call this version if no other overloads are provided.
 */
class VTKFILTERSCELLGRID_EXPORT vtkReferenceCell : public vtkCellAttributeCalculator
{
public:
  vtkTypeMacro(vtkReferenceCell, vtkCellAttributeCalculator);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  /// Enumerate how a parametric coordinate is classified.
  enum Classification
  {
    Inside,    //!< The coordinate is inside the cell.
    Outside,   //!< The coordinate is outside the cell.
    OnBoundary //!< The coordinate is on a cell boundary (to within tolerance).
  };

  /// Determine whether a given parametric coordinate is inside or outside the reference cell.
  ///
  /// Subclasses may override this to provide a more efficient test.
  /// If not overridden, ClosestPoint() will be invoked.
  virtual Classification ClassifyPoint(const std::vector<double>& coord) const;

  /// Find the closest point in the reference cell to the \a input parametric coordinate.
  ///
  /// Note that \a distance is measured in parametric coordinates, not world coordinates.
  /// The closest point in world coordinates is generally different.
  ///
  /// Subclasses may override this to provide a more efficient test.
  /// If not overridden, ClosestSide() will be invoked.
  virtual Classification ClosestPoint(
    const std::vector<double>& input,
    std::vector<double>& closest,
    double* distance) const;
  virtual Classification ClosestPoint(
    const std::vector<double>& input,
    std::vector<double>& closest) const
  {
    return this->ClosestPoint(input, closest, nullptr);
  }

  /// Given an \a input parametric coordinate, find the \a closest point on the
  /// cell boundary; the closest side (\a closestSideId) of that boundary; and
  /// the distance to the closest side (\a distanceToSide).
  ///
  /// If the point is equidistant (in reference coordinates) to multiple boundaries,
  /// subclasses are free to report any of the boundaries.
  ///
  /// Note that \a distanceToSide is measured in parametric coordinates, not
  /// world coordinates.  The closest point in world coordinates is generally
  /// different.
  ///
  /// Also, note that \a distanceToSide provided by ClosestSide is **not**
  /// identical to \a distance provided by ClosestPoint; \a distanceToSide
  /// returns a signed distance that is negative inside the cell while
  /// the \a distance provided by ClosestPoint is 0 when \a input lies
  /// inside the cell.
  virtual Classification ClosestSide(
    const std::vector<double>& input,
    std::vector<double>& closest,
    int& closestSideId,
    int sideOfDimension,
    double* distanceToSide) const = 0;
  virtual Classification ClosestSide(
    const std::vector<double>& input,
    std::vector<double>& closest,
    int& closestSideId,
    int sideOfDimension) const
  {
    return this->ClosestSide(input, closest, closestSideId, sideOfDimension, nullptr);
  }
  virtual Classification ClosestSide(
    const std::vector<double>& input,
    std::vector<double>& closest,
    int& closestSideId) const
  {
    return this->ClosestSide(input, closest, closestSideId, -1, nullptr);
  }

protected:
  vtkReferenceCell() = default;
  ~vtkReferenceCell() override = default;

private:
  vtkReferenceCell(const vtkReferenceCell&) = delete;
  void operator=(const vtkReferenceCell&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkReferenceCell_h
