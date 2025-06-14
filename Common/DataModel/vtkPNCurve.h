// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class vtkPNCurve
 * @brief Given 2 points and 2 normal vectors, compute Bézier coefficients
 *        for a cubic curve passing through the points.
 *
 * This class can also interpolate a point in space given a
 * parametric coordinate and Bézier coefficients.
 */

#ifndef vtkPNCurve_h
#define vtkPNCurve_h

#include "vtkCommonDataModelModule.h" // For export macro.
#include "vtkObject.h"
#include "vtkVector.h" // For API passing points/vectors.

#include <array>

VTK_ABI_NAMESPACE_BEGIN

class VTKCOMMONDATAMODEL_EXPORT vtkPNCurve : public vtkObject
{
public:
  static vtkPNCurve* New();
  vtkTypeMacro(vtkPNCurve, vtkObject);
  void PrintSelf(std::ostream& os, vtkIndent) override;

  // clang-format off
  /// Set the Bézier coefficients given a set of 3 points and 3 normals.
  void Initialize(
    const vtkVector3d& p0, const vtkVector3d& p1,
    const vtkVector3d& n0, const vtkVector3d& n1);
  // clang-format on

  /// Return a Bézier coefficient at the corresponding ii index.
  ///
  /// Note that ii ∈ {0, 1, 2, 3} and 0 ≤ ii ≤ 3.
  ///
  /// If Initialize has not been called since construction or the indices
  /// are out of range, a zero-vector will be returned.
  vtkVector3d GetBezierCoefficient(int ii);

  /// Interpolate a point on the triangle given parametric coordinates.
  vtkVector3d Interpolate(double rr);

protected:
  vtkPNCurve();
  ~vtkPNCurve() override = default;

  std::array<vtkVector3d,4> BB;
};

VTK_ABI_NAMESPACE_END
#endif // vtkPNCurve_h
