// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class vtkPNTriangle
 * @brief Given 3 points and 3 normal vectors, compute Bézier coefficients
 *        for a triangular cubic patch passing through the points.
 *
 * This class can also interpolate a point in space given an (r,s)-tuple
 * of parametric coordinates and Bézier coefficients.
 */

#ifndef vtkPNTriangle_h
#define vtkPNTriangle_h

#include "vtkCommonDataModelModule.h" // For export macro.
#include "vtkObject.h"
#include "vtkVector.h" // For API passing points/vectors.

#include <array>

VTK_ABI_NAMESPACE_BEGIN

class VTKCOMMONDATAMODEL_EXPORT vtkPNTriangle : public vtkObject
{
public:
  static vtkPNTriangle* New();
  vtkTypeMacro(vtkPNTriangle, vtkObject);
  void PrintSelf(std::ostream& os, vtkIndent) override;

  /// Set the Bézier coefficients given a set of 3 points and 3 normals.
  void Initialize(
    const vtkVector3d& p0, const vtkVector3d& p1, const vtkVector3d& p2,
    const vtkVector3d& n0, const vtkVector3d& n1, const vtkVector3d& n2);

  /// Return a Bézier coefficient at the corresponding (ii, jj) indices.
  ///
  /// Note that ii, jj ∈ {0, 1, 2, 3}² and 0 ≤ ii + jj ≤ 3.
  ///
  /// If Initialize has not been called since construction or the indices
  /// are out of range, a zero-vector will be returned.
  vtkVector3d GetBezierCoefficient(int ii, int jj);

  /// Return a Bézier coefficient at the corresponding flat index ii.
  ///
  /// Note that ii ∈ {0, 1, 2, …, 9}.
  ///
  /// If Initialize has not been called since construction or the indices
  /// are out of range, a zero-vector will be returned.
  vtkVector3d GetBezierCoefficient(int ii);

  /// Interpolate a point on the triangle given parametric coordinates.
  vtkVector3d Interpolate(const vtkVector2d& rs);

  /// Compute a flat index given a 3-tuple barycentric index into the coefficients.
  ///
  /// If \a ii, \a jj, or their combination are invalid, -1 is returned.
  /// Otherwise the returned value will be in [0,10[ === [0,9].
  static int GetFlatIndex(int ii, int jj);

  /// Compute a 3-tuple barycentric index given a flat index into the coefficients.
  ///
  /// If \a ii is invalid, all entries of the returned vector will be -1.
  static vtkVector2i GetBarycentricIndex(int ii);

protected:
  vtkPNTriangle();
  ~vtkPNTriangle() override = default;

  std::array<vtkVector3d,10> BB;
};

VTK_ABI_NAMESPACE_END
#endif // vtkPNTriangle_h
