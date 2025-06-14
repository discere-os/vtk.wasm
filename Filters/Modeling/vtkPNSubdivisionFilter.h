// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkPNSubdivisionFilter
 * @brief   Subdivide triangles and insert new points via Hermite interpolation.
 *
 * vtkPNSubdivisionFilter is a subdivision scheme that accepts input surface
 * data (poly-data) with per-point normal vectors. Each triangle is replaced
 * with some number of children (equally dividing each edge into N ≥ 2 segments)
 * whose mid-edge and mid-face points are positioned in space according to
 * Hermite interpolation using surface normal vectors.
 *
 * Note that coincident points with different normals (used by distinct triangles,
 * not within the same triangle) are allowed; the output points along the edge
 * will also be coincident but will not share surface normals. This accommodates
 * the vertex splitting performed by vtkFeatureEdges.
 */

#ifndef vtkPNSubdivisionFilter_h
#define vtkPNSubdivisionFilter_h

#include "vtkPolyDataAlgorithm.h"

#include "vtkFiltersModelingModule.h" // For export macro.
#include "vtkNew.h" // For ivars.

VTK_ABI_NAMESPACE_BEGIN

class vtkExtractEdges;
class vtkPNCurve;
class vtkPNTriangle;
class vtkPolyDataNormals;

class VTKFILTERSMODELING_EXPORT vtkPNSubdivisionFilter : public vtkPolyDataAlgorithm
{
public:
  ///@{
  /**
   * Construct object with NumberOfSubdivisions set to 1.
   */
  static vtkPNSubdivisionFilter* New();
  vtkTypeMacro(vtkPNSubdivisionFilter, vtkPolyDataAlgorithm);
  void PrintSelf(ostream& os, vtkIndent indent) override;
  ///@}

  ///@{
  /// Set/get the number of additional segments to create along each edge.
  ///
  /// This default value is 1 (i.e., insert one additional point along each edge
  /// of every input triangle).
  vtkSetClampMacro(NumberOfDivisions, int, 1, VTK_INT_MAX);
  vtkGetMacro(NumberOfDivisions, int);
  ///@}

  ///@{
  /// Set/get whether the output should have surface-normals computed.
  ///
  /// The default is false; the output will not have surface normals.
  vtkSetMacro(AddOutputNormals, vtkTypeBool);
  vtkGetMacro(AddOutputNormals, vtkTypeBool);
  vtkBooleanMacro(AddOutputNormals, vtkTypeBool);
  ///@}

protected:
  vtkPNSubdivisionFilter();
  ~vtkPNSubdivisionFilter() override = default;

  int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*) override;

  int NumberOfDivisions{ 1 };
  vtkTypeBool AddOutputNormals{ false };

  vtkNew<vtkExtractEdges> EdgeFilter;
  vtkNew<vtkPNCurve> PNCurve;
  vtkNew<vtkPNTriangle> PNTriangle;
  vtkNew<vtkPolyDataNormals> Normals;

private:
  vtkPNSubdivisionFilter(const vtkPNSubdivisionFilter&) = delete;
  void operator=(const vtkPNSubdivisionFilter&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif
