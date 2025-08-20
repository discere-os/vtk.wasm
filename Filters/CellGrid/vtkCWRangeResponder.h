// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkCWRangeResponder
 * @brief   Compute the range of a cell-attribute over any vtkCWCell.
 *
 * This simply computes the range of the underlying scalar arrays;
 * it does not attempt to account for true minima/maximum induced
 * by higher-order curvature.
 */

#ifndef vtkCWRangeResponder_h
#define vtkCWRangeResponder_h

#include "vtkFiltersCellGridModule.h" // for export macro

#include "vtkCellGridRangeQuery.h" // for inheritance
#include "vtkCellGridResponder.h"

VTK_ABI_NAMESPACE_BEGIN

class vtkCellAttribute;
class vtkCellMetadata;
class vtkCWCell;
class vtkDataArray;
class vtkTypeInt64Array;

class VTKFILTERSCELLGRID_EXPORT vtkCWRangeResponder
  : public vtkCellGridResponder<vtkCellGridRangeQuery>
{
public:
  static vtkCWRangeResponder* New();
  vtkTypeMacro(vtkCWRangeResponder, vtkCellGridResponder<vtkCellGridRangeQuery>);

  bool Query(vtkCellGridRangeQuery* query, vtkCellMetadata* cellType,
    vtkCellGridResponders* caches) override;

protected:
  vtkCWRangeResponder() = default;
  ~vtkCWRangeResponder() override = default;

private:
  template <bool DOFSharing, bool FiniteRange>
  bool ConstantRange(vtkCWCell* dgCell, vtkCellAttribute* attribute,
    const vtkCellAttribute::CellTypeInfo& cellTypeInfo, vtkDataArray* values,
    vtkCellGridRangeQuery* request);

  template <bool DOFSharing, bool FiniteRange>
  bool HGradRange(vtkCWCell* dgCell, vtkCellAttribute* attribute,
    const vtkCellAttribute::CellTypeInfo& cellTypeInfo, vtkDataArray* values,
    vtkCellGridRangeQuery* request);

  template <bool DOFSharing, bool FiniteRange>
  bool HCurlRange(vtkCWCell* dgCell, vtkCellAttribute* attribute,
    const vtkCellAttribute::CellTypeInfo& cellTypeInfo, vtkDataArray* values,
    vtkCellGridRangeQuery* request);

  template <bool DOFSharing, bool FiniteRange>
  bool HDivRange(vtkCWCell* dgCell, vtkCellAttribute* attribute,
    const vtkCellAttribute::CellTypeInfo& cellTypeInfo, vtkDataArray* values,
    vtkCellGridRangeQuery* request);

#if 0
  /// Update the range of an H(curl) attribute.
  template<bool FiniteRange, bool DOFSharing>
  bool HCurl(
    vtkCellAttribute* attribute,
    vtkDataArray* conn,
    vtkDataArray* values,
    vtkCellGridRangeQuery* request);

  // Update the range of a discontinuous Lagrange-polynomial attribute.
  template <bool FiniteRange>
  bool DiscontinuousLagrange(
    vtkCellAttribute* attribute, vtkDataArray* values, vtkCellGridRangeQuery* request);

  // Update the range of a continuous Lagrange-polynomial attribute.
  template <bool FiniteRange>
  bool ContinuousLagrange(vtkCellAttribute* attribute, vtkDataArray* conn,
    vtkDataArray* values, vtkCellGridRangeQuery* request);
#endif

  vtkCWRangeResponder(const vtkCWRangeResponder&) = delete;
  void operator=(const vtkCWRangeResponder&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkCWRangeResponder_h
// VTK-HeaderTest-Exclude: vtkCWRangeResponder.h
