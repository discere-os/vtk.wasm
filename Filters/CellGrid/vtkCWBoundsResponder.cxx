// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCWBoundsResponder.h"

#include "vtkBoundingBox.h"
#include "vtkCWCell.h"
#include "vtkCellAttribute.h"
#include "vtkCellGridBoundsQuery.h"
#include "vtkObjectFactory.h"
#include "vtkDataSetAttributes.h"
#include "vtkDataArray.h"

VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

vtkStandardNewMacro(vtkCWBoundsResponder);

bool vtkCWBoundsResponder::Query(
  vtkCellGridBoundsQuery* query,
  vtkCellMetadata* cellType,
  vtkCellGridResponders* caches)
{
  (void)query;
  (void)caches;

  auto* cwCell = vtkCWCell::SafeDownCast(cellType);
  if (!cwCell)
  {
    return false;
  }

  std::string cellTypeName = cellType->GetClassName();
  auto* shape = grid->GetShapeAttribute();
  if (!shape)
  {
    vtkErrorMacro("Cells of type \"" << cellTypeName << "\" have no shape.");
    return false;
  }

  vtkBoundingBox bbox;
  auto shapeInfo = shape->GetCellTypeInfo(cellTypeToken);
  auto* pts = vtkDataArray::SafeDownCast(shapeInfo.ArraysByRole["vertex_values"_token]);
  auto* cfg = vtkDataArray::SafeDownCast(shapeInfo.ArraysByRole["vertex_config"_token]);
  int dim = pts->GetNumberOfComponents();
  bool rational = false;
  if (cfg && cfg->GetNumberOfTuples() > 0)
  {
    vtkTypeUInt64 data;
    cfg->GetUnsignedTuple(0, &data);
    rational = (data != 0);
    if (rational)
    {
      --dim;
    }
  }
  std::array<double, 4> coord;

  for (const auto& entry : cwCell->GetVertexRecords())
  {
    pts->GetTuple(entry.second.CoordinateId, coord.data());
    bbox.AddPoint(coord.data());
  }
  query->AddBounds(bbox);
  return true;
}

VTK_ABI_NAMESPACE_END
