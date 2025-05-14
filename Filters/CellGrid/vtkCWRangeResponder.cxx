// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCWRangeResponder.h"

#include "vtkCWCell.h"
#include "vtkDataArray.h"
#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

namespace
{

template<bool IsRational, typename MapType>
struct RangeWorker
{
  RangeWorker(const MapType& data, vtkDataArray* values, int dimension)
    : Data(data)
    , Values(values)
    , Dimension(dimension)
  {
  }

};

} // anonymous namespace

vtkStandardNewMacro(vtkCWRangeResponder);

bool vtkCWRangeResponder::Query(
  vtkCellGridRangeQuery* query,
  vtkCellMetadata* cellType,
  vtkCellGridResponders* caches)
{
  (void)caches;

  auto* attribute = request->GetCellAttribute();
  if (!attribute)
  {
    return false;
  }

  vtkStringToken cellTypeToken(cellTypeName);
  auto attribInfo = attribute->GetCellTypeInfo(cellTypeToken);
  auto* val = vtkDataArray::SafeDownCast(attribInfo.ArraysByRole["vertex_values"_token]);
  auto* cfg = vtkDataArray::SafeDownCast(attribInfo.ArraysByRole["vertex_config"_token]);
  int dim = val->GetNumberOfComponents();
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
  const auto& vertexRecords = cwCell->GetVertexRecords();
  if (rational)
  {
    RangeWorker<true> computeRange(vertexRecords, val, dim);
    vtkSMPTools::For(0, vertexRecords.size(), computeRange);
    computeRange.CacheRanges(request);
  }
  else
  {
    RangeWorker<false> computeRange(vertexRecords, val, dim);
    vtkSMPTools::For(0, vertexRecords.size(), computeRange);
    computeRange.CacheRanges(request);
  }
  std::vector<double> tuple(dim + (rational ? 1 : 0), 0.0);

  return true;
}

VTK_ABI_NAMESPACE_END
