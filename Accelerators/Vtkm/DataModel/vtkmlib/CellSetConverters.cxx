// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-FileCopyrightText: Copyright (c) Kitware, Inc.
// SPDX-FileCopyrightText: Copyright 2012 Sandia Corporation.
// SPDX-License-Identifier: LicenseRef-BSD-3-Clause-Sandia-USGov
#include "CellSetConverters.h"

#include "ArrayConverters.hxx"
#include "DataSetConverters.h"

#include <viskores/cont/Algorithm.h>
#include <viskores/cont/ArrayCopyDevice.h>
#include <viskores/cont/ArrayHandleGroupVec.h>
#include <viskores/cont/ArrayHandleTransform.h>
#include <viskores/cont/CellSetExplicit.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/TryExecute.h>

#include <viskores/worklet/WorkletMapField.h>

#include <viskores/BinaryPredicates.h>
#include <viskores/Swap.h>

#include "vtkCellArray.h"
#include "vtkCellType.h"
#include "vtkIdTypeArray.h"
#include "vtkNew.h"
#include "vtkUnsignedCharArray.h"
#include "vtkmDataArray.h"

namespace tovtkm
{
VTK_ABI_NAMESPACE_BEGIN

namespace
{

struct ReorderHex : viskores::worklet::WorkletMapField
{
  using ControlSignature = void(FieldInOut);

  VISKORES_EXEC void operator()(viskores::Vec<viskores::Id, 8>& indices) const
  {
    viskores::Swap(indices[2], indices[3]);
    viskores::Swap(indices[6], indices[7]);
  }
};

bool CanRunOnGPU()
{
  auto& tracker = viskores::cont::GetRuntimeDeviceTracker();
  return tracker.CanRunOn(viskores::cont::DeviceAdapterTagCuda{}) ||
    tracker.CanRunOn(viskores::cont::DeviceAdapterTagKokkos{});
}

struct BuildSingleTypeCellSetVisitor
{
#define SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(arrayCls, dataType)                            \
  if (auto connAsAOSArray = arrayCls<dataType>::SafeDownCast(connectivity))                        \
  {                                                                                                \
    constexpr bool IsViskoresIdType = std::is_same_v<dataType, viskores::Id>;                      \
    auto connHandleDirect = tovtkm::vtkAOSDataArrayToFlatArrayHandle(connAsAOSArray);              \
    if constexpr (IsViskoresIdType)                                                                \
    {                                                                                              \
      viskores::cont::CellSetSingleType<> cellSet;                                                 \
      cellSet.Fill(static_cast<viskores::Id>(numPoints), cellType, cellSize, connHandleDirect);    \
      return cellSet;                                                                              \
    }                                                                                              \
    else if (CanRunOnGPU() || !fallbackToVTK)                                                      \
    {                                                                                              \
      viskores::cont::ArrayHandleBasic<viskores::Id> connHandle;                                   \
      viskores::cont::ArrayCopyDevice(connHandleDirect, connHandle);                               \
      viskores::cont::CellSetSingleType<> cellSet;                                                 \
      cellSet.Fill(static_cast<viskores::Id>(numPoints), cellType, cellSize, connHandle);          \
      return cellSet;                                                                              \
    }                                                                                              \
  }

  template <typename CellStateT>
  viskores::cont::UnknownCellSet operator()(CellStateT& state, viskores::UInt8 cellType,
    viskores::IdComponent cellSize, vtkIdType numPoints, bool fallbackToVTK)
  {
    auto connectivity = state.GetConnectivity();
    if (auto connAsVtkmArray = vtkmDataArray<viskores::Id>::SafeDownCast(connectivity))
    {
      using ArrayHandle = viskores::cont::ArrayHandleBasic<viskores::Id>;
      auto conn = connAsVtkmArray->GetVtkmUnknownArrayHandle();
      if (!conn.template IsType<ArrayHandle>())
      {
        throw viskores::cont::ErrorBadType(
          "Viskores Connectivity array is expected to be of type ArrayHandleBasic<viskores::Id>.");
      }
      auto connHandle = conn.template AsArrayHandle<ArrayHandle>();
      viskores::cont::CellSetSingleType<> cellSet;
      cellSet.Fill(static_cast<viskores::Id>(numPoints), cellType, cellSize, connHandle);
      return cellSet;
    }
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt8);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt16);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt32);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt64);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int8);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int16);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int32);
    SINGLE_TYPE_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int64);
    if (!fallbackToVTK)
    {
      // Fallback if none of the above worked.
      // Construct an arrayhandle that holds the connectivity array
      auto connRange = state.GetConnectivityRange();
      viskores::cont::ArrayHandleBasic<viskores::Id> connHandleDirect;
      connHandleDirect.Allocate(connRange.size());
      std::copy(connRange.begin(), connRange.end(),
        viskores::cont::ArrayPortalToIteratorBegin(connHandleDirect.WritePortal()));
      viskores::cont::CellSetSingleType<> cellSet;
      cellSet.Fill(static_cast<viskores::Id>(numPoints), cellType, cellSize, connHandleDirect);
      return cellSet;
    }
    else
    {
      throw viskores::cont::ErrorBadType("Unsupported VTK connectivity array type in "
                                         "CellSetSingleType converter.");
    }
  }
};

struct BuildSingleTypeVoxelCellSetVisitor
{
#define SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(arrayCls, dataType)                      \
  if (auto connAsAOSArray = vtkAOSDataArrayTemplate<viskores::Int32>::SafeDownCast(connectivity))  \
  {                                                                                                \
    constexpr bool IsViskoresIdType = std::is_same_v<viskores::Int32, viskores::Id>;               \
    auto connHandleDirect = tovtkm::vtkAOSDataArrayToFlatArrayHandle(connAsAOSArray);              \
    if constexpr (IsViskoresIdType)                                                                \
    {                                                                                              \
      if (CanRunOnGPU())                                                                           \
      {                                                                                            \
        viskores::cont::Invoker invoke;                                                            \
        invoke(ReorderHex{}, viskores::cont::make_ArrayHandleGroupVec<8>(connHandleDirect));       \
        viskores::cont::CellSetSingleType<> cellSet;                                               \
        cellSet.Fill(numPoints, viskores::CELL_SHAPE_HEXAHEDRON, 8, connHandleDirect);             \
        return cellSet;                                                                            \
      }                                                                                            \
      else if (!fallbackToVTK)                                                                     \
      {                                                                                            \
        viskores::cont::ArrayHandleBasic<viskores::Id> connHandle;                                 \
        viskores::cont::ArrayCopyDevice(connHandleDirect, connHandle);                             \
        viskores::cont::Invoker invoke;                                                            \
        invoke(ReorderHex{}, viskores::cont::make_ArrayHandleGroupVec<8>(connHandle));             \
        viskores::cont::CellSetSingleType<> cellSet;                                               \
        cellSet.Fill(numPoints, viskores::CELL_SHAPE_HEXAHEDRON, 8, connHandle);                   \
        return cellSet;                                                                            \
      }                                                                                            \
    }                                                                                              \
    else if (CanRunOnGPU() || !fallbackToVTK)                                                      \
    {                                                                                              \
      viskores::cont::ArrayHandleBasic<viskores::Id> connHandle;                                   \
      viskores::cont::ArrayCopyDevice(connHandleDirect, connHandle);                               \
      viskores::cont::Invoker invoke;                                                              \
      invoke(ReorderHex{}, viskores::cont::make_ArrayHandleGroupVec<8>(connHandle));               \
      viskores::cont::CellSetSingleType<> cellSet;                                                 \
      cellSet.Fill(numPoints, viskores::CELL_SHAPE_HEXAHEDRON, 8, connHandle);                     \
      return cellSet;                                                                              \
    }                                                                                              \
  }

  template <typename CellStateT>
  viskores::cont::UnknownCellSet operator()(
    CellStateT& state, vtkIdType numPoints, bool fallbackToVTK)
  {
    auto connectivity = state.GetConnectivity();
    if (auto connAsVtkmArray = vtkmDataArray<viskores::Id>::SafeDownCast(connectivity))
    {
      throw viskores::cont::ErrorBadType("Viskores does not export voxel cell types.");
    }
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt8);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt16);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt32);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt64);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int8);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int16);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int32);
    SINGLE_TYPE_CELLSET_VOXEL_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int64);
    if (!fallbackToVTK)
    {
      viskores::cont::ArrayHandleBasic<viskores::Id> connHandle;
      auto range = state.GetConnectivityRange();
      connHandle.Allocate(range.size());
      std::copy(range.begin(), range.end(),
        viskores::cont::ArrayPortalToIteratorBegin(connHandle.WritePortal()));

      // reorder cells from voxel->hex
      viskores::cont::Invoker invoke;
      invoke(ReorderHex{}, viskores::cont::make_ArrayHandleGroupVec<8>(connHandle));

      viskores::cont::CellSetSingleType<> cellSet;
      cellSet.Fill(numPoints, viskores::CELL_SHAPE_HEXAHEDRON, 8, connHandle);
      return cellSet;
    }
    else
    {
      throw viskores::cont::ErrorBadType("Unsupported VTK connectivity array type in "
                                         "CellSetSingleType converter.");
    }
  }
};

} // end anon namespace

// convert a cell array of a single type to a viskores CellSetSingleType
viskores::cont::UnknownCellSet ConvertSingleType(
  vtkCellArray* cells, int cellType, vtkIdType numberOfPoints, bool fallbackToVTK)
{
  switch (cellType)
  {
    case VTK_LINE:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_LINE, 2,
        numberOfPoints, fallbackToVTK);

    case VTK_HEXAHEDRON:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_HEXAHEDRON, 8,
        numberOfPoints, fallbackToVTK);

    case VTK_VOXEL:
      // Note that this is a special case that reorders ids voxel to hex:
      return cells->Visit(BuildSingleTypeVoxelCellSetVisitor{}, numberOfPoints, fallbackToVTK);

    case VTK_QUAD:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_QUAD, 4,
        numberOfPoints, fallbackToVTK);

    case VTK_TETRA:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_TETRA, 4,
        numberOfPoints, fallbackToVTK);

    case VTK_TRIANGLE:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_TRIANGLE, 3,
        numberOfPoints, fallbackToVTK);

    case VTK_VERTEX:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_VERTEX, 1,
        numberOfPoints, fallbackToVTK);

    case VTK_WEDGE:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_WEDGE, 6,
        numberOfPoints, fallbackToVTK);

    case VTK_PYRAMID:
      return cells->Visit(BuildSingleTypeCellSetVisitor{}, viskores::CELL_SHAPE_PYRAMID, 5,
        numberOfPoints, fallbackToVTK);

    default:
      break;
  }

  throw viskores::cont::ErrorBadType("Unsupported VTK cell type in "
                                     "CellSetSingleType converter.");
}

namespace
{

struct BuildExplicitCellSetVisitor
{
#define EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(arrayCls, dataType)                               \
  if (auto connAsAosArray = arrayCls<dataType>::SafeDownCast(connectivity))                        \
  {                                                                                                \
    if (auto offsetsAsAosArray = arrayCls<dataType>::SafeDownCast(offsets))                        \
    {                                                                                              \
      auto offsetsHandleDirect = tovtkm::vtkAOSDataArrayToFlatArrayHandle(offsetsAsAosArray);      \
      auto connHandleDirect = tovtkm::vtkAOSDataArrayToFlatArrayHandle(connAsAosArray);            \
      constexpr bool IsViskoresIdType = std::is_same_v<dataType, viskores::Id>;                    \
      if constexpr (IsViskoresIdType)                                                              \
      {                                                                                            \
        viskores::cont::CellSetExplicit<> cellSet;                                                 \
        cellSet.Fill(numPoints, shapes, connHandleDirect, offsetsHandleDirect);                    \
        return cellSet;                                                                            \
      }                                                                                            \
      else if (CanRunOnGPU() || !fallbackToVTK)                                                    \
      {                                                                                            \
        viskores::cont::ArrayHandleBasic<viskores::Id> connHandle, offsetsHandle;                  \
        viskores::cont::ArrayCopyDevice(connHandleDirect, connHandle);                             \
        viskores::cont::ArrayCopyDevice(offsetsHandleDirect, offsetsHandle);                       \
        viskores::cont::CellSetExplicit<> cellSet;                                                 \
        cellSet.Fill(numPoints, shapes, connHandle, offsetsHandle);                                \
        return cellSet;                                                                            \
      }                                                                                            \
    }                                                                                              \
  }

  template <typename CellStateT>
  viskores::cont::UnknownCellSet operator()(CellStateT& state,
    const viskores::cont::ArrayHandleBasic<viskores::UInt8>& shapes, viskores::Id numPoints,
    bool fallbackToVTK) const
  {
    auto connectivity = state.GetConnectivity();
    auto offsets = state.GetOffsets();
    if (auto connAsVtkmArray = vtkmDataArray<viskores::Id>::SafeDownCast(connectivity))
    {
      if (auto offsetsAsVtkmArray = vtkmDataArray<viskores::Id>::SafeDownCast(offsets))
      {
        using ArrayHandle = viskores::cont::ArrayHandleBasic<viskores::Id>;
        auto offsetsHandleDirect = offsetsAsVtkmArray->GetVtkmUnknownArrayHandle();
        auto connHandleDirect = connAsVtkmArray->GetVtkmUnknownArrayHandle();
        if (!offsetsHandleDirect.template IsType<ArrayHandle>() ||
          !connHandleDirect.template IsType<ArrayHandle>())
        {
          throw viskores::cont::ErrorBadType(
            "Viskores Connectivity and Offsets arrays are "
            "expected to be of type ArrayHandleBasic<viskores::Id>.");
        }
        auto offsetsHandle = offsetsHandleDirect.template AsArrayHandle<ArrayHandle>();
        auto connHandle = connHandleDirect.template AsArrayHandle<ArrayHandle>();

        viskores::cont::CellSetExplicit<> cellSet;
        cellSet.Fill(numPoints, shapes, connHandle, offsetsHandle);
        return cellSet;
      }
    }
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt8);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt16);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt32);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::UInt64);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int8);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int16);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int32);
    EXPLICIT_CELLSET_FROM_VTK_AOS_DATA_ARRAY(vtkAOSDataArrayTemplate, viskores::Int64);
    if (!fallbackToVTK)
    {
      // Fallback to vtkDataArray
      // Construct arrayhandles to hold the arrays
      auto offsetsRange = state.GetOffsetsRange();
      auto connRange = state.GetConnectivityRange();
      viskores::cont::ArrayHandleBasic<viskores::Id> offsetsHandleDirect, connHandleDirect;
      offsetsHandleDirect.Allocate(offsetsRange.size());
      std::copy(offsetsRange.begin(), offsetsRange.end(),
        viskores::cont::ArrayPortalToIteratorBegin(offsetsHandleDirect.WritePortal()));
      connHandleDirect.Allocate(connRange.size());
      std::copy(connRange.begin(), connRange.end(),
        viskores::cont::ArrayPortalToIteratorBegin(connHandleDirect.WritePortal()));

      viskores::cont::CellSetExplicit<> cellSet;
      cellSet.Fill(numPoints, shapes, connHandleDirect, offsetsHandleDirect);
      return cellSet;
    }
    else
    {
      throw viskores::cont::ErrorBadType("Unsupported VTK connectivity or offsets array type in "
                                         "CellSetExplicit converter.");
    }
  }
};

struct SupportedCellShape
{
  VISKORES_EXEC_CONT
  bool operator()(viskores::UInt8 shape) const
  {
    return (shape < viskores::NUMBER_OF_CELL_SHAPES) && (shape != 2) && (shape != 6) &&
      (shape != 8) && (shape != 11);
  }
};

} // end anon namespace

// convert a cell array of mixed types to a viskores CellSetExplicit
viskores::cont::UnknownCellSet Convert(
  vtkDataArray* types, vtkCellArray* cells, vtkIdType numberOfPoints, bool fallbackToVTK)
{
  if (auto shapesAsAOSArray = vtkUnsignedCharArray::FastDownCast(types))
  {
    auto shapes = tovtkm::vtkAOSDataArrayToFlatArrayHandle(shapesAsAOSArray);
    if (!viskores::cont::Algorithm::Reduce(
          viskores::cont::make_ArrayHandleTransform(shapes, SupportedCellShape{}), true,
          viskores::LogicalAnd()))
    {
      throw viskores::cont::ErrorBadType("Unsupported VTK cell type in CellSet converter.");
    }
    return cells->Visit(BuildExplicitCellSetVisitor{}, shapes, numberOfPoints, fallbackToVTK);
  }
  if (auto shapesAsVTKmArray = vtkmDataArray<viskores::UInt8>::SafeDownCast(types))
  {
    auto shapes = shapesAsVTKmArray->GetVtkmUnknownArrayHandle();
    using ArrayHandle = viskores::cont::ArrayHandleBasic<viskores::UInt8>;
    if (!shapes.template IsType<ArrayHandle>())
    {
      throw viskores::cont::ErrorBadType(
        "Viskores Cell types array is expected to be of type ArrayHandleBasic<viskores::UInt8>.");
    }
    auto shapesHandle = shapes.template AsArrayHandle<ArrayHandle>();
    // no check needs because it's a vtkmDataArray
    return cells->Visit(BuildExplicitCellSetVisitor{}, shapesHandle, numberOfPoints, fallbackToVTK);
  }
  if (!fallbackToVTK)
  {
    auto typesRange = vtk::DataArrayValueRange<1, unsigned char>(types);
    viskores::cont::ArrayHandleBasic<viskores::UInt8> shapes;
    shapes.Allocate(typesRange.size());
    std::copy(typesRange.begin(), typesRange.end(),
      viskores::cont::ArrayPortalToIteratorBegin(shapes.WritePortal()));
    if (!viskores::cont::Algorithm::Reduce(
          viskores::cont::make_ArrayHandleTransform(shapes, SupportedCellShape{}), true,
          viskores::LogicalAnd()))
    {
      throw viskores::cont::ErrorBadType("Unsupported VTK cell type in CellSet converter.");
    }
    return cells->Visit(BuildExplicitCellSetVisitor{}, shapes, numberOfPoints, fallbackToVTK);
  }
  else
  {
    throw viskores::cont::ErrorBadType("Unsupported VTK cell types array type in "
                                       "CellSetExplicit converter.");
  }
}

VTK_ABI_NAMESPACE_END
} // namespace tovtkm

namespace fromvtkm
{
VTK_ABI_NAMESPACE_BEGIN

bool Convert(const viskores::cont::UnknownCellSet& toConvert, vtkCellArray* cells)
{
  vtkSmartPointer<vtkDataArray> types = nullptr;
  return Convert(toConvert, cells, types);
}

bool Convert(const viskores::cont::UnknownCellSet& toConvert, vtkCellArray* cells,
  vtkSmartPointer<vtkDataArray>& typesDAArray)
{
  const auto* cellset = toConvert.GetCellSetBase();
  const viskores::Id numCells = cellset->GetNumberOfCells();

  if (toConvert.CanConvert<viskores::cont::CellSetSingleType<>>())
  {
    viskores::cont::CellSetSingleType<> single;
    toConvert.AsCellSet(single);
    auto offsets = vtk::TakeSmartPointer(make_vtkmDataArray(single.GetOffsetsArray(
      viskores::TopologyElementTagCell(), viskores::TopologyElementTagPoint())));
    auto connectivity = vtk::TakeSmartPointer(make_vtkmDataArray(single.GetConnectivityArray(
      viskores::TopologyElementTagCell(), viskores::TopologyElementTagPoint())));
    cells->SetData(offsets, connectivity);
    if (typesDAArray != nullptr)
    {
      typesDAArray = vtk::TakeSmartPointer(make_vtkmDataArray(
        viskores::cont::ArrayHandleConstant<viskores::UInt8>(single.GetCellShape(0), numCells)));
    }
    return true;
  }
  else if (toConvert.CanConvert<viskores::cont::CellSetExplicit<>>())
  {
    viskores::cont::CellSetExplicit<> explicitCS;
    toConvert.AsCellSet(explicitCS);
    auto connectivity = vtk::TakeSmartPointer(make_vtkmDataArray(explicitCS.GetConnectivityArray(
      viskores::TopologyElementTagCell(), viskores::TopologyElementTagPoint())));
    auto offsets = vtk::TakeSmartPointer(make_vtkmDataArray(explicitCS.GetOffsetsArray(
      viskores::TopologyElementTagCell(), viskores::TopologyElementTagPoint())));
    cells->SetData(offsets, connectivity);
    auto shapesArray = explicitCS.GetShapesArray(
      viskores::TopologyElementTagCell(), viskores::TopologyElementTagPoint());
    if (typesDAArray != nullptr)
    {
      typesDAArray = vtk::TakeSmartPointer(make_vtkmDataArray(shapesArray));
    }
    return true;
  }
  vtkGenericWarningMacro(<< "Zero copy in fromvtkm::Convert failed!");
  const viskores::Id maxSize = numCells * 8; // largest cell type is hex

  vtkNew<vtkIdTypeArray> offsetsArray;
  offsetsArray->SetNumberOfTuples(static_cast<vtkIdType>(numCells + 1));
  vtkNew<vtkIdTypeArray> connArray;
  connArray->SetNumberOfTuples(static_cast<vtkIdType>(maxSize));

  vtkNew<vtkUnsignedCharArray> typesArray;
  if (typesArray)
  {
    typesArray->SetNumberOfComponents(1);
    typesArray->SetNumberOfTuples(static_cast<vtkIdType>(numCells));
  }

  vtkIdType* connIter = connArray->GetPointer(0);
  const vtkIdType* connBegin = connIter;

  for (viskores::Id cellId = 0; cellId < numCells; ++cellId)
  {
    const vtkIdType vtkCellId = static_cast<vtkIdType>(cellId);
    const viskores::Id npts = cellset->GetNumberOfPointsInCell(cellId);
    assert(npts <= 8 && "Initial allocation assumes no more than 8 pts/cell.");

    const vtkIdType offset = static_cast<vtkIdType>(connIter - connBegin);
    offsetsArray->SetValue(vtkCellId, offset);

    cellset->GetCellPointIds(cellId, connIter);
    connIter += npts;

    if (typesArray)
    {
      typesArray->SetValue(vtkCellId, cellset->GetCellShape(cellId));
    }
  }

  const vtkIdType connSize = static_cast<vtkIdType>(connIter - connBegin);
  offsetsArray->SetValue(static_cast<vtkIdType>(numCells), connSize);
  connArray->Resize(connSize);
  cells->SetData(offsetsArray, connArray);
  typesDAArray = typesArray;

  return true;
}

VTK_ABI_NAMESPACE_END
} // namespace fromvtkm
