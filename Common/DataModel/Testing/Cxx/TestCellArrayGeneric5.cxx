// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "TestCellArrayHelpers.h"

int TestCellArrayGeneric5(int, char*[])
{
  try
  {
    // clang-format off
    // Offsets: All unsigned integral types, Connectivity: MockDataArray<All integral types>
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt64>>();
    // clang-format on
  }
  catch (std::exception& err)
  {
    vtkLog(ERROR, << err.what());
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
