// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "TestCellArrayHelpers.h"

int TestCellArrayGeneric7(int, char*[])
{
  try
  {
    // clang-format off
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, MockDataArray<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt64>>();
    // clang-format on
  }
  catch (std::exception& err)
  {
    vtkLog(ERROR, << err.what());
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
