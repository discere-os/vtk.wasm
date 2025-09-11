// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "TestCellArrayHelpers.h"
#include "vtkAOSDataArrayTemplate.h"

int TestCellArrayGeneric10(int, char*[])
{
  try
  {
    // clang-format off
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt16>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt32>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt64>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt16>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt32>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt64>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt16>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt32>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt64>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt16>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt32>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkAOSDataArrayTemplate<vtkTypeInt64>, vtkCountingArray<vtkTypeUInt64>>();
    // clang-format on
  }
  catch (std::exception& err)
  {
    vtkLog(ERROR, << err.what());
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
