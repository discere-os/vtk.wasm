// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "TestCellArrayHelpers.h"
#include "vtkSOADataArrayTemplate.h"

int TestCellArrayGeneric15(int, char*[])
{
  try
  {
    // clang-format off
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeInt64>>();
    // clang-format on
  }
  catch (std::exception& err)
  {
    vtkLog(ERROR, << err.what());
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
