// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "TestCellArrayHelpers.h"
#include "vtkSOADataArrayTemplate.h"

int TestCellArrayGeneric13(int, char*[])
{
  try
  {
    // clang-format off
    // Offsets: All integral types, Connectivity: vtkSOADataArrayTemplate<All integral types>
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt8>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt16>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt32>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt8>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt16>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt32>, vtkCountingArray<vtkTypeUInt64>>();
    ::RunTests<vtkCellArray::Generic, true, vtkSOADataArrayTemplate<vtkTypeUInt64>, vtkCountingArray<vtkTypeUInt64>>();
    // clang-format on
  }
  catch (std::exception& err)
  {
    vtkLog(ERROR, << err.what());
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
