// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkGenericDataObjectReader.h"
#include "vtkNew.h"
#include "vtkPNSubdivisionFilter.h"
#include "vtkTestUtilities.h"

#include "vtkGenericDataObjectWriter.h"

int TestPNSubdivisionFilter(int argc, char* argv[])
{
  vtkNew<vtkGenericDataObjectReader> reader; // Read test input data.
  vtkNew<vtkGenericDataObjectReader> expect; // Read expected filter output.
  auto* inputFileName = vtkTestUtilities::ExpandDataFileName(
    argc, argv, "/Data/pn_subdiv_test_input.vtk");
  auto* expectedFileName = vtkTestUtilities::ExpandDataFileName(
    argc, argv, "/Data/pn_subdiv_test_expected.vtk");
  reader->SetFileName(inputFileName);
  expect->SetFileName(expectedFileName);
  delete [] inputFileName;
  delete [] expectedFileName;
  vtkNew<vtkPNSubdivisionFilter> filter;
  filter->SetInputConnection(reader->GetOutputPort());
  filter->SetNumberOfDivisions(3);
  filter->Update();
  expect->Update();

  // We cannot just call vtkTestUtilities::CompareDataObjects()
  // because there are duplicate points (with coincident coordinates)
  // that confuse its attempt to use point locators to look up IDs.
  // However, we can compare the point-coordinate and connectivity/offset
  // arrays to ensure the filter works as expected.
  bool ok = vtkTestUtilities::CompareAbstractArray(
    filter->GetOutput()->GetPoints()->GetData(),
    vtkPolyData::SafeDownCast(expect->GetOutput())->GetPoints()->GetData());

  ok |= vtkTestUtilities::CompareAbstractArray(
    filter->GetOutput()->GetPolys()->GetConnectivityArray(),
    vtkPolyData::SafeDownCast(expect->GetOutput())->GetPolys()->GetConnectivityArray());

  ok |= vtkTestUtilities::CompareAbstractArray(
    filter->GetOutput()->GetPolys()->GetOffsetsArray(),
    vtkPolyData::SafeDownCast(expect->GetOutput())->GetPolys()->GetOffsetsArray());

  if (!ok)
  {
    auto* tmpDir = vtkTestUtilities::GetArgOrEnvOrDefault(
      "-T", argc, argv, "VTK_TEMP_DIR", "Testing/Temporary");
    std::string outputFileName = tmpDir;
    std::string outputExpected = tmpDir;
    delete [] tmpDir;
    outputFileName += "/pn_subdiv_test_failure.vtk";
    outputExpected += "/pn_subdiv_test_expected.vtk";
    std::cerr << "Writing filter output to \"" << outputFileName << "\".\n";
    vtkNew<vtkGenericDataObjectWriter> writer;
    writer->SetInputConnection(filter->GetOutputPort());
    writer->SetFileName(outputFileName.c_str());
    writer->Write();
    writer->SetInputConnection(expect->GetOutputPort());
    writer->SetFileName(outputExpected.c_str());
    writer->Write();
  }

  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
