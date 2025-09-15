// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCellData.h"
#include "vtkDataObject.h"
#include "vtkDataSetAttributes.h"
#include "vtkFloatArray.h"
#include "vtkImageData.h"
#include "vtkLogger.h"
#include "vtkNew.h"
#include "vtkPointData.h"
#include "vtkRTAnalyticSource.h"
#include "vtkSmartPointer.h"
#include "vtkThreshold.h"
#include "vtkUnsignedCharArray.h"
#include "vtkUnstructuredGrid.h"

int TestThreshold(int, char*[])
{
  //---------------------------------------------------
  // Test using different thresholding methods
  //---------------------------------------------------
  vtkNew<vtkRTAnalyticSource> source;

  // We're setting a ghost array with one hidden ghost cell
  // This cell should disappear after thresholding
  source->Update();
  vtkIdType numberOfHiddenCells = 1;

  vtkNew<vtkImageData> ghostedWavelet;
  ghostedWavelet->ShallowCopy(source->GetOutputDataObject(0));

  vtkNew<vtkUnsignedCharArray> ghosts;
  ghosts->SetName(vtkDataSetAttributes::GhostArrayName());
  ghosts->SetNumberOfValues(ghostedWavelet->GetNumberOfCells());
  ghosts->Fill(0);

  ghosts->SetValue(19, vtkDataSetAttributes::HIDDENCELL);

  ghostedWavelet->GetCellData()->AddArray(ghosts);

  vtkNew<vtkThreshold> filter;
  filter->SetInputData(ghostedWavelet);

  constexpr double L = 100.0;
  constexpr double U = 200.0;
  filter->SetThresholdFunction(vtkThreshold::THRESHOLD_BETWEEN);
  filter->SetLowerThreshold(L);
  filter->SetUpperThreshold(U);
  filter->SetAllScalars(0);
  filter->Update();
  const int n1 = filter->GetOutput()->GetNumberOfCells();

  filter->UseContinuousCellRangeOn();
  filter->Update();
  const int n2 = filter->GetOutput()->GetNumberOfCells();

  // we are using a large query range,
  // whether to use continuous range or not should not matter
  if (n1 != n2)
  {
    return EXIT_FAILURE;
  }

  filter->UseContinuousCellRangeOff();
  filter->SetUpperThreshold(L);
  filter->Update();
  // since we are not using continuous cell range
  // no cell points should fall in the empty interval
  if (filter->GetOutput()->GetNumberOfCells() > 0)
  {
    return EXIT_FAILURE;
  }
  filter->UseContinuousCellRangeOn();
  filter->Update();
  if (filter->GetOutput()->GetNumberOfCells() == 0)
  {
    return EXIT_FAILURE;
  }

  // Get the total number of cells
  const int totalCellCount = source->GetOutput()->GetNumberOfCells();
  const int thresholdedCellCount = filter->GetOutput()->GetNumberOfCells();

  // Now invert the threshold and test the number of cells
  filter->InvertOn();
  filter->Update();
  int invertedCellCount = filter->GetOutput()->GetNumberOfCells();
  if (invertedCellCount + thresholdedCellCount != totalCellCount - numberOfHiddenCells)
  {
    vtkLog(ERROR, << "Cell count and inverted cell count inconsistent");
    return EXIT_FAILURE;
  }

  // Revert attributes to default values
  filter->AllScalarsOn();
  filter->InvertOff();
  filter->UseContinuousCellRangeOff();

  // Check the number of cells after thresholding below
  filter->SetThresholdFunction(vtkThreshold::THRESHOLD_LOWER);
  filter->SetLowerThreshold(L);
  filter->Update();
  vtkIdType lowerThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  const vtkIdType expectedLowerThresholdedCellCount = 131;
  if (lowerThresholdedCellCount != expectedLowerThresholdedCellCount)
  {
    vtkLog(ERROR, << "Unexpected cell count of " << lowerThresholdedCellCount
                  << " after setting vtkThreshold::THRESHOLD_LOWER. Expected: "
                  << expectedLowerThresholdedCellCount);
    return EXIT_FAILURE;
  }

  // Check the number of cells after thresholding above
  filter->SetThresholdFunction(vtkThreshold::THRESHOLD_UPPER);
  filter->SetUpperThreshold(U);
  filter->Update();
  vtkIdType upperThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  const vtkIdType expectedUpperThresholdedCellCount = 780;
  if (upperThresholdedCellCount != expectedUpperThresholdedCellCount)
  {
    vtkLog(ERROR, << "Unexpected cell count of " << upperThresholdedCellCount
                  << " after setting vtkThreshold::THRESHOLD_UPPER. Expected: "
                  << expectedUpperThresholdedCellCount);
    return EXIT_FAILURE;
  }

  filter->SetThresholdFunction(vtkThreshold::THRESHOLD_BETWEEN);
  filter->SetLowerThreshold(L);
  filter->SetUpperThreshold(U);
  filter->Update();
  vtkIdType betweenThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  const vtkIdType expectedBetweenThresholdedCellCount = 4214;
  if (betweenThresholdedCellCount != expectedBetweenThresholdedCellCount)
  {
    vtkLog(ERROR, << "Unexpected cell count of " << betweenThresholdedCellCount
                  << " after setting vtkThreshold::THRESHOLD_BETWEEN. Expected: "
                  << expectedBetweenThresholdedCellCount);
    return EXIT_FAILURE;
  }

  // Check convenience methods for thresholding by lower
  filter->ThresholdByLower(L);
  filter->Update();
  lowerThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  if (lowerThresholdedCellCount != expectedLowerThresholdedCellCount)
  {
    vtkLog(
      ERROR, << "Unexpected cell count of " << lowerThresholdedCellCount
             << " after calling ThresholdByLower. Expected: " << expectedLowerThresholdedCellCount);
    return EXIT_FAILURE;
  }

  // Check convenience methods for thresholding by upper
  filter->ThresholdByUpper(U);
  filter->Update();
  upperThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  if (upperThresholdedCellCount != expectedUpperThresholdedCellCount)
  {
    vtkLog(
      ERROR, << "Unexpected cell count of " << upperThresholdedCellCount
             << " after calling ThresholdByUpper. Expected: " << expectedUpperThresholdedCellCount);
    return EXIT_FAILURE;
  }

  // Check convenience methods for thresholding between
  filter->ThresholdBetween(L, U);
  filter->Update();
  betweenThresholdedCellCount = filter->GetOutput()->GetNumberOfCells();
  if (betweenThresholdedCellCount != expectedBetweenThresholdedCellCount)
  {
    vtkLog(ERROR, << "Unexpected cell count of " << betweenThresholdedCellCount
                  << " after calling ThresholdBetween");
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
