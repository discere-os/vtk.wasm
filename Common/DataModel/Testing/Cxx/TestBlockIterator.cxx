// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkMath.h"
#include "vtkPoints.h"
#include "vtkPolyData.h"
#include "vtkStaticPointLocator.h"
#include "vtkTimerLog.h"
#include "vtkLocatorInterface.h"

int TestBlockIterator(int, char*[])
{
  int nPts = 1000000;

  // Populate a list of points and query locations
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(nPts);
  for (int i = 0; i < nPts; ++i)
  {
    points->SetPoint(i, vtkMath::Random(-1, 1), vtkMath::Random(-1, 1), vtkMath::Random(-1, 1));
  }

  vtkNew<vtkPolyData> polydata;
  polydata->SetPoints(points);

  vtkNew<vtkStaticPointLocator> staticLocator;
  staticLocator->SetDataSet(polydata);
  staticLocator->BuildLocator();

  // Create the iterator. We choose the point x so as to produce an
  // insertion location @(70,70,70).
  vtkStaticPointLocator::vtkSphericalBinIterator* siter = staticLocator->NewSphericalBinIterator();
  double x[3] = {0.4,0.425,0.425};
  int ijk[3];
  vtkDist2TupleArray results;
  siter->Begin(100,x,results);

  // Iterate to the end of the fourth level, and get the results
  for ( auto binNum=1; binNum<707; ++binNum )
  {
    siter->Next(VTK_FLOAT_MAX,nullptr,results);
  }
  cout << "Results size: " << results.size() << endl;

  // Print out level
  assert ( results.size() == 2 );

  // Always return success, although the test infrastructure should catch
  // excessive execution times.
  return 0;
}
