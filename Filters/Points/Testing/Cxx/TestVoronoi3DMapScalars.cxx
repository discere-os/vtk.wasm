// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

// Description
// This test creates a single sphere inside a volume and then uses scalar mapping
// to transform some of the distance values into labeled regions. It then extracts
// a surface net.

#include "vtkActor.h"
#include "vtkDoubleArray.h"
#include "vtkFeatureEdges.h"
#include "vtkGeneralizedSurfaceNets3D.h"
#include "vtkIdTypeArray.h"
#include "vtkImageData.h"
#include "vtkIntArray.h"
#include "vtkJitterPoints.h"
#include "vtkLabeledImagePointSampler.h"
#include "vtkLabelPointCloud.h"
#include "vtkMath.h"
#include "vtkNew.h"
#include "vtkOutlineFilter.h"
#include "vtkPointData.h"
#include "vtkPoints.h"
#include "vtkPolyData.h"
#include "vtkPolyDataMapper.h"
#include "vtkPolyDataWriter.h"
#include "vtkProperty.h"
#include "vtkRegressionTestImage.h"
#include "vtkRenderWindow.h"
#include "vtkRenderWindowInteractor.h"
#include "vtkRenderer.h"
#include "vtkSMPTools.h"
#include "vtkSurfaceNets3D.h"
#include "vtkTesting.h"
#include "vtkUnstructuredGrid.h"
#include "vtkVoronoi3D.h"
#include "vtkWindowedSincPolyDataFilter.h"


namespace
{

// Sphere of radius R centered at (0,0,0)
void LabelVoxels(vtkImageData* volume, vtkPoints* points, vtkDataArray* scalars)
{
  int dims[3];
  volume->GetDimensions(dims);
  vtkIdType numPts = volume->GetNumberOfPoints();
  assert(numPts == (dims[0] * dims[1] * dims[2]));

  double* pts = vtkDoubleArray::FastDownCast(points->GetData())->GetPointer(0);
  double* sPtr = vtkDoubleArray::FastDownCast(scalars)->GetPointer(0);

  double origin[3] = {0,0,0};

  // Make the sphere sampling a little faster
  vtkSMPTools::For(0, numPts,
    [&volume,  &pts, &sPtr, &origin](vtkIdType ptId, vtkIdType endPtId)
    {
      for (; ptId < endPtId; ++ptId)
      {
        double x[3];
        volume->GetPoint(ptId, x);
        pts[3*ptId]  = x[0];
        pts[3*ptId+1]  = x[1];
        pts[3*ptId+2]  = x[2];
        sPtr[ptId] = sqrt(vtkMath::Distance2BetweenPoints(x, origin));
      }
    }); // end lambda
}

} // anonymous

int TestVoronoi3DMapScalars(int argc, char* argv[])
{
  // Create a volume. This will be used to generate points and
  // associated scalars.
  int DIM = 101;
  vtkNew<vtkImageData> volume;
  volume->SetDimensions(DIM, DIM, DIM);
  volume->SetOrigin(-DIM/2,-DIM/2,-DIM/2);
  volume->SetSpacing(1, 1, 1);
  volume->AllocateScalars(VTK_DOUBLE, 1);
  vtkDataArray* scalars = volume->GetPointData()->GetScalars();
  vtkIdType numPts = scalars->GetNumberOfTuples();

  // Label the sphere region with distance values
  vtkNew<vtkPoints> pts;
  pts->SetDataTypeToDouble();
  pts->SetNumberOfPoints(numPts);
  LabelVoxels(volume, pts, scalars);

  // Create an instance of vtkPointSet
  vtkNew<vtkUnstructuredGrid> ugrid;
  ugrid->SetPoints(pts);
  ugrid->GetPointData()->SetScalars(scalars);

  // Jitter the points
  vtkNew<vtkJitterPoints> jitter;
  jitter->SetInputData(ugrid);
  jitter->SetRadius(0.0000001);
  jitter->RadiusIsAbsoluteOn();
  jitter->SetJitterToUnconstrained();
  jitter->Update();

  // Segment the point cloud
  vtkNew<vtkLabelPointCloud> labeler;
  labeler->SetInputConnection(jitter->GetOutputPort());
  labeler->SetInputArrayToProcess(1, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, "ImageScalars");
  labeler->SetOutsideLabel(-100);
  labeler->AddInsideLabel(30,40,1);
  labeler->AddInsideLabel(20,30,2);

  // Surface net with mapped scalar data
  // vtkNew<vtkVoronoi3D> snet;
  // snet->SetInputConnection(labeler->GetOutputPort());
  // snet->SetOutputTypeToBoundary();
  // snet->SetOutputTypeToSurfaceNet();
  // snet->SetGenerateCellScalarsToRandom();
  vtkNew<vtkGeneralizedSurfaceNets3D> snet;
  snet->SetInputConnection(labeler->GetOutputPort());
  snet->SetNumberOfLabels(2);
  snet->BoundaryCappingOn();
  snet->SetLabel(0,1);
  snet->SetLabel(0,2);
  snet->Update();

  vtkNew<vtkPolyDataMapper> mapper;
  mapper->SetInputConnection(snet->GetOutputPort());
  mapper->SetScalarRange(0, 2);

  vtkNew<vtkActor> actor;
  actor->SetMapper(mapper);
  actor->GetProperty()->SetColor(1, 1, 1);
  actor->GetProperty()->SetPointSize(2);

  // Report some stats
  cout << "Number of input points: " << ugrid->GetNumberOfPoints() << "\n";
  cout << "Number of output points: " << snet->GetOutput()->GetNumberOfPoints() << "\n";
  cout << "Number of output cells: " << snet->GetOutput()->GetNumberOfCells() << "\n";

  // Feature edges
  vtkNew<vtkFeatureEdges> feats;
  feats->SetInputConnection(snet->GetOutputPort());
  feats->ExtractAllEdgeTypesOff();
  feats->BoundaryEdgesOn();
  feats->NonManifoldEdgesOn();

  vtkNew<vtkPolyDataMapper> featsMapper;
  featsMapper->SetInputConnection(feats->GetOutputPort());
  featsMapper->ScalarVisibilityOff();

  vtkNew<vtkActor> featsActor;
  featsActor->SetMapper(featsMapper);
  featsActor->GetProperty()->SetColor(0, 1, 0);

  // Bounding box
  vtkNew<vtkOutlineFilter> outline;
  outline->SetInputData(volume);

  vtkNew<vtkPolyDataMapper> outlineMapper;
  outlineMapper->SetInputConnection(outline->GetOutputPort());

  vtkNew<vtkActor> outlineActor;
  outlineActor->SetMapper(outlineMapper);

  // Render it all
  vtkNew<vtkRenderer> ren;
  ren->AddActor(actor);
  ren->AddActor(featsActor);
  ren->AddActor(outlineActor);

  vtkNew<vtkRenderWindow> renWin;
  renWin->SetSize(400, 400);
  renWin->AddRenderer(ren);

  vtkNew<vtkRenderWindowInteractor> iren;
  iren->SetRenderWindow(renWin);

  ren->ResetCamera();
  renWin->Render();

  int retVal = vtkRegressionTestImage(renWin);
  if (retVal == vtkRegressionTester::DO_INTERACTOR)
  {
    iren->Start();
  }
  return !retVal;
}
