// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkVoronoiHull.h"

#include "vtkCellArray.h"
#include "vtkMath.h"
#include "vtkPointData.h"
#include "vtkPolyData.h"
#include "vtkTriangle.h"

VTK_ABI_NAMESPACE_BEGIN

namespace // anonymous
{
//======= Some convenience methods.
// Evaluate the 3D plane equation for a given point x. Normal n is expected
// to be a unit normal to the plane; o is a plane origin (i.e., point on
// the plane).
double EvaluatePlane(double x[3], double o[3], double n[3])
{
  return (((x[0] - o[0]) * n[0]) + ((x[1] - o[1]) * n[1]) + ((x[2] - o[2]) * n[2]));
}

} // anonymous namespace

//------------------------------------------------------------------------------
void vtkVoronoiHull::
Initialize(vtkIdType genPtId, const double genPt[3], double bds[6])
{
  // Empty out the points and faces
  this->Clear();

  // Update the generating point position and id.
  this->PtId = genPtId;
  this->X[0] = genPt[0];
  this->X[1] = genPt[1];
  this->X[2] = genPt[2];

  // Add the eight points of the initial bounding polyhedron (box).
  this->AddNewPoint(bds[0], bds[2], bds[4]); // point 0
  this->AddNewPoint(bds[1], bds[2], bds[4]); // point 1
  this->AddNewPoint(bds[0], bds[3], bds[4]); // point 2
  this->AddNewPoint(bds[1], bds[3], bds[4]); // point 3
  this->AddNewPoint(bds[0], bds[2], bds[5]); // point 4
  this->AddNewPoint(bds[1], bds[2], bds[5]); // point 5
  this->AddNewPoint(bds[0], bds[3], bds[5]); // point 6
  this->AddNewPoint(bds[1], bds[3], bds[5]); // point 7

  // Add the six outside faces of the initial boundng polyhedron
  // (box). Note that the "neighboring" points are outside of the bounding
  // box (indicated by <0 values), representing the infinite space bounding
  // the Voroni cell.
  int faceId = this->AddNewFace(4, -1); // face 0 of the polyhedron, marked as -1
  vtkHullFace* face = this->GetFace(faceId);
  this->AddFacePoint(face,0);
  this->AddFacePoint(face,4);
  this->AddFacePoint(face,6);
  this->AddFacePoint(face,2);

  faceId = this->AddNewFace(4, -2); // face 1
  face = this->GetFace(faceId);
  this->AddFacePoint(face,1);
  this->AddFacePoint(face,3);
  this->AddFacePoint(face,7);
  this->AddFacePoint(face,5);

  faceId = this->AddNewFace(4, -3); // face 2
  face = this->GetFace(faceId);
  this->AddFacePoint(face,0);
  this->AddFacePoint(face,1);
  this->AddFacePoint(face,5);
  this->AddFacePoint(face,4);

  faceId = this->AddNewFace(4, -4); // face 3
  face = this->GetFace(faceId);
  this->AddFacePoint(face,2);
  this->AddFacePoint(face,6);
  this->AddFacePoint(face,7);
  this->AddFacePoint(face,3);

  faceId = this->AddNewFace(4, -5); // face 4
  face = this->GetFace(faceId);
  this->AddFacePoint(face,0);
  this->AddFacePoint(face,2);
  this->AddFacePoint(face,3);
  this->AddFacePoint(face,1);

  faceId = this->AddNewFace(4, -6); // face 5
  face = this->GetFace(faceId);
  this->AddFacePoint(face,4);
  this->AddFacePoint(face,5);
  this->AddFacePoint(face,7);
  this->AddFacePoint(face,6);

  // Now update the faces connected to the the eight initial points.
  this->SetPointFaces(0, 0, 2, 4);
  this->SetPointFaces(1, 1, 2, 4);
  this->SetPointFaces(2, 0, 3, 4);
  this->SetPointFaces(3, 1, 3, 4);
  this->SetPointFaces(4, 0, 2, 5);
  this->SetPointFaces(5, 1, 2, 5);
  this->SetPointFaces(6, 0, 3, 5);
  this->SetPointFaces(7, 1, 3, 5);

  // Keep track of the number of Clip() operations.
  this->NumClips = 0;

  // The initial tolerance is determined during the first half-space clip.
  // Here we indicate that the tolerance is uninitialized.
  this->Tol = this->Tol2 = (-1); // mark unset

  // This is used to prevent recomputing the circumflower unless
  // absolutely necessary.
  this->RecomputeCircumFlower = true;
  this->CircumFlower2 = VTK_FLOAT_MAX;
}

/**
 * Insert the next point neighboring point p_j. The method will return
 * true if the v_i is modified as a result of inserting the point. Otherwise
 * the v_i is not modified. Make sure that Initialize() has been invoked
 * prior to calling this method.
 */
bool vtkVoronoiHull::
Clip(vtkIdType neiPtId, const double neiPt[3])
{
  // Make sure the neighboring point is not topologically coincident.
  if ( neiPtId == this->PtId )
  {
    return false;
  }

  // Update the number of clips
  this->NumClips++;

  // Order the calculations to obtain the same result.
  double origin[3], normal[3];
  bool negate = false;
  if (neiPtId < this->PtId)
  {
    origin[0] = (neiPt[0] + this->X[0]) / 2.0;
    origin[1] = (neiPt[1] + this->X[1]) / 2.0;
    origin[2] = (neiPt[2] + this->X[2]) / 2.0;
    normal[0] = neiPt[0] - this->X[0];
    normal[1] = neiPt[1] - this->X[1];
    normal[2] = neiPt[2] - this->X[2];
  }
  else
  {
    origin[0] = (this->X[0] + neiPt[0]) / 2.0;
    origin[1] = (this->X[1] + neiPt[1]) / 2.0;
    origin[2] = (this->X[2] + neiPt[2]) / 2.0;
    normal[0] = this->X[0] - neiPt[0];
    normal[1] = this->X[1] - neiPt[1];
    normal[2] = this->X[2] - neiPt[2];
    negate = true;
  }

  // Make sure the neighboring point is not geometrically
  // coincident.
  double n = vtkMath::Normalize(normal);
  if ( n <= 0 )
  {
    return false;
  }

  // Flip the normal if necessary.
  if (negate)
  {
    normal[0] = (-normal[0]);
    normal[1] = (-normal[1]);
    normal[2] = (-normal[2]);
  }

  // Now perform the plane clipping / intersection operation.
  return this->IntersectWithPlane(origin, normal, neiPtId);
}

//------------------------------------------------------------------------------
bool vtkVoronoiHull::
IntersectWithPlane(double origin[3], double normal[3], vtkIdType neiPtId)
{
  // Check to see if a tolerance has been determined. The first clip plane
  // (i.e., the first time this method is invoked for the current
  // polyhedron) is defined by the closest point to the initial polyhedron,
  // so it is a good time to define the tolerance for this
  // polyhedron. Note, however, this means the tolerance is adaptive to
  // point spacing.
  if (this->Tol < 0)
  {
    double e = std::numeric_limits<double>::epsilon();
    this->Tol = 2 * e * sqrt(vtkMath::Distance2BetweenPoints(origin, this->X));
    this->Tol2 = this->Tol * this->Tol;
  }

  // Setup the processing of intersected points and faces.
  this->InProcessPoints.clear();
  this->InProcessFaces.clear();

  // Begin by evaluating all the polyhedron points against the plane.  If
  // all points are "inside" (<=0 based on the tolerance) then there is no
  // intersection. Also identify the points and faces that will be subsequently
  // processed.
  double val;
  bool intersection = false;
  for (int ptId=0; ptId < this->Points.size(); ++ptId)
  {
    vtkHullPoint& point = this->Points[ptId];
    if ( point.Status == Valid )
    {
      val = EvaluatePlane(point.X, origin, normal);
      val = ((-this->Tol <= val && val <= this->Tol) ? 0.0 : val);
      point.Val = val;
      if (val > 0)
      {
        intersection = true;
        this->InProcessPoints.AddPoint(ptId);
        this->InProcessFaces.AddFace(point.Faces[0],this->Faces);
        this->InProcessFaces.AddFace(point.Faces[1],this->Faces);
        this->InProcessFaces.AddFace(point.Faces[2],this->Faces);
      }
    } // only process valid points
  }
  if ( !intersection )
  {
    return false;
  }

  // An intersection has occurred. Prepare this polyhedron for further
  // processing. Initialize the array containing edge intersections.
  this->RecomputePetals = true; // if requested, petals will need recomputing
  this->InsertedEdgePoints.clear();

  // Process those faces which are connected to a clipped point.
  for ( auto& faceId : this->InProcessFaces )
  {
    vtkHullFace* face = this->GetFace(faceId);
    // There may be repeated entries in the InProcessFaces list. Skip a
    // face if already processed.
    if ( face->Status != InProcess )
    {
      continue;
    }

    int startIdx, numKeptPts;
    int numInts = this->EvaluateFace(face,startIdx,numKeptPts);
    if ( numInts <= 0 )
    {
      // All points of this face are outside
      this->DeleteFace(faceId);
    }
    else if ( numInts == 2 )
    {
      // Face is partially clipped, and the clip is convex
      this->RebuildFace(faceId,startIdx,numKeptPts);
      face->Status = Valid;
    }
    else
    {
      // Face has non-convex clip (numerical degeneracy)
      cout << "More than two edge intersections: " << numInts << "\n";
      vtkNew<vtkPolyData> pd;
      this->ProduceFacePolyData(pd,face);
    }
  } // for all candidate InProcess faces

  // Now build the new capping polygon from the edge / clipping plane
  // intersections.  All the intersection points must be circumferentially
  // ordered to create a final capping polygon. Fortunately, the polygon is
  // convex, so the ordering (i.e., assigning of loop index/order) can be
  // performed by counting the number of points on one side of the polygon
  // fan diagonals. (This cute method works well for small number of
  // vertices in the capping polygon--no sqrt nor atan functions, nor angle
  // sort. However, for large numbers of points, which is rare, the method
  // will not scale well and may require an alternative method.)

  // The number of vertices forming the capping polygon.
  int npts = this->InsertedEdgePoints.size();
  if (npts < 3)
  {
    cout << "Degenerate loop with: (" << this->PtId << "," << npts << ") verts\n";
    return true;
  }

  // The fan pivot point, assigned loop index 0. All diagonals across the
  // capping polygon start from the pivot point.
  this->InsertedEdgePoints[0].LoopIdx = 0;
  double* xO = this->Points[this->InsertedEdgePoints[0].Id].X;

  // Now create lines between the pivot point and other points in the
  // capping polygon. These lines define separation planes orthogonal to
  // the clipped polygon. By counting the number of points on one side of
  // the separation plane, we can assign a loop index value. Exit early
  // if we only have 3 points (a triangle), as the order is trivial (0,1,2).
  if (npts == 3)
  {
    this->InsertedEdgePoints[1].LoopIdx = 1;
    this->InsertedEdgePoints[2].LoopIdx = 2;
  }
  else
  {
    double xxO[3], sepN[3];
    for (vtkIdType i = 1; i < npts; ++i)
    {
      // Compute the separation plane.
      double* x = this->Points[this->InsertedEdgePoints[i].Id].X;
      xxO[0] = x[0] - xO[0];
      xxO[1] = x[1] - xO[1];
      xxO[2] = x[2] - xO[2];
      vtkMath::Cross(xxO, normal, sepN);

      // Now evaluate all other points against the separation plane. We
      // don't worry about normalizing the separation plane normal because
      // we just counting values >0.
      int idx = 1; // the index is one to begin with.
      for (int j = 1; j < npts; ++j)
      {
        if (i == j)
        {
          continue;
        }
        double* x = this->Points[this->InsertedEdgePoints[j].Id].X;
        if (EvaluatePlane(x, xO, sepN) > 0)
        {
          idx++;
        }
      } // point evaluation

      // Assign loop index
      this->InsertedEdgePoints[i].LoopIdx = idx;
    } // for all non-origin points forming the capping polygon.
  }   // more than 3 points in the face

  // Finally, create a new face (the capping polygon) with the points
  // inserted in the correct order (using the loop index).
  int newFaceId = this->AddNewFace(npts, neiPtId);
  vtkHullFace* newFace = this->GetFace(newFaceId);
  for (int i = 0; i < npts; ++i)
  {
    this->AddNthFacePoint(newFace, this->InsertedEdgePoints[i].LoopIdx, this->InsertedEdgePoints[i].Id);
    this->SetPointFaces(this->InsertedEdgePoints[i].Id, this->InsertedEdgePoints[i].Faces[0],
                        this->InsertedEdgePoints[i].Faces[1], newFaceId);
  }

  // Clean up, and delete the clipped points. The deletion process is deferred to the
  // end of the clipping process so we don't replace a point (memory recovery) while
  // in the middle of processing.
  for ( auto& ptId : this->InProcessPoints )
  {
    this->DeletePoint(ptId);
  }

  return true;
} // IntersectWithPlane

//------------------------------------------------------------------------------
int vtkVoronoiHull::
IntersectFaceEdge(int faceId, int p0, int p1)
{
  // See if a previous edge intersection has been found when processing
  // another face. Use direct linear search for small numbers of edge
  // points.
  int pid;
  bool found = false;
  vtkHullEdgeTuple et(p0, p1);
  if (this->InsertedEdgePoints.size() < 12)
  {
    for (auto& ep : this->InsertedEdgePoints)
    {
      if (ep == et)
      {
        pid = ep.Id;
        ep.Faces[1] = faceId; // this is the second face using the edge
        found = true;
        break;
      }
    }
  } // small set search
  else
  {
    // Use std::find for larger sets
    InsertedEdgePointsArray::iterator insItr =
      std::find(this->InsertedEdgePoints.begin(), this->InsertedEdgePoints.end(), et);
    if (insItr != this->InsertedEdgePoints.end())
    {
      pid = insItr->Id;
      insItr->Faces[1] =  faceId; // this is the second face using the edge
      found = true;
    }
  } // large edge intersection set search

  if (!found) // Intersect the edge and create a new point.
  {
    double x[3];
    double val0 = this->Points[p0].Val;
    double val1 = this->Points[p1].Val;
    double t = -val0 / (val1 - val0);
    x[0] = this->Points[p0].X[0] + t * (this->Points[p1].X[0] - this->Points[p0].X[0]);
    x[1] = this->Points[p0].X[1] + t * (this->Points[p1].X[1] - this->Points[p0].X[1]);
    x[2] = this->Points[p0].X[2] + t * (this->Points[p1].X[2] - this->Points[p0].X[2]);
    pid = this->AddNewPoint(x);
    this->InsertedEdgePoints.emplace_back(p0, p1);
    this->InsertedEdgePoints.back().Id = pid;
    this->InsertedEdgePoints.back().Faces[0] = faceId; // first face using this edge
  }

  return pid;
} // IntersectFaceEdge

//------------------------------------------------------------------------------
void vtkVoronoiHull::
RebuildFace(int faceId, int startIdx, int numKeptPts)
{
  // Modify this face's connectivity list (point ids) to include the two
  // new clipping intersection points, and include all interior
  // (non-clipped) points.
  vtkHullFace* face = this->GetFace(faceId);
  int npts = face->NumPts;
  this->FaceIdsBuffer.clear();

  // Intersect the first edge to create a new point.
  int p0 = this->GetFacePoint(face,startIdx);
  int ip = ((startIdx + 1) == npts ? 0 : (startIdx + 1));
  int p1 = this->GetFacePoint(face,ip);
  int pid = this->IntersectFaceEdge(faceId,p0,p1);
  this->FaceIdsBuffer.emplace_back(pid);

  // Add the existing interior points
  this->FaceIdsBuffer.emplace_back(p1);
  for (int i=2; i <= numKeptPts; ++i)
  {
    ip = (startIdx + i) % npts;
    p1 = this->GetFacePoint(face,ip);
    this->FaceIdsBuffer.emplace_back(p1);
  }

  // Intersect the second edge to create a new point.
  p0 = p1;
  ip = (startIdx + numKeptPts + 1) % npts;
  p1 = this->GetFacePoint(face,ip);
  pid = this->IntersectFaceEdge(faceId,p0,p1);
  this->FaceIdsBuffer.emplace_back(pid);

  // Copy the list of point ids from the face ids buffer into the current
  // face points ids.
  this->RebuildFacePoints(face,this->FaceIdsBuffer);
} // RebuildFace

//------------------------------------------------------------------------------
bool vtkVoronoiHull::
ShouldPruneFace(double area, vtkHullFace& face)
{
  // // Compute area by accumulating triangle areas in a fan pattern. If the
  // // accumulated area exceeds the input area, then break out as pruning is
  // // not needed.
  // double totalArea = 0.0;
  // double* p0 = this->Points[faceIds[0]].X;
  // double *p1, *p2;

  // for (int ptId = 1; ptId < numFacePts - 1; ++ptId)
  // {
  //   p1 = this->Points[faceIds[ptId]].X;
  //   p2 = this->Points[faceIds[ptId + 1]].X;

  //   totalArea += vtkTriangle::TriangleArea(p0, p1, p2);
  //   if (totalArea >= area)
  //   {
  //     return false;
  //   }
  // }
  return true;
} // ShouldPruneFace

// If pruning faces (and the associated spokes) is enabled, this method
// will collapse faces of near zero area (relative to the connecting
// spoke).  Return the number of faces pruned.
int vtkVoronoiHull::
PruneFaces(double pruneTol2, const double* inPts)
{
  // vtkIdType* faces = this->Faces.data();
  // vtkIdType neiPtId, *faceIds, numFacePts, ptId, offset = 0;
  // int numPrunes = 0;

  // for (int faceNum = 0; faceNum < this->NumFaces; ++faceNum)
  // {
  //   vtkIdType* face = faces + offset;
  //   numFacePts = face[0];
  //   if ((neiPtId = face[1]) >= 0)
  //   {
  //     faceIds = face + 2;

  //     // Compute the spoke length. Determine the area (ignore Pi)
  //     double spokeLen2 = vtkMath::Distance2BetweenPoints(this->X, inPts + 3 * neiPtId);
  //     double area = pruneTol2 * spokeLen2;

  //     if (this->ShouldPruneFace(area, numFacePts, faceIds))
  //     {
  //       numPrunes++;
  //     }
  //   }

  //   offset += (numFacePts + 2);
  // }
  // return numPrunes;
  return 0;
} // PruneFaces

//------------------------------------------------------------------------------
void vtkVoronoiHull::
ProduceFacePolyData(vtkPolyData* pd, vtkHullFace* face)
{
  // Grab some face information
  int npts = face->NumPts;

  // We'll produce a single (face) polygon, points, and scalars from
  // the current evaluation of the clip plane.

  // Produce the points
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(npts);
  for (int i=0; i<npts; ++i)
  {
    int ptId = this->GetFacePoint(face,i);
    auto& pitr = this->Points[ptId];
    points->SetPoint(i,pitr.X);
  }

  // Produce the scalars
  vtkNew<vtkDoubleArray> faceVals;
  faceVals->SetNumberOfTuples(npts);
  for (int i=0; i<npts; ++i)
  {
    int ptId = this->GetFacePoint(face,i);
    auto& pitr = this->Points[ptId];
    faceVals->SetTuple1(i,pitr.Val);
  }

  // Produce the face
  vtkNew<vtkCellArray> faces;
  faces->InsertNextCell(npts);
  for (auto i=0; i < npts; ++i)
  {
    faces->InsertCellPoint(i);
  }

  pd->SetPoints(points);
  pd->SetPolys(faces);
  pd->GetPointData()->SetScalars(faceVals);
} // ProduceFacePolyData

//------------------------------------------------------------------------------
void vtkVoronoiHull::
ProducePolyData(vtkPolyData* pd)
{
  // Produce the points
  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(this->NumPts);
  for (auto &pitr : this->Points)
  {
    if ( pitr.Status == Valid )
    {
      points->SetPoint(pitr.PtMap,pitr.X);
    }
  }
  assert (points->GetNumberOfPoints() == this->NumPts);

  // Produce the faces
  vtkNew<vtkCellArray> faces;
  for (auto &fitr : this->Faces)
  {
    if ( fitr.Status == Valid )
    {
      faces->InsertNextCell(fitr.NumPts);
      for (auto i=0; i < fitr.NumPts; ++i)
      {
        vtkIdType pid = this->GetFacePoint(&fitr,i);
        faces->InsertCellPoint(this->Points[pid].PtMap);
      }
    }
  }
  assert (faces->GetNumberOfCells() == this->NumFaces);

  pd->SetPoints(points);
  pd->SetPolys(faces);
} // ProducePolyData

VTK_ABI_NAMESPACE_END
