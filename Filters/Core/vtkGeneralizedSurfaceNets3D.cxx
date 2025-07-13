/*=========================================================================

  Program:   Visualization Toolkit
  Module:    vtkGeneralizedSurfaceNets3D.cxx

  Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
  All rights reserved.
  See Copyright.txt or http://www.kitware.com/Copyright.htm for details.

     This software is distributed WITHOUT ANY WARRANTY; without even
     the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
     PURPOSE.  See the above copyright notice for more information.

=========================================================================*/
#include "vtkGeneralizedSurfaceNets3D.h"

#include "vtkCellArray.h"
#include "vtkCellData.h"
#include "vtkCellArrayIterator.h"
#include "vtkDoubleArray.h"
#include "vtkIdTypeArray.h"
#include "vtkInformation.h"
#include "vtkInformationVector.h"
#include "vtkLabelMapLookup.h"
#include "vtkLocatorInterface.h"
#include "vtkMath.h"
#include "vtkObjectFactory.h"
#include "vtkPlane.h"
#include "vtkPointData.h"
#include "vtkPointSet.h"
#include "vtkPolyData.h"
#include "vtkSMPThreadLocalObject.h"
#include "vtkSMPTools.h"
#include "vtkStaticPointLocator.h"
#include "vtkTimerLog.h"
#include "vtkUnstructuredGrid.h"

#include <stack>
#include <vector>

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkGeneralizedSurfaceNets3D);

namespace // anonymous
{

//======= Some generic helper functions

// If necessary, convert input labels/region ids/scalars to signed int.
vtkSmartPointer<vtkIntArray> ConvertRegionLabels(vtkDataArray* inScalars)
{
  vtkNew<vtkIntArray> rIds;
  rIds->SetNumberOfTuples(inScalars->GetNumberOfTuples());
  rIds->DeepCopy(inScalars);

  return rIds;
}

//======= These structs and methods are for topologically merging points.

// The struct TopoCoord is the coordinate of a Voronoi hull vertex/point
// represented in terms of a 4-tuple: the four neighboring Voronoi generators
// which produce the hull vertex. The components of the 4-tuple are sorted in
// ascending order. It just so happens that due to the dual relationship of
// Voronoi and Delaunay, the TopoCoord is a tetrahedron, and the x-y-z point
// corresponding to the vertex/point position is the circumcenter of the
// tetrahedron.
struct TopoCoord
{
  // Four points defining a topological coord tuple / Delaunay tet. std::array
  // has some nice properties including being easily sortable.
  std::array<vtkIdType, 4> Ids;

  // Various flavors of constructors
  TopoCoord()
    : Ids{ 0 }
  {
  }
  // Define with the four point generators: the three generators producing
  // the hull vertex, plus the current polyhedron point generator.
  TopoCoord(vtkIdType p0, vtkIdType p1, vtkIdType p2, vtkIdType ptId)
    : Ids{ p0, p1, p2, ptId }
  {
    std::sort(this->Ids.data(), this->Ids.data() + this->Ids.size());
  }

  // Copy constructor assumes that tuple ids are already sorted.
  TopoCoord(const TopoCoord& tt) { this->Ids = tt.Ids; }

  //  Operator< used to support a subsequent sort operation (used for uniquely
  // identifying and producing a Delaunay tetrahedron).
  bool operator<(const TopoCoord& tuple) const { return this->Ids < tuple.Ids; }
}; // TopoCoord

// The MergeTuple is used to keep track of the hull vertices that produce
// a corresponding TopoCoord. All hull vertices with the same TopoCoord are
// coincident.
struct MergeTuple : public TopoCoord
{
  vtkIdType HullVId; // the id of the hull vertex that produced this tuple

  MergeTuple()
    : HullVId(-1)
  {
  }
  bool operator!=(const MergeTuple& mt) const { return (this->Ids != mt.Ids); }
}; // MergeTuple

//======= These structs and methods are for creating and clipping polyhedron
//------------------------------------------------------------------------------
// Internal data structures and methods to generate 3D Voronoi
// tessellations. The filter operates by performing polyhedral clipping by
// processing only neighborhood points falling within a distance measure (the
// Voronoi flower).  The clipping operation is done independently in each
// thread, and then composited together to produce the filter output.
//

// Plane cuts result in the deletion, modification, and addition of points
// and faces. The status label keeps track of the state of the points and
// faces that compose the polyhedron.
enum ProcessingStatus
{
  Deleted = 0,
  Valid   = 1,
  InProcess = 2
};

// Represent a point of the Voronoi polyhedron. This includes the position,
// the evaluated value against the current cutting plane, and radius**2 of
// the distance of the point to the generating point (i.e., the Voronoi petal
// radius**2).  Note: the id of the point is implicitly known from its
// position in the PointsArray. The Faces[3] are the three faces (defined by
// the three nearby point generators) whose separation planes intersect to
// produce the point. If more than three faces meet at the point then the
// point is degenerate.
struct VPoint
{
  double X[3]; // position
  double Val;  // evaluated value against a half-space clipping plane
  double R2;   // Voronoi petal radius
  int PtMap;   // renumber points that are actually used by valid faces
  int Faces[3];// the three faces defining this point
  int Status;  // the status of the point

  // methods to define new point
  VPoint(double x, double y, double z)
    : X{ x, y, z }
    , Val(0)
    , R2(0.0)
    , PtMap(-1)
    , Faces{ -1, -1, -1 }
    , Status(Valid)
  {
  }
  VPoint(double x[3])
    : X{ x[0], x[1], x[2] }
    , Val(0)
    , R2(0.0)
    , PtMap(-1)
    , Faces{ -1, -1, -1 }
    , Status(Valid)
  {
  }

  // Replace a deleted point with a new point.
  void Replace(double x, double y, double z)
  {
    this->X[0] = x;
    this->X[1] = y;
    this->X[2] = z;
    this->Faces[0] = -1;
    this->Faces[1] = -1;
    this->Faces[2] = -1;
    this->PtMap = (-1);
    this->Status = Valid;
  }
}; // VPoint

// Keep track of the faces composing the polyhedron.
struct VFace
{
  vtkIdType NeiId;  // the neighboring generator point that produced this face
  int NumPts;       // the number of point ids defining this face
  int Points;       // the offset into FacePoints listing the point ids of this face
  int AllocSize;    // the number of slots allocated for the Points
  int InsertPos;    // the position to add a new point in the Points array
  int Status;       // the status of this face

  // Construct a polyhedron face
  VFace(vtkIdType neiId)
    : NeiId(neiId)
    , AllocSize(0)
    , NumPts(0)
    , Points(-1)
    , Status(Valid)
  {
  }

  // Replace a deleted face with a new face. Allocated memory for point ids is
  // untouched.
  void Replace(vtkIdType neiPtId)
  {
    this->NeiId = neiPtId;
    this->Status = Valid;
  }
}; // VFace

// Represent a polyhedral edge intersected by the current cutting plane.  The
// edge tuple (the edge's two end points) plus the id of the point of
// intersection, and the two faces intersecting the edge, are retained. The
// edge tuple assumes that the two vertex end points are ordered v0 < v1.
//
// Note that after intersection with the cutting plane, the list of EdgeTuple
// intersection points form a new face. However, the intersection points must
// be sorted around the perimeter of the face, hence determining the loop
// index which represents an ordering of points around the face. The loop
// index is computed by defining a coordinate system from the trim plane
// normal, and the fan of diagonals connecting the points of the face loop.
// This can be used to create new planes that cut the loop into pieces. By
// counting the number of points on either side of these each plane, a loop
// index can be determined.
struct EdgeTuple
{
  vtkIdType V0;       // min edge vertex id
  vtkIdType V1;       // max edge vertex id
  vtkIdType Id;       // point id of inserted point
  vtkIdType LoopIdx;  // order of the point around the new face.
  vtkIdType Faces[2]; // the two faces using the edge.

  EdgeTuple(vtkIdType v0, vtkIdType v1)
    : V0(v0)
    , V1(v1)
    , Id(-1)
    , LoopIdx(-1)
    , Faces{ -1, -1 }
  {
    if (this->V0 > this->V1)
    {
      std::swap(this->V0, this->V1);
    }
  }
  bool operator==(const EdgeTuple& et) const { return this->V0 == et.V0 && this->V1 == et.V1; }
  bool operator!=(const EdgeTuple& et) const { return this->V0 != et.V0 || this->V1 != et.V1; }
  bool IsEdge(vtkIdType v0, vtkIdType v1) const
  {
    if (v0 < v1) // ordered properly
    {
      return (this->V0 == v0 && this->V1 == v1);
    }
    else // swap comparison required
    {
      return (this->V0 == v1 && this->V1 == v0);
    }
  }
}; //EdgeTuple

using PointsArray = std::vector<VPoint>; // the polyhedral points (and associated attributes)
using FaceArray = std::vector<VFace>; // a list of polyhedral faces
using FacePointsArray = std::vector<int>; // the list of points (by id) defining the faces
using FaceScratchArray = std::vector<int>; // temporary face point ids array
using InsertedEdgePointsArray = std::vector<EdgeTuple>; // collect edge intersection points

// Keep track of points and faces currently being operated on.
// list of points (by id) that require processing
struct PointProcessingArray : public std::vector<int>
{
  void AddPoint(int ptId) {this->emplace_back(ptId);}
};
// list of faces (by id) that require processing
struct FaceProcessingArray : public std::vector<int>
{
  void AddFace(int faceId, FaceArray& faces)
  {
    this->emplace_back(faceId);
    faces[faceId].Status = InProcess;
  }
};

// Information about the output polyhedral faces. This is used to keep track
// of the output size etc. when processing the Voronoi input points.
struct SurfaceInformation
{
  // Initially these are "number of.." that are transformed to offsets
  // via a subsequent prefix sum operation.
  vtkIdType NumPts;   // number of point produced
  vtkIdType NumPrims; // number of primitives (lines or polys) produced
  vtkIdType ConnSize; // size of face connectivity array
  SurfaceInformation()
    : NumPts(0)
    , NumPrims(0)
    , ConnSize(0)
  {
  }
  // Operator += provides support for prefix sum
  SurfaceInformation& operator+=(const SurfaceInformation& info)
  {
    this->NumPts += info.NumPts;
    this->NumPrims += info.NumPrims;
    this->ConnSize += info.ConnSize;
    return *this;
  }
};
using SurfaceInformationType = std::vector<SurfaceInformation>;

//======= These structs and methods are for creating the processing the
//======= adjacency graph / wheel and spokes data structure.

// The adjacency graph is composed of spokes and wheels.  Spokes are used to
// track connecting edges between generating points (i.e., a connected edge,
// or spoke, connects two generating Voronoi points that produce a clipping
// half-space). A list of spokes forms a wheel. (Note in 2D, the spokes are
// sorted around each generating point in CCW order.) Each spoke corresponds
// to a Voronoi hull face (3D) or tile edge (2D).  The spoke and wheel edge
// data structure can be used to optionally validate the topology, and
// ultimately generate output (such as a surface net, or a Delaunay
// tetrahedralization, as requested). Note that the Wheels array is
// essentially an offset into the array of spokes, indicating the beginning
// of a group of n spokes that forms the wheel.
//
// Each spoke may be classified differently. The classification takes into
// account the point ids on each end of the spoke and the order/direction in
// which the two end points occur, and the scalar region ids associated with
// the spoke's two end points. In this classification process, a spoke is
// described by its two end points (ptId,neiId), and the scalar region ids
// (p,n). The classification is as follows. (Note that ptId is always
// ptId >= 0, and p always >= 0 -- meaning only valid labeled points
// are processed.):
// + neiId < 0 || n < 0 : BOUNDARY_CAP (e.g., Voronoi domain boundary)
// + ptId < neiId && p != n : REGION_BOUNDARY (produces surface net primitive)
// + all other spokes are classified SKIP_SPOKE
//
struct Spoke
{
  vtkIdType NeiId;              // Id of the wheel that the spoke is connected to (wheelId,Id)
  unsigned char Classification; // Indicate the classification of this spoke
  enum SpokeClass
  {
    SKIP_SPOKE = 0,
    REGION_BOUNDARY = 1,
    BOUNDARY_CAP = 2,
  };
  Spoke()
    : NeiId(-1)
    , Classification(SKIP_SPOKE)
  {
  }
  Spoke(vtkIdType neiId, unsigned char classification)
    : NeiId(neiId)
    , Classification(classification)
  {
  }
};

// Typedefs related to edge spoke structure. Note that the WheelsType vector
// is used to keep track of the number of spokes in a Voronoi hull, as well
// as the number of faces in the Voronoi hull (due to dual property, there is
// a one-to-one correspondance between spoke and a hull face).
using WheelsType = std::vector<vtkIdType>;
using SpokeType = std::vector<Spoke>;

// Accumulate local points and cells produced by each thread. Later this
// information may be combined to produce filter output.
struct HullVertex
{
  double X[3];
  HullVertex(double x, double y, double z)
    : X{ x, y, z }
  {
  }
  HullVertex(const double x[3])
    : X{ x[0], x[1], x[2] }
  {
  }
};

// Used to collect thread local output. Note that the CellConnType is a
// frankenstein list of vtkIdType, with format (numPrimPts, backfaceId, p0, p1,
// ... numPrimPts, backfaceId, p0, p1, ...).  The backfaceId is the region id
// on the other side of the face used to generate the 2-tuple cell scalars.
using HullVertexType = std::vector<HullVertex>;
using TopoCoordType = std::vector<TopoCoord>;
using CellConnType = std::vector<vtkIdType>;
using MergeTupleType = std::vector<MergeTuple>;     // support point merging/smoothing
using MergeTupleOffsets = std::vector<vtkIdType>;   // offsets into merged tuples
using MergeMapType = std::vector<vtkIdType>;        // maps point ids
using SmoothPointType = std::vector<unsigned char>; // type of points for smoothing
using PtsWrittenFlags = std::vector<unsigned char>; // track writing merged points

// ========== These helper functions are created to break cyclic dependencies
// ========== between classes.

// Helper function: Given an input point id, return the offset into the spokes
// array.
vtkIdType GetWheelOffset(const WheelsType& offsets, vtkIdType id)
{
  return offsets[id];
}

// Helper function: Given an input point id (or hull id, since there is a
// hull produced for each point), return the number of spokes defining the hull
// polyhedron (i.e., equivalent to the number of polyhedron faces).
vtkIdType GetNumberOfSpokes(const WheelsType& offsets, vtkIdType id)
{
  return (offsets[id + 1] - offsets[id]);
}

// Helper function: Given an input point id (or hull id, since there is a
// hull produced from each input point), return a list of spokes for this
// hull.
const Spoke* GetWheelSpokes(
  const WheelsType& wheels, const SpokeType& spokes, vtkIdType ptId, vtkIdType& numSpokes)
{
  numSpokes = (wheels[ptId + 1] - wheels[ptId]);
  return (spokes.data() + GetWheelOffset(wheels, ptId));
}

// A homebrew stack with a preferred API. It is used to keep track of
// points and faces that have been deleted and can be overwritten by
// the addition of a new point or face.
struct DeletionStack
{
  std::vector<int> Stack;
  DeletionStack() { this->Stack.reserve(256); }
  void Push(int id) { this->Stack.emplace_back(id); }
  int Pop()
  {
    int id = this->Stack.back();
    this->Stack.pop_back();
    return id;
  }
  bool IsEmpty() { return (this->Stack.size() <= 0); }
  void Clear() { this->Stack.clear(); }
  void Reserve(int sze) { this->Stack.reserve(sze); }
}; // DeletionStack

// Create the core polyhedron class. This class does the actual work of
// building and operating on the 3D Voronoi polyhedron cell. It presumes that
// it is convex, and intersection operations are performed against infinite
// clipping planes.
//
// Note that the key functionality of this class is supporting the
// IntersectWithPlane() method (half-space clipping). It is presumed that the
// number of clip operations is small (on the order of
// hundreds). Consequently, this class uses a simple data structure where
// faces list the points that define them, and points list the faces that
// created them (via half-space clipping). Further, since the clipping
// operation can dynamically delete and create new points and faces, a memory
// pool-like implementation allows data to be allocated from (and returned
// to) internal buffers. Since it is assumed that an VPolyhedron will be used
// multiple times, a new use of VPolyhedron simply clears the buffers and the
// class is reset to an initial state -- this avoids expensive new/delete
// invocations. (Note: a side effect of the internal memory buffers is that
// some data may be marked invalid, and should be skipped when processing the
// polyhedron.)
struct VPolyhedron
{
  // Information used to define the polyhedron- its generating point id and
  // position, plus region classification. Degenerate faces (i.e., those having
  // ~zero area) can be deleted.
  vtkIdType PtId;         // Generating point id
  double X[3];            // Generating point position
  vtkIntArray* RegionIds; // Region information for classification

  // These represent the constructed polyhedron.
  vtkIdType NumPts;                           // The number of valid points in the points array
  PointsArray Points;                         // Array of points defining this polyhedron
  vtkIdType NumFaces;                         // The number of valid faces in the faces array
  FaceArray Faces;                            // A list of faces forming this polyhedron
  FacePointsArray FacePoints;                 // Point ids used to define faces
  int MIN_POINTIDS_ALLOC = 10;                // Minimum buffer allocation for face point ids

  // Keep track of deleted points and faces so their memory can be reused. This acts as a
  // sort of poor person's memory pool.
  DeletionStack DeletedPoints;
  DeletionStack DeletedFaces;

  // Used to process and track faces and points affected by a plane clip operation.
  PointProcessingArray InProcessPoints; // Points affected by current clip operation
  FaceProcessingArray InProcessFaces;   // Faces affected by current clip operation
  InsertedEdgePointsArray InsertedEdgePoints; // New points generated on intersected edges
  FaceScratchArray FaceIdsBuffer; // An internal buffer used to rebuild faces after clipping

  // These tolerances are for managing degeneracies.
  double Tol;
  double Tol2;

  // Indicate whether the circumflower needs recomputing, and
  // keep track of the current circumflower.
  bool RecomputeCircumFlower;
  double CircumFlower2;

  // After instantiation, make sure to initialize the polyhedron with
  // Initialize().
  VPolyhedron()
    : PtId(-1)
    , X{ 0, 0, 0 }
    , RecomputeCircumFlower(true)
    , CircumFlower2(0.0)
  {
    // Preallocate some space
    this->Points.reserve(256);
    this->Faces.reserve(256);
    this->FacePoints.reserve(2048);
    this->InProcessPoints.reserve(256);
    this->InProcessFaces.reserve(256);
    this->DeletedPoints.Reserve(256);
    this->DeletedFaces.Reserve(256);
  }

  // Empty out the polyhedron: clear memory but leave allocation
  // intact.
  void Clear()
  {
    this->NumPts = 0;
    this->Points.clear();
    this->NumFaces = 0;
    this->Faces.clear();
    this->FacePoints.clear();
    this->DeletedPoints.Clear();
    this->DeletedFaces.Clear();
  }

  // Create the initial Voronoi polyhedron based on the given
  // bounding box (xMin,xMax,yMin,yMax,zMin,zMax). This creates
  // eight points and six faces. Also initialize the associated
  // data structures and parameters in preparation for clipping.
  void Initialize(vtkIdType genPtId, const double genPt[3], double bds[6])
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
    VFace* face = this->GetFace(faceId);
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

    // The initial tolerance is determined during the first half-space clip.
    // Here we indicate that the tolerance is uninitialized.
    this->Tol = this->Tol2 = (-1); // mark unset

    // This is used to prevent recomputing the circumflower unless
    // absolutely necessary.
    this->RecomputeCircumFlower = true;
    this->CircumFlower2 = VTK_FLOAT_MAX;
  }

  // Add a new point to this polyhedron. It also computes the Voronoi
  // flower petal radius, and returns its implicit point id (i..e., location
  // in the points array).
  vtkIdType AddNewPoint(double x, double y, double z)
  {
    vtkIdType id;
    // If there are no empty slots in the points array, then allocate a new point.
    if ( this->DeletedPoints.IsEmpty() )
    {
      id = this->Points.size();
      this->Points.emplace_back(VPoint(x, y, z));
      this->Points.back().R2 = vtkMath::Distance2BetweenPoints(this->Points.back().X, this->X);
    }
    else //otherwise, replace a previously deleted point and reuse its memory.
    {
      id = this->DeletedPoints.Pop();
      this->Points[id].Replace(x,y,z);
      this->Points[id].R2 = vtkMath::Distance2BetweenPoints(this->Points[id].X, this->X);
    }

    this->NumPts++;
    return id;
  }
  vtkIdType AddNewPoint(double x[3]) { return this->AddNewPoint(x[0], x[1], x[2]); }

  // Delete a point from the polyhedron
  void DeletePoint(vtkIdType ptId)
  {
    // The circumflower may need recomputing.
    if ( (4*this->Points[ptId].R2) >= this->CircumFlower2 )
    {
      this->RecomputeCircumFlower = true;
    }

    this->DeletedPoints.Push(ptId);
    this->Points[ptId].Status = Deleted;
    this->NumPts--;
  }

  // Allocate (or reuse space) for the face point ids list.
  void AllocatePointIds(int npts, VFace& face)
  {
    face.NumPts = npts;
    face.InsertPos = 0;

    // See if allocation is necessary. Otherwise use previous.
    if ( npts > face.AllocSize )
    {
      int size = ( npts > MIN_POINTIDS_ALLOC ? npts : MIN_POINTIDS_ALLOC);
      vtkIdType offset = this->FacePoints.size();
      this->FacePoints.insert(this->FacePoints.end(),size,(-1));
      face.AllocSize = size;
      face.Points = offset;
    }
  }

  // Each point of the polyhedron is created by the intersection of three
  // or more half-space clipping planes (planes defined by neighboring point
  // generators). Note that in degenerate situations, more than three faces
  // may join at a point, in which case a special value indicates a
  // degenerate point.
  // Specify the three faces (via face id) which produced the given point.
  void SetPointFaces(vtkIdType pId, vtkIdType f0, vtkIdType f1, vtkIdType f2)
  {
    this->Points[pId].Faces[0] = f0;
    this->Points[pId].Faces[1] = f1;
    this->Points[pId].Faces[2] = f2;
  }

  // Add a new face to the list of polyhedron faces. Provide the number of
  // faces defining the face, plus the associated neighbor point id which
  // generates the Voronoi face. Return a face id so that the face can be
  // further updated is necessary (e.g., update the number of points and
  // point ids).
  int AddNewFace(vtkIdType npts, vtkIdType neiPtId)
  {
    vtkIdType id;
    // If there are no empty slots in the faces array, than allocate a new face.
    if ( this->DeletedFaces.IsEmpty() )
    {
      id = this->Faces.size();
      this->Faces.emplace_back(VFace(neiPtId));
      this->AllocatePointIds(npts,this->Faces.back());
    }
    else
    {
      id = this->DeletedFaces.Pop();
      this->Faces[id].Replace(neiPtId);
      this->AllocatePointIds(npts,this->Faces[id]);
    }

    this->NumFaces++;
    return id;
  }

  // Return a pointer to the face indicated by faceId.
  VFace* GetFace(int faceId)
  {
    return &(this->Faces[faceId]);
  }

  // Add a point id defining the current face. This method is called
  // after AddNewFace().
  void AddFacePoint(VFace* face, vtkIdType ptId)
  {
    this->FacePoints[face->Points + face->InsertPos++] = ptId;
  }

  // Add the nth point id defining the current face. This method is called
  // after AddNewFace().
  void AddNthFacePoint(VFace* face, int idx, vtkIdType ptId)
  {
    this->FacePoints[face->Points + idx] = ptId;
  }

  // Return the nth point id defining the current face.
  int GetFacePoint(VFace* face, int ptNum)
  {
    return this->FacePoints[face->Points + ptNum];
  }

  // Replace the point ids of the specified face with a new set of ids.  This
  // rebuilds the face. The reason that we rebuild in-place versus creating a
  // new face is that we don't want to change the face id (since the Points
  // refer to faces by id).
  void RebuildFacePoints(VFace* face, FaceScratchArray& idsBuffer)
  {
    // Make sure space has been allocated for rebuilt point ids.
    int npts = idsBuffer.size();
    if ( npts > face->AllocSize )
    {
      // Need to realloc space for point ids.
      this->AllocatePointIds(npts,*face);
    }

    // Copy buffer into face point ids.
    for ( face->InsertPos=0; face->InsertPos < npts; ++face->InsertPos )
    {
      this->FacePoints[face->Points + face->InsertPos] = idsBuffer[face->InsertPos];
    }
    face->NumPts = npts;
  }

  // After a face clipping operation, characterize the face, and provide
  // information for subsequent processing. The method returns the number of
  // edge intersections; i.e.returns ==0 if the face should be deleted (all
  // points outside of the clip plane); returns ==2 if a convex clip is to be
  // performed; and >2 if a degenerate, non-convex clip is identified. In
  // most situations, convex clips are performed, and the method arguments
  // startIdx and numKeptPts are returned (identifying the points of the face
  // which are interior to the clip). When a non-convex clip is identified,
  // special treatment is necessary to address numerical degeneracies. (Note:
  // faces are never entirely inside the clip half space because they have
  // been tagged as InProcess, meaning they are attached to an outside
  // point.)
  int EvaluateFace(VFace* face, int& startIdx, int& numKeptPts)
  {
    startIdx = numKeptPts = 0;
    int npts=face->NumPts, numEdgeInts=0;
    int i, ip, p0, p1;
    double val0, val1;

    for ( int i=0; i < npts; ++i )
    {
      p0 = this->GetFacePoint(face,i);
      ip = ((i + 1) == npts ? 0 : (i + 1));
      p1 = this->GetFacePoint(face,ip);

      val0 = this->Points[p0].Val;
      val1 = this->Points[p1].Val;

      if ( val0 <= 0.0 )
      {
        numKeptPts++;
      }

      if (val0 > 0 && val1 <= 0)
      {
        numEdgeInts++;
        startIdx = i;
      }
      else if (val0 <= 0 && val1 > 0)
      {
        numEdgeInts++;
      }
    }

    return numEdgeInts;
  }

  // Delete a face from the polyhedron. To avoid memory thrashing (i.e.,
  // avoid new/delete), the face is simply marked deleted, and the deleted
  // face (and associated memory) will be reused in the future.
  void DeleteFace(int faceId)
  {
    this->DeletedFaces.Push(faceId);
    this->Faces[faceId].Status = Deleted;
    this->NumFaces--;
  }

  // Given two point ids that form the edge of a polyhedron face, intersect
  // the edge to produce a new intersection point. The id of the intersection
  // point is returned.
  int IntersectFaceEdge(int faceId, int p0, int p1)
  {
    // See if a previous edge intersection has been found when processing
    // another face. Use direct linear search for small numbers of edge
    // points.
    int pid;
    bool found = false;
    EdgeTuple et(p0, p1);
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
  } //IntersectFaceEdge

  // Rebuild a convex, intersected face after a clipping operation. The
  // parameters startIdx and numKeptPts define a portion of the face loop
  // (i.e., the points that form the face) that, together with the two new
  // clip points, form the rebuilt, modified face. This method should only
  // be invoked on convex faces with exactly two edge intersections.
  void RebuildFace(int faceId, int startIdx, int numKeptPts)
  {
    // Modify this face's connectivity list (point ids) to include the two
    // new clipping intersection points, and include all interior
    // (non-clipped) points.
    VFace* face = this->GetFace(faceId);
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
  }

  // Evaluate the 3D plane equation for a given point x. Normal n is expected
  // to be a unit normal to the plane; o is a plane origin (i.e., point on
  // the plane).
  double EvaluatePlane(double x[3], double o[3], double n[3])
  {
    return (((x[0] - o[0]) * n[0]) + ((x[1] - o[1]) * n[1]) + ((x[2] - o[2]) * n[2]));
  }

  // Intersect this Voronoi polyhedron with the plane defined by an origin
  // and unit normal. The Voronoi neighbor point id associated with this
  // plane must also be provided. The result of the operation is placed
  // into a new Voronoi polyhedron.
  bool IntersectWithPlane(double origin[3], double normal[3], vtkIdType neiPtId)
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
      this->Tol = 10 * e * sqrt(vtkMath::Distance2BetweenPoints(origin, this->X));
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
      VPoint& point = this->Points[ptId];
      if ( point.Status == Valid )
      {
        val = this->EvaluatePlane(point.X, origin, normal);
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
    this->InsertedEdgePoints.clear();

    // Process those faces which are connected to a clipped point.
    for ( auto& faceId : this->InProcessFaces )
    {
      VFace* face = this->GetFace(faceId);
      // There may be repeats in the InProcessFaces list. Skip a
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
          if (this->EvaluatePlane(x, xO, sepN) > 0)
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
    VFace* newFace = this->GetFace(newFaceId);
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
  }

  // Renumber (i.e., map via PtMap) points so that their ids are contiguous with no
  // gaps between ids.
  void MapPoints()
  {
    // Renumber the output points. Note that associated Faces should use the
    // PtMap id to ensure the the point connectivity ids are contiguous.
    vtkIdType id = 0;
    for (auto &pitr : this->Points)
    {
      if ( pitr.Status == Valid )
      {
        pitr.PtMap = id++;
      }
    }
  }

  // Produce a vtkPolyData from the current polyhedron. This is for debugging
  // purposes. This method assumes that MapPoints() has been called.
  void ProduceFacePolyData(vtkPolyData* pd, VFace* face)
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
  }

  // Produce a vtkPolyData from the current polyhedron. This is for debugging.
  // This method assumes that MapPoints() has been called.
  void ProducePolyData(vtkPolyData* pd)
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
  }

  // See VHull documentation.
  const Spoke* AddAdjacencyInformation(vtkIdType ptId, WheelsType& wheels, SpokeType& spokes,
    int& numSpokes, vtkLabelMapLookup<int>* lMap, int bCapping)
  {
    // Keep track of the starting position at which
    // spokes may be added.
    vtkIdType startPos = spokes.size();

    // Recall that we are processing only valid labels
    int labelVal = this->RegionIds->GetValue(ptId);
    numSpokes = 0;

    // Loop over all valid faces
    for ( auto& fitr : this->Faces )
    {
      if ( fitr.Status == Valid )
      {
        vtkIdType npts = fitr.NumPts;
        vtkIdType neiId = fitr.NeiId;

        // Classify the spoke - this information is very useful for later
        // processing, e.g., identifying face primitives to output.
        // Recall that (ptId,labelVal) are a defined, non-negative label.
        unsigned char spokeClass = Spoke::SKIP_SPOKE;
        if ( neiId < 0)
        {
          if ( bCapping )
          {
            spokeClass = Spoke::BOUNDARY_CAP;
          }
        }
        else //neiId >= 0
        {
          int neiVal = this->RegionIds->GetValue(neiId);
          if ( bCapping && neiVal < 0)
          {
            spokeClass = Spoke::BOUNDARY_CAP;
          }
          else if ( labelVal != neiVal &&
                    (ptId < neiId || !lMap->IsLabelValue(neiVal)) )
          {
            spokeClass = Spoke::REGION_BOUNDARY;
          }
        }

        // Create the spoke and add it the spokes vector
        spokes.emplace_back(neiId, spokeClass);
        ++numSpokes;
      } // Valid face
    } // while processing polyhedral faces

    wheels[ptId] = numSpokes; // numFaces == numSpokes

    // Spokes are added with emplace_back(), so may cause
    // reallocations. So we wait for all spokes to be added
    // before returning the pointer to the list of spokes.
    return spokes.data() + startPos;
  }

  // See VHull documentation.
  void AddSurfaceInformation(vtkIdType ptId, const Spoke* spokes, int numSpokes,
    SurfaceInformationType& surfInfo, HullVertexType& localPts, TopoCoordType& localTups,
    CellConnType& localConn)
  {
    // Generate output only if hull faces exist
    if (this->NumFaces <= 0)
    {
      return;
    }

    // Output domain boundary faces
    int numPts, numFaces, connSize;
    this->AddSurfaceFaces(
      spokes, numSpokes, numPts, numFaces, connSize, localPts, localTups, localConn);
    surfInfo[ptId].NumPts = numPts;
    surfInfo[ptId].NumPrims = numFaces;
    surfInfo[ptId].ConnSize = connSize;

  } // AddSurfaceInformation()

  // Output local points and faces from current polyhedron, as specified by
  // faceTypes.  The face types are an "ORed |" combination of output types
  // as contained in the provided spokes. Faces matching the faceTypes are
  // output: their points and connectivity. Also, information is gathered
  // about the number of output points and faces, and size of connectivity.
  void AddSurfaceFaces(const Spoke* spokes, int numSpokes, int& numOutputPts, int& numOutputFaces,
    int& connSize, HullVertexType& hullPts, TopoCoordType& tups, CellConnType& faceConn)
  {
    // Loop over all the polyhedron faces, checking against the specified type(s).
    numOutputFaces = 0;
    connSize = 0;
    numOutputPts = 0;

    // Process all valid faces. Note that while the number of spokes is equal to
    // the number of valid faces, the Faces array may have invalid faces.
    int spokeNum=0;
    for (int faceId=0; faceId < this->Faces.size(); ++faceId)
    {
      VFace* face = this->GetFace(faceId);
      if ( face->Status == Valid )
      {
        int numFacePts = face->NumPts;
        int backfaceId = face->NeiId;

        if (spokes[spokeNum++].Classification)
        {
          numOutputFaces++;
          faceConn.emplace_back(numFacePts);
          faceConn.emplace_back(backfaceId);
          connSize += numFacePts;

          for (int i=0; i < numFacePts; ++i)
          {
            VPoint& p = this->Points[this->GetFacePoint(face,i)];
            if (p.PtMap < 0)
            {
              p.PtMap = numOutputPts++;
              hullPts.emplace_back(p.X);
              vtkIdType p0 = this->GetFace(p.Faces[0])->NeiId;
              vtkIdType p1 = this->GetFace(p.Faces[1])->NeiId;
              vtkIdType p2 = this->GetFace(p.Faces[2])->NeiId;
              tups.emplace_back(p0,p1,p2,this->PtId);
            }
            faceConn.emplace_back(p.PtMap);
          }
        } // specified face type matches
      } // if valid face
    } // for all polyhedral faces
  } // AddSurfaceFaces
}; // VPolyhedron


// Represent information about the Voronoi hull flower and circumflower. This
// is used to control the neighborhood point search process, and to terminate
// the algorithm.
bool SortVPoints(VPoint* p0, VPoint* p1) { return (p0->R2 > p1->R2); }
struct FlowerMetric
{
  VPolyhedron* Polyhedron; // Associated polyhedron performing clipping
  double MinRadius2;     // Minimum petal radius**2
  double MaxRadius2;     // Maximum petal radius**2
  double CircumFlower2;  // 4*MaxRadius2 or (2*MaxRadius)**2
  std::vector<VPoint*> SortP; // Points sorted on radius**2
  vtkSmartPointer<vtkDoubleArray> Petals; // Flower petals w/ radii > shell radius

  FlowerMetric()
    : CircumFlower2(0.0)
    , MinRadius2(0.0)
    , MaxRadius2(0.0)
  {
    this->SortP.reserve(256);
    this->Petals = vtkSmartPointer<vtkDoubleArray>::New();
    this->Petals->SetNumberOfComponents(4); //x-y-z-R2
    this->Petals->Allocate(256); //initial allocation
  }

  // Specify the polyhedron for which metrics are managed.
  void SetPolyhedron(VPolyhedron* polyH)
  {
    this->Polyhedron = polyH;
  }

  // Return the Voronoi flower represented by an array of spheres.
  vtkDoubleArray* GetPetals()
  { return (this->Petals->GetNumberOfTuples() > 0 ? this->Petals : nullptr); }

  // Determine whether the provided point is within the Voronoi hull flower
  // neighborhood metric (i.e., inside one of the petals). Return true if it
  // is; false otherwise.
  bool InFlower(const double p[3])
  {
    // Check against the flower petals
    for (const auto& pt : this->Polyhedron->Points)
    {
      if ( pt.Status == Valid )
      {
        double r2 = vtkMath::Distance2BetweenPoints(p, pt.X);
        if (r2 <= pt.R2)
        {
          return true;
        }
      }
    }

    // Point not in the flower since it's not in any petals
    return false;
  }

  // Update the bounding Voronoi hull circumflower.
  double UpdateCircumFlower()
  {
    // Only recompute the circumflower if necessary; that is, when
    // a maximal point is eliminated by a polyhedral plane clip.
    if ( ! this->Polyhedron->RecomputeCircumFlower )
    {
      return this->CircumFlower2;
    }

    // Otherwise keep track of the circumflower, and some info about
    // the flower radii.
    this->MinRadius2 = VTK_FLOAT_MAX;
    this->MaxRadius2 = VTK_FLOAT_MIN;

    // Determine the circumflower and minimal sphere radius by
    // checking against each of the flower petals.
    for (const auto& pt : this->Polyhedron->Points)
    {
      if ( pt.Status == Valid )
      {
        this->MinRadius2 = std::min(pt.R2, this->MinRadius2);
        this->MaxRadius2 = std::max(pt.R2, this->MaxRadius2);
      }
    }
    this->CircumFlower2 = (4.0 * this->MaxRadius2); // (2*(max petal radius))**2

    // Update the polyhedron circumflower and return;
    this->Polyhedron->CircumFlower2 = this->CircumFlower2;
    return this->CircumFlower2;
  }

  // Update the flower petals which are passed off to the locator.
  // Only petals which exend past the minimal radius of the shell
  // request are added to the list of petals. It is presumed that
  // UpdateCircumFlower() has been invoked previously.
  void UpdatePetals(double shellR2)
  {
    // If the radii of the flower spheres (petals) is highly variable (which
    // occurs when the spacing of points is highly variable), then there is
    // likely a lot of empty search space. Only add flower petals which extend
    // past the outer shell request boundary. These petals are used to further
    // limit the point search space.
    this->Petals->Reset();

    constexpr double SphereRatio = 2.0, SphereRatio2 = SphereRatio*SphereRatio;
    if ( this->MinRadius2 > 0 &&
         ((this->MaxRadius2 / this->MinRadius2) < SphereRatio2) )
    {
      return; //it's not worth using the petals
    }

    // Empirically determined
    constexpr double LargeSphereRatio = 0.25;
    int maxLargeSpheres = LargeSphereRatio * this->Polyhedron->NumPts;

    this->SortP.clear();
    double minR2=VTK_FLOAT_MAX, maxR2=VTK_FLOAT_MIN;
    for (auto& pt : this->Polyhedron->Points)
    {
      if ( pt.Status == Valid )
      {
        // (2*R)**2 >= shell request radius**2
        if ( (4*pt.R2) >= shellR2 )
        {
          minR2 = std::min(pt.R2, minR2);
          maxR2 = std::max(pt.R2, maxR2);
          this->SortP.emplace_back(&pt);
        }
      }
    }

    if (this->SortP.size() > maxLargeSpheres || (maxR2/minR2) < SphereRatio2)
    {
      return; //it's not worth using the petals
    }
    else // sort from large spheres to small
    {
      std::sort(this->SortP.begin(), this->SortP.end(), SortVPoints);
      for (auto& pt : this->SortP )
      {
        this->Petals->InsertNextTuple4(pt->X[0],pt->X[1],pt->X[2],pt->R2);
      }
    } //it's worth using large sphere culling

    return;
  }
}; // FlowerMetric

// The incremental Voronoi class VHull is used to create a 3D Voronoi cell,
// v_i, from incremental insertion of neighboring points around a Voronoi
// generating point p_i. (Note that the Voronoi cell v_i is defined by a
// convex polyhedron whose interior is closer to p_i than any od the the
// neighboring points p_j.) To use this class, define the Voronoi generator
// point p_i, and a 3D bounding box B in which the Voronoi cell exists.
// Then, incrementally inject neighboring points p_j to produce the Voronoi
// cell. Note, that inserted points p_j are not required to intersect the
// v_i; but the bounding box B must strictly contain the generator point
// p_i. Because Voronoi cells may be semi-infinite in extent, B may bound the
// v_i.
//
// The algorithm proceeds as follows. The p_i is initially placed interior to
// B, so that v_i == B. Then as each point p_j is inserted, a Voronoi
// half-space is created by defining a plane which equally separates p_i from
// p_j. This plane is then used to intersect each face of the polyhedron v_i,
// producing a new v_i. The process continues until all neighboring points
// have been inserted.
//
// Note that the class supports related methods such as computing the Voronoi
// flower, and the Voronoi circumflower. It can also output 1) a surface net
// based on specified labels, and 2) the boundary faces of the data.
// Internally, it uses two instances of VPolyhedron (via a double buffering
// approach) to iteratively build the v_j.
struct VHull
{
  // Define the Voronoi generating point including its associated id.
  vtkIdType NPts;                 // total number of points in dataset
  const double* Points;           // input dataset points
  vtkIntArray* RegionIds;         // Optional region information for classification
  vtkIdType PointId;              // generating hull point id (for this hull)
  double TileX[3];                // generating hull point - x-y-z coordinates
  vtkStaticPointLocator* Locator; // locator
  vtkStaticPointLocator::vtkSphericalBinIterator* SIter; // iterator over shell
  double PaddedBounds[6];         // the domain over which Voronoi is calculated
  double Bounds[6];               // locator bounds
  int Divisions[3];               // locator binning dimensions
  double H[3];                    // locator spacing
  double Padding2;                // Bounding box padding distance
  vtkIdType NumClips;             // The number of clips so far
  bool BoundaryCapping;           // whether to cap surface nets on the boundary
  FlowerMetric Metric;            // Voronoi flower neighborhood metric
  VPolyhedron Polyhedron;         // Perform the geometric clipping

  VHull()
  {
    this->Metric.SetPolyhedron(&this->Polyhedron);
  }
  // Copy constructor needed for SMP Sequential backend
  VHull(const VHull& v)
  {
    this->Metric.SetPolyhedron(&this->Polyhedron);
  }
  // operator= constructor needed for SMP Sequential backend
  void operator=(const VHull&)
  {
    this->Metric.SetPolyhedron(&this->Polyhedron);
  }

  // Convenience methods for setting region segmenation labals
  void SetRegionIds(vtkIntArray* regionIds)
  {
    this->Polyhedron.RegionIds = regionIds;
  }

  /**
   * Initialize the Voronoi cell v_i by setting it to the provided bounding
   * box B, with generating point p_i. Note that p_i must be strictly
   * contained within B.
   */
  void Initialize(vtkIdType genPtId, const double genPt[3])
  {
    // Update the hull
    this->PointId = genPtId;
    this->TileX[0] = genPt[0];
    this->TileX[1] = genPt[1];
    this->TileX[2] = genPt[2];

    // Initialize the number of clips
    this->NumClips = 0;

    // Start the incremental polyhedral generation process.
    this->Polyhedron.Initialize(genPtId, genPt,this->PaddedBounds);
  }

  /**
   * Insert the next point neighboring point p_j. The method will return
   * true if the v_i is modified as a result of inserting the point. Otherwise
   * the v_i is not modified. Make sure that Initialize() has been invoked
   * prior to calling this method.
   */
  bool InsertPoint(vtkIdType neiPtId, const double neiPt[3])
  {
    double origin[3], normal[3];
    bool negate = false;
    if (neiPtId < this->PointId)
    {
      origin[0] = (neiPt[0] + this->TileX[0]) / 2.0;
      origin[1] = (neiPt[1] + this->TileX[1]) / 2.0;
      origin[2] = (neiPt[2] + this->TileX[2]) / 2.0;
      normal[0] = neiPt[0] - this->TileX[0];
      normal[1] = neiPt[1] - this->TileX[1];
      normal[2] = neiPt[2] - this->TileX[2];
    }
    else
    {
      origin[0] = (this->TileX[0] + neiPt[0]) / 2.0;
      origin[1] = (this->TileX[1] + neiPt[1]) / 2.0;
      origin[2] = (this->TileX[2] + neiPt[2]) / 2.0;
      normal[0] = this->TileX[0] - neiPt[0];
      normal[1] = this->TileX[1] - neiPt[1];
      normal[2] = this->TileX[2] - neiPt[2];
      negate = true;
    }
    vtkMath::Normalize(normal);
    if (negate)
    {
      normal[0] = (-normal[0]);
      normal[1] = (-normal[1]);
      normal[2] = (-normal[2]);
    }

    // Now perform the plane clipping / intersection operation.
    return this->Polyhedron.IntersectWithPlane(origin, normal, neiPtId);
  }

  // Generate a 3D Voronoi hull by iterative clipping of the hull with nearby
  // points.  Termination of the clipping process occurs when the neighboring
  // points become "far enough" away from the generating point (i.e., the
  // Voronoi Circumflower error metric is satisfied).
  bool BuildHull(vtkDist2TupleArray& results, const double* pts, vtkIdType maxClips)
  {
    // Ensure there are clips to be performed.
    if (maxClips <= 0)
    {
      return true;
    }

    const double* v;
    vtkIdType& numClips = this->NumClips;
    vtkIdType ptId;

    // Request batches of neighboring points around the generating point from
    // the underlying locator. The batches of points are retrieved in
    // monotonically increasing distance, eventually they get far enough away
    // to terminate the BuildHull process. The returned neighboring points
    // are used to perform half-space clipping of the Voronoi hull. (The
    // original polyhedral hull around the generating point is defined from
    // the bounding box of the domain.) The Voronoi flower and circumflower
    // neighborhood metrics are used to terminate the clipping process.  The
    // Voronoi Flower is the set of all flower petals (i.e., Delaunay
    // circumspheres) located at the Voronoi hull vertices. The Circumflower
    // is the sphere that bounds all petals of the Voronoi flower.
    double cf2 = VTK_FLOAT_MAX; //initialize circumflower**2
    vtkIdType numPtIds;

    // Now add additional points until they are outside of the Voronoi
    // flower. Note that in the while() loop below, if the number of points
    // pIds<=0, then all points have been exhausted and the loop is exited.
    // Similarly, if all bins have been iterated over, the loop is exited.
    bool bins = this->SIter->Begin(this->PointId,this->TileX,results);
    while ( bins && numClips < maxClips)
    {
      numPtIds = results.size();
      for (vtkIdType i = 0; i < numPtIds && numClips < maxClips; ++i)
      {
        const vtkIdType& ptId = results[i].Id;
        const double& ptRadii2 = results[i].Dist2;
        // check circumflower
        if (ptRadii2 <= cf2)
        {
          v = pts + 3 * ptId;
          // check InFlower()
          if (this->Metric.InFlower(v))
          {
            if (this->InsertPoint(ptId, v))
            {
              numClips++;
              cf2 = this->Metric.UpdateCircumFlower();
            }
          } // InFlower
        }   // in circumflower
      } // for all points in the current request

      // See if circumflower radius is less then the radius of the batch of
      // points; if so, the Voronoi hull has been formed.
      if (cf2 < this->SIter->MinD2)
      {
        break;
      }

      // Grab the next batch of points
      this->Metric.UpdatePetals(this->SIter->MinD2);
      bins = this->SIter->Next(cf2,this->Metric.GetPetals(),results);
    } // while points still in Voronoi circumflower

    return true;
  } // BuildHull

  // Add the adjacency information for the specified generating point ptId,
  // i.e., the neighboring points (or spokes) that created this hull. Place
  // the information into the local hull's wheels and spokes data structure,
  // and return a list of this hull's spokes and the number of spokes found.
  // Also keep track of the maximum number of points and faces created across
  // all hulls processed by this thread. Note: the spokes is a thread local
  // SpokeType vector, the returned list const Spoke* is ephemeral and only
  // valid until AddAdjacency() is called again (within the current thread).
  const Spoke* AddAdjacencyInformation(vtkIdType ptId, WheelsType& globalWheels,
    SpokeType& localSpokes, int& numSpokes, vtkLabelMapLookup<int>* lMap)
  {
    return this->Polyhedron.AddAdjacencyInformation(
      ptId, globalWheels, localSpokes, numSpokes, lMap, this->BoundaryCapping);
  }

  // Use this method to provide information about the output polygonal mesh
  // or surface net (i.e., used to construct the second output #1). This
  // method is called at the end of processing the hull; i.e., once the Voronoi
  // polyhedron is computed. This method records the number of points, number
  // of faces/lines, and the size of the connectivity list representing the
  // faces/lines. It also adds cell connectivity and generated points to the
  // provided thread local data vectors (for later compositing). This method
  // is useful especially in parallel computing, as it can be used to keep
  // track of the output size of the Voronoi tessellation, and then filled in
  // later (i.e., prefer one-time memory allocation versus incremental memory
  // allocation).
  void AddSurfaceInformation(vtkIdType ptId, const Spoke* spokes, int numSpokes,
    SurfaceInformationType& surfInfo, HullVertexType& localPts, TopoCoordType& localTups,
    CellConnType& localConn)
  {
    this->Polyhedron.AddSurfaceInformation(
      ptId, spokes, numSpokes, surfInfo, localPts, localTups, localConn);
  }

}; // VHull

//======= These structs and methods are for managing the threading of
//======= batches of data.

// Class to manage batches of points. This is used to improve threaded
// performance and reduce memory. Note the "exception" when a subset of items
// is to be processed in a single batch (e.g., single point of interest).
struct BatchManager
{
  vtkIdType Num;        // Number of total items to process
  vtkIdType BatchSize;  // The desired batch size (clamped by Num)
  vtkIdType NumBatches; // The total number of batches to process
  BatchManager(vtkIdType num, vtkIdType batchSize)
    : Num(num)
    , BatchSize(batchSize)
  {
    this->NumBatches = static_cast<vtkIdType>(ceil(static_cast<double>(num) / batchSize));
  }
  BatchManager(const BatchManager& batchManager)
  {
    this->Num = batchManager.Num;
    this->BatchSize = batchManager.BatchSize;
    this->NumBatches = batchManager.NumBatches;
  }
  vtkIdType GetNumberOfBatches() const { return this->NumBatches; }
  vtkIdType GetBatchItemRange(vtkIdType batchNum, vtkIdType& startId, vtkIdType& endId) const
  {
    startId = batchNum * this->BatchSize;
    endId = startId + this->BatchSize;
    endId = (endId > this->Num ? this->Num : endId);
    return (endId - startId);
  }
}; // BatchManager

// This is used to track information about each batch that is processed.
struct BatchInfo
{
  vtkIdType Id; // the batch id
  BatchInfo(vtkIdType id)
    : Id(id)
  {
  }
};
// A list of batch information. Used by threads to record the
// batches they've processed.
using BatchInfoType = std::vector<BatchInfo>;

//======= These structs and methods are for capturing data within a
//======= thread.

// Track local data on a per-thread basis. In the data compositing / Reduce()
// method this information will be used to combine the data from each thread
// into the requested VTK filter outputs. Note that not all of this data is
// used (especially the vector types) depending on the output type requested.
struct LocalDataType
{
  BatchInfoType LocalBatches; // the list of batches of generating points processed by this thread
  SpokeType LocalSpokes;      // connecting edges/spokes for each hull
  HullVertexType LocalPoints; // point coordinates defining the hull vertices
  TopoCoordType LocalTuples;  // points represented in topological tuple space
  CellConnType LocalCellConn; // cell connectivity generated by this thread prior to compositing
  VHull Hull;                 // computational 3D Voronoi hull algorithm
  vtkIdType ThreadId;         // assign a thread id [0,NumThreadsUsed). Used later for processing.
  vtkLabelMapLookup<int>* LMap; // lookup labels, see if they are in defined label set

  LocalDataType()
    : ThreadId(-1)
    , LMap(nullptr)
  {
    this->LocalBatches.reserve(2048);
    this->LocalSpokes.reserve(2048);
    this->LocalPoints.reserve(2048);
    this->LocalTuples.reserve(2048);
    this->LocalCellConn.reserve(2048);
  }
  ~LocalDataType()
  {delete this->LMap;}
};

// Map thread local data to thread id. This may be used later as part of the
// data compositing / reduction process.
using ThreadMapType = std::vector<LocalDataType*>;

// Functor used to generate the adjacency (wheels and spokes) structure.
// It basically copies thread local data into a global vector.
// Execution is across the n threads used to compute the spokes--so this is
// a parallel generation of the wheels/spokes data structure.
struct ProduceSpokes
{
  const BatchManager& Batcher;
  const ThreadMapType& ThreadMap;
  const WheelsType& Wheels;
  SpokeType& Spokes;

  ProduceSpokes(
    const BatchManager& batcher, ThreadMapType& threadMap, WheelsType& wheels, SpokeType& spokes)
    : Batcher(batcher)
    , ThreadMap(threadMap)
    , Wheels(wheels)
    , Spokes(spokes)
  {
  }

  void operator()(vtkIdType threadId, vtkIdType endThreadId)
  {
    const BatchManager& batcher = this->Batcher;
    const WheelsType& wheels = this->Wheels;
    Spoke* spokes;

    // Now copy the spokes into the right spot
    for (; threadId < endThreadId; ++threadId)
    {
      LocalDataType& localData = *(this->ThreadMap[threadId]);

      // Loop over all batches in this thread
      auto spItr = localData.LocalSpokes.begin();
      vtkIdType ptId, endPtId;
      for (auto& batchInfo : localData.LocalBatches)
      {
        batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId);

        // Loop over all contiguous spokes in this batch
        spokes = this->Spokes.data() + GetWheelOffset(wheels, ptId);
        for (; ptId < endPtId; ++ptId)
        {
          vtkIdType numSpokes = GetNumberOfSpokes(wheels, ptId);
          for (auto i = 0; i < numSpokes; ++i, ++spItr, ++spokes)
          {
            spokes->NeiId = spItr->NeiId;
            spokes->Classification = spItr->Classification;
          }
        } // for all contiguous points in this batch
      }   // for all batches
    }     // across all threads in this batch
  }
}; // ProduceSpokes

// The threaded core of the algorithm. It computes the wheel and spokes data
// structure, and gathers information about the tessellation. Later this
// information is used to produce output. This struct could be templated over
// point type, but due to numerical sensitivity we'll just process doubles
// for now.
struct VCore
{
  const BatchManager Batcher;     // Controls processing of batches of generating points
  ThreadMapType ThreadMap;        // Keep track of local thread data for later access
  vtkPoints* InPoints;            // Input points as data array
  vtkIdType NPts;                 // The number of input (Voronoi hull generation) points
  const double* Points;           // Input points as pointer
  vtkIntArray* RegionIds;         // Optional region ids to control tessellation
  vtkStaticPointLocator* Locator; // Used to (quickly) find nearby points
  double PaddedBounds[6];         // the expanded domain over which Voronoi is calculated
  double Bounds[6];               // locator bounds
  int Divisions[3];               // Internal parameters for computing
  double H[3];                    // Locator bin spacing
  double Padding;                 // The padding distance**2 around the bounding box

  vtkIdType MaxClips; // Control the maximum number of half-space clips
  int NumThreadsUsed; // Keep track of the number of threads used

  // This are used to create the spokes and wheels adjacency graph used to
  // validate the tessllation and produce a Delaunay triangulation.
  WheelsType Wheels;   // Wheel/spokes data structure: offset array to spokes
  vtkIdType NumSpokes; // Total number of edges / spokes
  SpokeType Spokes;    // Spokes / edges with classification

  // Keep track of information for producing the filter output
  SurfaceInformationType SurfInfo;

  // Used for controlling filter abort and accessing filter information
  vtkGeneralizedSurfaceNets3D* Filter;

  // Indicate whether to cap the surface net along the domain boundary.
  bool BoundaryCapping;

  // Used to manage contour labels
  vtkIdType NumLabels;
  const double* LabelValues;
  int BackgroundLabel; // used to label tuples with one side on the boundary

  // Control whether points are merged and/or smoothing is performed. Define
  // infrastructure for merging points.
  bool MergePoints;
  bool Smoothing;
  MergeTupleType MergeTuples; // temporary array for merging points
  MergeMapType MergeMap;      // maps hull vertex point ids to merged point ids
  vtkIdType NumMergedPts;     // after merging, the number of points remaining

  // Control speed test mode
  bool SpeedTest;

  // Storage local to each thread. We don't want to allocate working arrays
  // on every thread invocation. Thread local storage saves lots of
  // new/delete (e.g. the PIds).
  vtkSMPThreadLocal<vtkDist2TupleArray> Dist2Tuples;
  vtkSMPThreadLocal<LocalDataType> LocalData;

  VCore(BatchManager& batcher, vtkPoints* inPts, vtkIntArray* regionIds, vtkStaticPointLocator* loc,
    double padding, vtkIdType maxClips, vtkGeneralizedSurfaceNets3D* filter)
    : Batcher(batcher)
    , InPoints(inPts)
    , RegionIds(regionIds)
    , Locator(loc)
    , Padding(padding)
    , MaxClips(maxClips)
    , NumThreadsUsed(0)
    , NumSpokes(0)
    , Filter(filter)
  {
    // Set up points for processing
    this->NPts = this->InPoints->GetNumberOfPoints();
    this->Points = vtkDoubleArray::FastDownCast(inPts->GetData())->GetPointer(0);

    // Wheels: one per input generating point. This is transformed
    // into a vector of offsets into the spokes vector for later processing,
    // hence the +1 allocation.
    this->Wheels.resize(this->NPts + 1, 0); // initialized to zero

    // Keep track of output size etc.
    this->SurfInfo.resize(this->NPts + 1);

    // Pre-compute some local data in preparation for processing.
    loc->GetBounds(this->Bounds);
    loc->GetDivisions(this->Divisions);
    this->H[0] = (this->Bounds[1] - this->Bounds[0]) / static_cast<double>(this->Divisions[0]);
    this->H[1] = (this->Bounds[3] - this->Bounds[2]) / static_cast<double>(this->Divisions[1]);
    this->H[2] = (this->Bounds[5] - this->Bounds[4]) / static_cast<double>(this->Divisions[2]);

    // Define the Voronoi domain by padding out from bounds.
    for (int i = 0; i < 3; ++i)
    {
      this->PaddedBounds[2 * i] = this->Bounds[2 * i] - padding;
      this->PaddedBounds[2 * i + 1] = this->Bounds[2 * i + 1] + padding;
    }

    // Set up boundary capping
    this->BoundaryCapping = this->Filter->GetBoundaryCapping();

    // Set up the contour labels used to extract surfaces
    this->NumLabels = this->Filter->GetNumberOfLabels();
    this->LabelValues = this->Filter->GetValues();
    this->BackgroundLabel = this->Filter->GetBackgroundLabel();

    // Control point merging and smoothing
    this->MergePoints = this->Filter->GetMergePoints();
    this->Smoothing = this->Filter->GetSmoothing();

    // Voronoi speed test
    this->SpeedTest = this->Filter->GetSpeedTest();
  }

  // Allocate a little bit of memory to get started. Set some initial values
  // for each thread for accelerating computation.
  void Initialize()
  {
    // Populate the instance of the VHull class
    LocalDataType& localData = this->LocalData.Local();
    localData.Hull.NPts = this->NPts;
    localData.Hull.Points = this->Points;
    localData.Hull.SetRegionIds(this->RegionIds);
    localData.Hull.Locator = this->Locator;
    localData.Hull.SIter = this->Locator->NewSphericalBinIterator();
    localData.Hull.Divisions[0] = this->Divisions[0];
    localData.Hull.Divisions[1] = this->Divisions[1];
    localData.Hull.Divisions[2] = this->Divisions[2];
    localData.Hull.PaddedBounds[0] = this->PaddedBounds[0];
    localData.Hull.PaddedBounds[1] = this->PaddedBounds[1];
    localData.Hull.PaddedBounds[2] = this->PaddedBounds[2];
    localData.Hull.PaddedBounds[3] = this->PaddedBounds[3];
    localData.Hull.PaddedBounds[4] = this->PaddedBounds[4];
    localData.Hull.PaddedBounds[5] = this->PaddedBounds[5];
    localData.Hull.Bounds[0] = this->Bounds[0];
    localData.Hull.Bounds[1] = this->Bounds[1];
    localData.Hull.Bounds[2] = this->Bounds[2];
    localData.Hull.Bounds[3] = this->Bounds[3];
    localData.Hull.Bounds[4] = this->Bounds[4];
    localData.Hull.Bounds[5] = this->Bounds[5];
    localData.Hull.H[0] = this->H[0];
    localData.Hull.H[1] = this->H[1];
    localData.Hull.H[2] = this->H[2];
    localData.Hull.Padding2 = this->Padding * this->Padding;
    localData.Hull.BoundaryCapping = this->BoundaryCapping;

    // Specify the contour label set. These are used to determine
    // if a label is part of the background, or a used to produce
    // output surface net contours.
    localData.LMap = vtkLabelMapLookup<int>::
      CreateLabelLookup(this->LabelValues, this->NumLabels);
  }

  void operator()(vtkIdType batchId, vtkIdType endBatchId)
  {
    const BatchManager& batcher = this->Batcher;
    vtkIntArray* regionIds = this->RegionIds;
    vtkDist2TupleArray& d2Tuples = this->Dist2Tuples.Local();
    LocalDataType& localData = this->LocalData.Local();
    HullVertexType& localPts = localData.LocalPoints;
    TopoCoordType& localTups = localData.LocalTuples;
    CellConnType& localConn = localData.LocalCellConn;
    WheelsType& wheels = this->Wheels;
    BatchInfoType& lBatches = localData.LocalBatches;
    SpokeType& lSpokes = localData.LocalSpokes;
    SurfaceInformationType& surfInfo = this->SurfInfo;
    VHull& hull = localData.Hull;
    bool isFirst = vtkSMPTools::GetSingleThread();
    vtkLabelMapLookup<int>* lMap = localData.LMap;
    vtkIdType checkAbortInterval = std::min((endBatchId - batchId) / 10 + 1, (vtkIdType)1000);

    // Process the hull generating points in batches. This performs
    // a little better than independent point-by-point processing, and saves
    // some memory as well.
    for (; batchId < endBatchId; ++batchId)
    {
      // Support algorithm interrupts
      if (batchId % checkAbortInterval == 0)
      {
        if (isFirst)
        {
          this->Filter->CheckAbort();
        }
        if (this->Filter->GetAbortOutput())
        {
          break;
        }
      }

      // Process all points in this batch. Record the batch being
      // processed. Remember that the point ids are contiguous in this
      // batch.
      vtkIdType ptId, endPtId;
      int rId;
      batcher.GetBatchItemRange(batchId, ptId, endPtId);
      const double* x = this->Points + 3 * ptId;
      vtkIdType totalHullPts = 0;

      for (; ptId < endPtId; ++ptId, x += 3)
      {
        // If the generating point is an outside region, or not a defined
        // region, we do not need to process this hull.
        if ( (rId=regionIds->GetValue(ptId)) < 0 || !lMap->IsLabelValue(rId) )
        {
          continue;
        }

        // Initialize the Voronoi hull
        hull.Initialize(ptId, x);

        // If hull is successfully built, copy the convex hull polyhedron and
        // related information to thread local storage.
        int maxClips =
          (this->MaxClips < this->NPts ? this->MaxClips : (this->NPts > 1 ? (this->NPts - 1) : 0));
        if (hull.BuildHull(d2Tuples, this->Points, maxClips))
        {
          if (!this->SpeedTest)
          {
            // Now accumulate the hull-related information in this thread.
            // First gather the neighborhood points (i.e., spokes) that
            // generated this hull.  Also classify the spokes - this will be
            // useful later when adding surface primitive related information.
            int numSpokes;
            const Spoke* spokes =
              hull.AddAdjacencyInformation(ptId, wheels, lSpokes, numSpokes, lMap);

            // Add information about generated surface primitives.
            hull.AddSurfaceInformation(
              ptId, spokes, numSpokes, surfInfo, localPts, localTups, localConn);

          } // if not in a Speed Test
        }   // if hull successfully generated
      }     // for all points in this batch
      lBatches.emplace_back(BatchInfo(batchId));
    } // for all batches of points
  }

  void Reduce()
  {
    // Return if in a speed test
    if ( this->SpeedTest )
    {
      return;
    }

    // Build the wheels and spokes adjacency information.
    this->NumThreadsUsed = 0;
    this->NumSpokes = 0;

    // Gather information along with a prefix sum of some information
    // across all the threads.
    for (auto& localData : this->LocalData)
    {
      this->ThreadMap.push_back(&localData);
      this->NumSpokes += localData.LocalSpokes.size();
      this->NumThreadsUsed++;
    } // loop over local thread output

    // Prefix sum over wheels to determine spokes offsets,
    // as well total number of spokes.
    vtkIdType offset, totalSpokes = 0;
    for (vtkIdType id = 0; id < this->NPts; ++id)
    {
      offset = this->Wheels[id];
      this->Wheels[id] = totalSpokes;
      totalSpokes += offset;
    }
    // Cap off the wheels offsets array.
    this->Wheels[this->NPts] = totalSpokes;

    // Now copy the spokes from local thread data to the global
    // spokes array.
    this->Spokes.resize(this->NumSpokes);

    // Parallel build the adjacency (wheel and spokes) structure.
    ProduceSpokes produceSpokes(this->Batcher, this->ThreadMap, this->Wheels, this->Spokes);
    vtkSMPTools::For(0, this->NumThreadsUsed, produceSpokes);

    // Now build offsets/prefix sum for the surface output.  The prefix sum
    // converts hull information into offsets for random access of
    // information.
    SurfaceInformation info, totalInfo;
    for (vtkIdType id = 0; id < this->NPts; ++id)
    {
      info = this->SurfInfo[id];
      this->SurfInfo[id] = totalInfo;
      totalInfo += info;
    }
    this->SurfInfo[this->NPts] = totalInfo;
  } // Reduce

  // Used to produce smoothing stencils. Note that the stencil edges
  // have direction, so the vertices of the edge (V0,V1) are not
  // ordered. The smoothing stencils are represented by a vtkCellArray:
  // for each point p, a list of connected points are used to weighted
  // average p's position. Here, p is considered the cell, and the
  // connected points the cell's points - an overload of vtkCellArray.
  struct StencilEdge
  {
    vtkIdType V0;
    vtkIdType V1;
    StencilEdge(vtkIdType v0, vtkIdType v1) : V0(v0), V1(v1) {}

    // Sort on V0 first, then V1. Here V0 is not assumed <V1, since
    // the smoothing edges may by assymetric.
    bool operator<(const StencilEdge& se) const
    {
      if (this->V0 < se.V0)
        return true;
      if (se.V0 < this->V0)
        return false;
      if (this->V1 < se.V1)
        return true;
      return false;
    }
  }; //StencilEdge
  using StencilEdgeType = StencilEdge;
  using StencilEdgesType = std::vector<StencilEdgeType>;

  // This produces smoothing stencils if requested. It examines the local
  // point geometry/topology to generate a point classification. This is
  // followed by a process of adjusting the stencils as appropriate.
  struct ProduceStencils
  {
    vtkCellArray* Polys;
    const MergeTupleType& MTuples;
    const MergeTupleOffsets& MOffsets;
    const SmoothPointType& SPtsType;
    vtkCellArray* Stencils;
    unsigned char Constraints[4];

    vtkSMPThreadLocal<StencilEdgesType> StencilEdges;
    vtkSMPThreadLocal<vtkSmartPointer<vtkCellArrayIterator>> PolysIterator;

    // Indicate the allowed movement of a point while smoothing.
    enum PointSmoothType
    {
      FIXED = 4,
      EDGE = 3,
      FACE = 2,
      UNCONSTRAINED = 1
    };

    ProduceStencils(vtkCellArray* polys, const MergeTupleType& mtuples,
                    const MergeTupleOffsets& moffsets,
                    const SmoothPointType& spts, vtkCellArray* stencils,
                    unsigned char constraints[4])
      : Polys(polys)
      , MTuples(mtuples)
      , MOffsets(moffsets)
      , SPtsType(spts)
      , Stencils(stencils)
      , Constraints{constraints[0],constraints[1],constraints[2],constraints[3]}
    {
    }

    // Methods to support threading
    void Initialize()
    {
      this->PolysIterator.Local().TakeReference(this->Polys->NewIterator());
    }

    // Process polygons, examining their edges. Based on the smoothing
    // type of each edge, add edges to the smoothing stencil.
    void operator()(vtkIdType polysId, vtkIdType endPolysId)
    {
      auto& sptsType = this->SPtsType;
      auto& edges = this->StencilEdges.Local();
      vtkCellArrayIterator* polysIter = this->PolysIterator.Local();
      vtkIdType npts;
      const vtkIdType* pts;

      // To avoid revisiting edges, process only edges (v0,v1) when
      // (v0<v1). Evaluate  both directions of the edge.
      for (; polysId < endPolysId; ++polysId)
      {
        polysIter->GetCellAtId(polysId, npts, pts);
        for (auto i = 0; i < npts; ++i)
        {
          vtkIdType v0 = pts[i];
          vtkIdType v1 = pts[(i + 1) % npts];
          if ( v0 < v1 )
          {
            unsigned char v0Type = sptsType[v0];
            unsigned char v1Type = sptsType[v1];

            // Add stencil connections. Depending on topology,
            // we add connections one way, both ways, or none.
            if (v0Type < v1Type ) //from v0 -> v1
            {
              edges.emplace_back(v0, v1);
            }
            else if (v1Type < v0Type ) //from v1 -> v0
            {
              edges.emplace_back(v1, v0);
            }
            else //both ways v0Type == v1Type
            {
              edges.emplace_back(v0, v1);
              edges.emplace_back(v1, v0);
            }
          } //if min edge
        }   // for all edges
      }     // for all polygons in this batch
    }

    // Composite the stencil edges into the output stencils vtkCellArray.
    void Reduce()
    {
      // Start by compositing the stencil edges from thread local storage.
      StencilEdgesType edges;
      vtkSMPThreadLocal<StencilEdgesType>::iterator ldItr;
      vtkSMPThreadLocal<StencilEdgesType>::iterator ldEnd = this->StencilEdges.end();
      for (ldItr = this->StencilEdges.begin(); ldItr != ldEnd; ++ldItr)
      {
        edges.insert(edges.end(), (*ldItr).begin(), (*ldItr).end());
      } // over all threads

      // Sort the edges to gather them into stencils for each point.
      // Note that some points (e.g., fixed points at corners) have no
      // connections, and hence will not be moved during smoothing.
      vtkSMPTools::Sort(edges.begin(), edges.end());

      // We have enough information to build the output stencils vtkCellArray
      vtkIdType numMergedPts = this->SPtsType.size();
      vtkIdType connSize = edges.size();

      vtkNew<vtkIdTypeArray> offsets;
      offsets->SetNumberOfTuples(numMergedPts + 1);
      vtkIdType* offsetsPtr = offsets->GetPointer(0);
      std::fill_n(offsetsPtr, numMergedPts, 0);

      vtkNew<vtkIdTypeArray> conn;
      conn->SetNumberOfTuples(connSize);
      vtkIdType* connPtr = conn->GetPointer(0);

      // Loop over sorted edges, and update the number of stencil edges
      // associated with each point.
      for (vtkIdType eid=0; eid < connSize; )
      {
        vtkIdType v0 = edges[eid].V0;
        vtkIdType numEdges = 1;
        while (++eid < connSize && edges[eid].V0 == v0 )
        {
          ++numEdges;
        }
        offsetsPtr[v0] = numEdges;
      }

      // Prefix sum the stencil edge offsets.
      vtkIdType offset=0;
      for (vtkIdType i=0; i < numMergedPts; ++i)
      {
        vtkIdType numEdges = offsetsPtr[i];
        offsetsPtr[i] = offset;
        offset += numEdges;
      }
      offsetsPtr[numMergedPts] = offset; //should be equal to connSize

      // Now threaded copy the stencil edges into the connectivity array.
      vtkSMPTools::For(0, numMergedPts,
        [&edges, offsetsPtr, connPtr](vtkIdType ptId, vtkIdType endPtId)
        {
          for (; ptId < endPtId; ++ptId)
          {
            vtkIdType offset = offsetsPtr[ptId];
            vtkIdType *c = connPtr + offset;
            vtkIdType numEdges = offsetsPtr[ptId+1] - offsetsPtr[ptId];
            for (int i=0; i < numEdges; ++i)
            {
              c[i] = edges[offset+i].V1;
            }
          }
        });

      // Finally construct the stencils vtkCellArray.
      this->Stencils->SetData(offsets,conn);
    }

    // Static dispatch to produce smoothing stencils.
    static void Execute(VCore* vc, vtkPolyData* output,
                        unsigned char constraints[4], vtkCellArray* stencils)
    {
      // Gather some information. At this point the output points have
      // been merged.
      const MergeTupleType mtuples = vc->MergeTuples;
      vtkIdType numMergedPts = vc->NumMergedPts;

      // Create the merge tuple point offsets, this is for faster O(n) lookup.
      // This is basically a prefix sum.
      MergeTupleOffsets moffsets(numMergedPts+1);
      moffsets[0] = 0;
      MergeTuple currentMT = mtuples[0];
      vtkIdType mergedPtId = 1;
      for (vtkIdType i = 1; i < mtuples.size(); ++i)
      {
        if (currentMT != mtuples[i])
        {
          moffsets[mergedPtId++] = i;
          currentMT = mtuples[i];
        }
      } // for all hull vertex merge tuples
      moffsets[mergedPtId] = mtuples.size(); //ending offset

      // Classify each merged output point. Do this by computing the number
      // of degrees of freedom DOF that its associated topological coordinate
      // describes. Recall that the topological coordinate's 4-tuple is sorted
      // in ascending order--negative values mean an "outside" point--so
      // so negative/outside points are listed first.
      vtkIntArray* regionIds = vc->RegionIds;
      SmoothPointType sptsType(numMergedPts);
      vtkSMPTools::For(0, numMergedPts,
        [&mtuples, &moffsets, regionIds, &sptsType, constraints]
        (vtkIdType ptId, vtkIdType endPtId)
      {
        for (; ptId < endPtId; ++ptId)
        {
          const MergeTuple& mtuple = mtuples[moffsets[ptId]];
          unsigned char psType = 1; //unconstrained
          for (int i=0; i < 3; ++i)
          {
            if ( (mtuple.Ids[i] < 0 && mtuple.Ids[i] != mtuple.Ids[i+1]) ||
                 (mtuple.Ids[i] >= 0 &&
                  regionIds->GetValue(mtuple.Ids[i]) != regionIds->GetValue(mtuple.Ids[i+1])) )
            {
              psType++; //reduce DOF
            }
          }
          // Depending on constraints, change the DOF
          psType = (psType==FIXED && !constraints[0] ? psType-1 : psType);
          psType = (psType==EDGE  && !constraints[1] ? psType-1 : psType);
          psType = (psType==FACE  && !constraints[2] ? psType-1 : psType);

          sptsType[ptId] = psType;
        }
      });

      // The polygonal edges of the merged output are now examined. Edges that
      // connect points consistent with their smooth points classification are
      // added to a vector of edges. These are later sorted to produce the stencil.
      vtkCellArray *polys = output->GetPolys();
      vtkIdType numPolys = polys->GetNumberOfCells();
      ProduceStencils pss(polys,mtuples,moffsets,sptsType,stencils,constraints);
      vtkSMPTools::For(0, numPolys, pss);
    }
  }; //ProduceStencils

  // A factory method to conveniently instantiate and execute the algorithm core.
  static std::unique_ptr<VCore> Execute(vtkStaticPointLocator* loc, vtkPoints* inPts,
    vtkIntArray* regionIds, double padding, vtkIdType maxClips, int& numThreads,
    vtkGeneralizedSurfaceNets3D* filter)
  {
    // Set up batch processing and process the data. This
    BatchManager batcher(inPts->GetNumberOfPoints(), filter->GetBatchSize());

    // Generate the Voronoi tessellation. The core algorithm contains output
    // information used later.
    auto vc = std::make_unique<VCore>(batcher, inPts, regionIds, loc, padding, maxClips, filter);

    // Threaded process batches of points.
    vtkSMPTools::For(0, batcher.GetNumberOfBatches(), *vc);

    // Update some global information.
    numThreads = vc->NumThreadsUsed;

    // Okay get out
    return vc;
  }
}; // VCore

// If smoothing or merging, build the data structures to support this.
// We use the topological 4-tuples to merge topologically coincident points.
// Note that the order in which the tuples are processed here is implicitly
// related to the subsequent compositing of Voronoi hull points. That is,
// topological tuples ti corresponds to Voronoi hull vertices vi.
struct ProduceMergingInfo
{
  VCore* VC;

  ProduceMergingInfo(VCore* vc)
    : VC(vc)
  {
    // Use the surface information to allocate the merging array.
    const SurfaceInformationType& info = vc->SurfInfo;
    vtkIdType totalPts = info[vc->NPts].NumPts;
    vc->MergeTuples.resize(totalPts);
  }

  void Initialize() {}

  void operator()(vtkIdType threadId, vtkIdType endThreadId)
  {
    const BatchManager& batcher = this->VC->Batcher;
    const SurfaceInformationType& info = this->VC->SurfInfo;
    MergeTupleType& mergeTuples = this->VC->MergeTuples;

    for (; threadId < endThreadId; ++threadId)
    {
      // Get the current local thread data. Also get indices into
      // the local data
      LocalDataType& localData = *(this->VC->ThreadMap[threadId]);
      TopoCoordType::iterator tItr = localData.LocalTuples.begin();

      // Loop over the batches that the current thread processed earlier. The batches
      // are ordered and consistent with the local data.
      for (auto& batchInfo : localData.LocalBatches)
      {
        vtkIdType ptId, endPtId;
        batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId);
        for (; ptId < endPtId; ++ptId) // produce tuples for this batch
        {
          vtkIdType numPts = (info[ptId + 1].NumPts - info[ptId].NumPts);
          if (numPts > 0) // process if tuples were produced by this point generator
          {
            vtkIdType startPtId = info[ptId].NumPts;
            vtkIdType pId = startPtId;
            for (int i = 0; i < numPts; ++i, ++pId, ++tItr)
            {
              mergeTuples[pId].Ids = tItr->Ids; // composite 4-tuple
              mergeTuples[pId].HullVId = pId;   // assign a global, unmerged point id
            }
          }
        } // for all points in this batch
      }   // for all batches
    }     // for all threads
  }

  // Now create the point renumbering map. It maps from the hull vertices
  // (which are disconnected and coincident) to the topologically merged
  // output points.
  void Reduce()
  {
    // Make sure there is data
    MergeTupleType& mergeTuples = this->VC->MergeTuples;
    if (mergeTuples.size() <= 0)
    {
      this->VC->NumMergedPts = 0;
      return;
    }

    // First we sort the tuples. This will create groups of (mostly) 4-tuples
    // with the same tuple values. Each group is assigned an id (using a prefix
    // sum) to create the final point map.
    vtkSMPTools::Sort(mergeTuples.begin(), mergeTuples.end());

    // Count the number of merged points. Merged points have the same
    // hull vertex tuple ids.
    vtkIdType numMergedPts = 1;
    MergeTuple currentMT = mergeTuples[0];
    for (vtkIdType i = 1; i < mergeTuples.size(); ++i)
    {
      if (currentMT != mergeTuples[i])
      {
        numMergedPts++;
        currentMT = mergeTuples[i];
      }
    } // for all hull vertex merge tuples

    // Update the total number of points in the output.
    this->VC->NumMergedPts = numMergedPts;

    // Allocate merge map, and populate it with the merged point ids.
    MergeMapType& mergeMap = this->VC->MergeMap;
    mergeMap.resize(mergeTuples.size());

    // Traverse the hull vertex tuples again and record the merged point
    // id of each tuple.
    vtkIdType currentMergeId = 0;
    currentMT = mergeTuples[0];
    for (vtkIdType i = 0; i < mergeTuples.size(); ++i)
    {
      if (currentMT != mergeTuples[i])
      {
        ++currentMergeId;
        currentMT = mergeTuples[i];
      }
      mergeMap[mergeTuples[i].HullVId] = currentMergeId;
    } // for all hull vertex merge tuples
  }   // Reduce

}; // ProduceMergingInfo

// Gather spokes into a wheel. Define some basic operators.  Note that every
// wheel is associated with an input (tile generating) point. So access to
// the wheel and its associated spokes is via point id.
struct Wheel
{
  vtkIdType Id;  // The associated point/tile id: so wheelId == pointId
  int NumSpokes; // The number of emanating spokes
  Spoke* Spokes; // A pointer to an ordered array of spokes connected to this wheel

  // Default instantiation.
  Wheel()
    : Id(0)
    , NumSpokes(0)
    , Spokes(nullptr)
  {
  }
  // Instantiate a wheel given a point id.
  Wheel(VCore* vc, vtkIdType id)
    : Id(id)
  {
    this->NumSpokes = GetNumberOfSpokes(vc->Wheels, id);
    this->Spokes = &vc->Spokes[vc->Wheels[id]];
  }
  // Setup the wheel for queries: an efficient form that does not require
  // wheel instantiation.
  void Initialize(VCore* vc, vtkIdType id)
  {
    this->Id = id;
    this->NumSpokes = GetNumberOfSpokes(vc->Wheels, id);
    this->Spokes = &vc->Spokes[vc->Wheels[id]];
  }
}; // Wheel

// Functor to check necessary conditions for valid adjacency graph.
struct ValidateAdjacencyGraph
{
  VCore* VC;
  vtkIdType NumNonBidirectional;
  vtkIdType NumSingletons;
  bool AllValid;
  ValidateAdjacencyGraph(VCore* vc)
    : VC(vc)
    , AllValid(false)
  {
  }

  // Keep track whether threads are non-degenerate.
  vtkSMPThreadLocal<vtkIdType> NonBidirectional;
  vtkSMPThreadLocal<vtkIdType> Singletons;
  vtkSMPThreadLocal<unsigned char> ThreadAllValid;
  vtkSMPThreadLocal<vtkLabelMapLookup<int>*> LMap;

  // Determine whether a spoke is used by both wheels. Proper edges must
  // be bidirectional and not extend into the boundary. Singleton edges are
  // problematic as well (when building loops later).
  bool IsBiDirectional(vtkIdType wheelId, Wheel& neighborWheel)
  {
    Spoke* spoke = neighborWheel.Spokes;
    for (int i = 0; i < neighborWheel.NumSpokes; ++i, ++spoke)
    {
      if (spoke->NeiId == wheelId)
      {
        return true;
      }
    }
    return false;
  }

  void Initialize()
  {
    this->NonBidirectional.Local() = 0;
    this->Singletons.Local() = 0;
    this->ThreadAllValid.Local() = 1;
    this->LMap.Local() = vtkLabelMapLookup<int>::
      CreateLabelLookup(this->VC->LabelValues, this->VC->NumLabels);
  }

  void operator()(vtkIdType wheelId, vtkIdType endWheelId)
  {
    int spokeNum;
    Wheel wheel, neighborWheel;
    Spoke* spoke;
    vtkIntArray *regionIds = this->VC->RegionIds;
    vtkLabelMapLookup<int>* lMap = this->LMap.Local();

    for (; wheelId < endWheelId; ++wheelId)
    {
      wheel.Initialize(this->VC, wheelId);
      spoke = wheel.Spokes;
      for (spokeNum = 0; spokeNum < wheel.NumSpokes; ++spokeNum, ++spoke)
      {
        // Make sure to visit this spoke only once when (v0<v1). Also take
        // into account region ids: those marked background are not
        // evaluated since they do produce a hull (and hence spokes).
        if (wheelId < spoke->NeiId && lMap->IsLabelValue(spoke->NeiId))
        {
          neighborWheel.Initialize(this->VC, spoke->NeiId);
          // Check for unidirectional degeneracy or singleton edge.
          if (!this->IsBiDirectional(wheelId, neighborWheel))
          { // Bidirectional connected if (v0->v1) and (v1->v0)
            this->NonBidirectional.Local()++;
            this->ThreadAllValid.Local() = 0;
          }
          else if (wheel.NumSpokes == 1 || neighborWheel.NumSpokes == 1)
          {
            this->Singletons.Local()++;
            this->ThreadAllValid.Local() = 0;
          }
        } // process valid edge only once
      }   // over all spokes for this wheel
    }     // for all wheels
  }

  // Roll up validation
  void Reduce()
  {
    this->AllValid = 1;
    for (auto& localValid : this->ThreadAllValid)
    {
      if (localValid == 0)
      {
        this->AllValid = 0;
        break;
      }
    }

    this->NumNonBidirectional = 0;
    for (auto& localNonBi : this->NonBidirectional)
    {
      this->NumNonBidirectional += localNonBi;
    }

    this->NumSingletons = 0;
    for (auto& localSingletons : this->Singletons)
    {
      this->NumSingletons += localSingletons;
    }

    delete this->LMap.Local();
  }

  static void Execute(VCore* vc)
  {
    ValidateAdjacencyGraph validate(vc);
    vtkSMPTools::For(0, vc->NPts, validate);
    cout << "All Valid: " << (validate.AllValid ? "True\n" : "False\n");
    if ( !validate.AllValid )
    {
      cout << "Not Bidirectional: " << validate.NumNonBidirectional << "\n";
    }
  }

}; // ValidateAdjacencyGraph

// Superclass for classes that produce VTK output. Note that the output
// classes must be consistent with the information gathered previously or
// memory issues will result.
struct VOutput
{
  const VCore* VC;
  double* OutPoints;
  vtkIdType* Conn;
  vtkIdType* ConnOffsets;
  vtkIdType* CellScalars; // 2-tuple regions on either side

  VOutput(const VCore* vc)
    : VC(vc)
    , OutPoints(nullptr)
    , Conn(nullptr)
    , ConnOffsets(nullptr)
    , CellScalars(nullptr)
  {
  }

  // Add a point to the output
  void AddPoint(vtkIdType ptId, double* x)
  {
    double* p = this->OutPoints + 3 * ptId;
    *p++ = x[0];
    *p++ = x[1];
    *p = x[2];
  }

  // Add a merged point to the output. We just write
  // the value of the first vertex hull point - it's possible
  // to average these conincident points - maybe if necessary.
  void AddMergedPoint(
    const MergeMapType& mergeMap, PtsWrittenFlags& ptsWritten, vtkIdType ptId, double* x)
  {
    vtkIdType pId = mergeMap[ptId];
    if (!ptsWritten[pId])
    {
      double* p = this->OutPoints + 3 * pId;
      *p++ = x[0];
      *p++ = x[1];
      *p = x[2];
      ptsWritten[pId] = 1;
    }
  }

  // Add a primitive cell to the output. This should be
  // followed by AddPrimPoint() calls.
  void AddPrim(vtkIdType primId, vtkIdType connOffset) { this->ConnOffsets[primId] = connOffset; }

  // Add a primitive cell point to the output
  void AddPrimPoint(vtkIdType connOffset, vtkIdType ptId) { this->Conn[connOffset] = ptId; }

  // Add a merged primitive cell point to the output
  void AddMergedPrimPoint(const MergeMapType& mergeMap, vtkIdType connOffset, vtkIdType ptId)
  {
    vtkIdType pId = mergeMap[ptId];
    this->Conn[connOffset] = pId;
  }

}; // VOutput

// Class responsible for generating output polydata.
struct SurfaceOutput : public VOutput
{
  vtkPolyData* Output;
  PtsWrittenFlags* PtsWritten;

  SurfaceOutput(const VCore* vc, vtkPolyData* output, PtsWrittenFlags* ptsWritten)
    : VOutput(vc)
    , Output(output)
    , PtsWritten(ptsWritten)
  {
  }

  // Retrieve information for a specified hull. Invoke this after the prefix sum.
  void GetSurfaceInformation(vtkIdType ptId, vtkIdType& numPts, vtkIdType& numPrims,
    vtkIdType& connSize, vtkIdType& startPtId, vtkIdType& startPrimId, vtkIdType& startConn)
  {
    const VCore* vc = this->VC;
    numPts = (vc->SurfInfo[ptId + 1].NumPts - vc->SurfInfo[ptId].NumPts);
    numPrims = (vc->SurfInfo[ptId + 1].NumPrims - vc->SurfInfo[ptId].NumPrims);
    connSize = (vc->SurfInfo[ptId + 1].ConnSize - vc->SurfInfo[ptId].ConnSize);
    startPtId = vc->SurfInfo[ptId].NumPts;
    startPrimId = vc->SurfInfo[ptId].NumPrims;
    startConn = vc->SurfInfo[ptId].ConnSize;
  }

  // Produce polygonal output for the generating point specified.
  void ProduceSurfacePrims(vtkIdType threadId, vtkIdType ptId, HullVertexType::iterator& pItr,
    CellConnType::iterator& cItr)
  {
    // Retrieve offset information
    const VCore* vc = this->VC;
    vtkIdType numPts, numPrims, connSize;
    vtkIdType startPtId, startPrimId, startConn;
    this->GetSurfaceInformation(
      ptId, numPts, numPrims, connSize, startPtId, startPrimId, startConn);

    // If nothing is to be produced, return.
    if (numPrims <= 0)
    {
      return;
    }

    // Might need this to mark one side of a surface primitive outside.
    int background = this->VC->BackgroundLabel;

    // Point merging may be in effect
    bool merging = vc->Smoothing || vc->MergePoints;
    const MergeMapType& mergeMap = vc->MergeMap;
    PtsWrittenFlags& ptsWritten = *(this->PtsWritten);

    // Output the points
    vtkIdType pId = startPtId;
    if (merging)
    {
      for (int i = 0; i < numPts; ++i, ++pId, ++pItr)
      {
        this->AddMergedPoint(mergeMap, ptsWritten, pId, pItr->X);
      }
    }
    else
    {
      for (int i = 0; i < numPts; ++i, ++pId, ++pItr)
      {
        this->AddPoint(pId, pItr->X);
      }
    }

    // Output the cell connectivity. Note that the cell point ids need to be
    // transformed into global point id space. Also output optional cell data.
    vtkIdType primId = startPrimId;
    for (int i = 0; i < numPrims; ++primId, ++i)
    {
      this->AddPrim(primId, startConn);
      vtkIdType numPrimPts = *cItr++;
      vtkIdType backfaceId = *cItr++;
      if (merging)
      {
        for (int j = 0; j < numPrimPts; ++j)
        {
          this->AddMergedPrimPoint(mergeMap, startConn++, startPtId + *cItr++);
        }
      }
      else
      {
        for (int j = 0; j < numPrimPts; ++j)
        {
          this->AddPrimPoint(startConn++, startPtId + *cItr++);
        }
      }

      // Scalars are 2-tuples, region ids on either side of face prim.
      // Order the tuples so that (s0<s1).
      vtkIdType s0 = this->VC->RegionIds->GetValue(ptId);
      vtkIdType s1 = (backfaceId >= 0 ? this->VC->RegionIds->GetValue(backfaceId) : background);
      // if (s0 > s1 && s1 != background) // make sure s1 is non-outside region
      // {
      //   std::swap(s0, s1);
      // }
      this->CellScalars[2 * primId] = s0;
      this->CellScalars[2 * primId + 1] = s1;
    } // for all output cell primitives
  }

  // Each thread transforms and writes its own data.
  void operator()(vtkIdType threadId, vtkIdType endThreadId)
  {
    const BatchManager& batcher = this->VC->Batcher;
    bool isFirst = vtkSMPTools::GetSingleThread();
    vtkIdType checkAbortInterval = std::min((endThreadId - threadId) / 10 + 1, (vtkIdType)1000);

    // Loop over all threads
    for (; threadId < endThreadId; ++threadId)
    {
      // Support algorithm interrupts
      if (threadId % checkAbortInterval == 0)
      {
        if (isFirst)
        {
          this->VC->Filter->CheckAbort();
        }
        if (this->VC->Filter->GetAbortOutput())
        {
          break;
        }
      }

      // Get the current local thread data. Also get indices into
      // the local data
      LocalDataType& localData = *(this->VC->ThreadMap[threadId]);
      HullVertexType::iterator pItr = localData.LocalPoints.begin();
      CellConnType::iterator cItr = localData.LocalCellConn.begin();

      // Loop over the batches that the current thread processed earlier. The batches
      // are ordered and consistent with the local data vectors.
      for (auto& batchInfo : localData.LocalBatches)
      {
        vtkIdType ptId, endPtId;
        batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId);
        for (; ptId < endPtId; ++ptId) // output all data in this batch
        {
          this->ProduceSurfacePrims(threadId, ptId, pItr, cItr);
        } // for all points in this batch
      }   // for all batches
    }     // for all threads
  }       // operator()

  // A factory method to instantiate and threaded execute an instance
  // of SurfaceOutput to produce polygonal output.
  static void Execute(const VCore* vc, vtkPolyData* output)
  {
    // Grab the global surface information.
    const SurfaceInformationType& info = vc->SurfInfo;

    // Create the output dataset arrays (points and cells) and allocate them.
    // The number of points varies depending on whether point merging has been
    // performed.
    vtkNew<vtkPoints> outPts;
    outPts->SetDataTypeToDouble();
    std::unique_ptr<PtsWrittenFlags> ptsWritten;
    if (vc->MergePoints || vc->Smoothing) // point merging needed
    {
      ptsWritten = std::make_unique<PtsWrittenFlags>(vc->NumMergedPts, 0);
      outPts->SetNumberOfPoints(vc->NumMergedPts);
    }
    else // no point merging
    {
      outPts->SetNumberOfPoints(info[vc->NPts].NumPts);
    }

    // Instantiate the surface output class.
    SurfaceOutput so(vc, output, ptsWritten.get());
    so.OutPoints = vtkDoubleArray::FastDownCast(outPts->GetData())->GetPointer(0);

    // The polygonal faces are assembled manually from the connectivity list and
    // offsets.
    vtkNew<vtkIdTypeArray> conn;
    conn->SetNumberOfTuples(info[vc->NPts].ConnSize);
    so.Conn = conn->GetPointer(0);
    vtkNew<vtkIdTypeArray> offsets;
    offsets->SetNumberOfTuples(info[vc->NPts].NumPrims + 1);
    so.ConnOffsets = offsets->GetPointer(0);
    so.ConnOffsets[info[vc->NPts].NumPrims] = info[vc->NPts].ConnSize; // cap off the offsets array

    // Assemble the output
    vtkNew<vtkCellArray> prims;
    prims->SetData(offsets, conn);
    output->SetPoints(outPts);
    output->SetPolys(prims);

    // Generate the output cell data 2-tuple, noting region ids on either
    // side of each polygonal face.
    vtkNew<vtkIdTypeArray> cellScalars;
    cellScalars->SetName("Surface Net Scalars");
    cellScalars->SetNumberOfComponents(2);
    cellScalars->SetNumberOfTuples(info[vc->NPts].NumPrims);
    int idx = output->GetCellData()->AddArray(cellScalars);
    output->GetCellData()->SetActiveAttribute(idx, vtkDataSetAttributes::SCALARS);
    so.CellScalars = cellScalars->GetPointer(0);

    // Now parallel thread the creation of the surface output.
    vtkSMPTools::For(0, vc->NumThreadsUsed, so);
  };

}; // SurfaceOutput

// This functor transforms a convex polyhedral mesh into triangles.
struct TransformMesh
{
  // The previous (old) output to be triangulated
  vtkIdType* OOPtr;
  vtkIdType* OCPtr;
  vtkIdType* OSPtr;

  // The new triangles and scalars.
  vtkIdType* OPtr;
  vtkIdType* CPtr;
  vtkIdType* SPtr;

  TransformMesh(vtkIdType* ooPtr, vtkIdType* ocPtr, vtkIdType* osPtr, vtkIdType* oPtr,
    vtkIdType* cPtr, vtkIdType* sPtr)
    : OOPtr(ooPtr)
    , OCPtr(ocPtr)
    , OSPtr(osPtr)
    , OPtr(oPtr)
    , CPtr(cPtr)
    , SPtr(sPtr)
  {
  }

  // Triangulate cells. Used a ladder pattern: it's a little better for
  // smoothing.
  void operator()(vtkIdType cellId, vtkIdType endCellId)
  {
    // Traverse over existing input cells (convex polygons). Transform
    // these into triangles.
    for (; cellId < endCellId; ++cellId)
    {
      // Grab the current points and cell.
      vtkIdType currentOffset = this->OOPtr[cellId];
      vtkIdType nextOffset = this->OOPtr[cellId + 1];
      vtkIdType npts = nextOffset - currentOffset;
      vtkIdType numTris = npts - 2;
      vtkIdType* pts = this->OCPtr + currentOffset;
      vtkIdType* s = this->OSPtr + (2 * cellId);

      // Prepare to generate new triangles.
      vtkIdType* newTris = this->CPtr + 3 * (currentOffset - 2 * cellId);
      vtkIdType* newS = this->SPtr + 2 * (currentOffset - 2 * cellId);

      // Ladder triangulate the cell. Two passes are used: for
      // the left side, and then right side triangles.
      for (int t = 0; t < std::ceil(static_cast<double>(numTris) / 2.0); ++t)
      {
        *newTris++ = pts[t];
        *newTris++ = pts[t + 1];
        *newTris++ = pts[npts - 1 - t];
        *newS++ = s[0];
        *newS++ = s[1];
      }
      for (int t = 0; t < (numTris / 2); ++t)
      {
        *newTris++ = pts[t + 1];
        *newTris++ = pts[npts - 2 - t];
        *newTris++ = pts[npts - 1 - t];
        *newS++ = s[0];
        *newS++ = s[1];
      }
    }
  }

  static void Execute(int outputMeshType, vtkPolyData* output)
  {
    if (outputMeshType == vtkGeneralizedSurfaceNets3D::MESH_TYPE_POLYGONS)
    {
      return; // nothing needs to be done
    }

    // Generate triangles.
    vtkCellArray* outPolys = output->GetPolys();
    vtkIdType numPolys = output->GetNumberOfCells();
    vtkIdTypeArray* outOffsets = vtkIdTypeArray::FastDownCast(outPolys->GetOffsetsArray());
    vtkIdType* ooPtr = outOffsets->GetPointer(0);
    vtkIdTypeArray* outConn = vtkIdTypeArray::FastDownCast(outPolys->GetConnectivityArray());
    vtkIdType* ocPtr = outConn->GetPointer(0);
    vtkIdTypeArray* outScalars = vtkIdTypeArray::FastDownCast(output->GetCellData()->GetScalars());
    vtkIdType* osPtr = outScalars->GetPointer(0);

    // Determine the number of output triangles, and set new offsets. A
    // simple calculation determines the number of output triangles.
    vtkIdType numTris = ooPtr[numPolys] - (2 * numPolys);

    vtkNew<vtkIdTypeArray> offsets;
    offsets->SetNumberOfTuples(numTris + 1);
    vtkIdType* oPtr = offsets->GetPointer(0);
    vtkIdType oId = (-3); // lambda increments then returns
    std::generate(oPtr, (oPtr + numTris + 1), [&oId] { return oId += 3; });
    oPtr[numTris] = 3 * numTris; // cap it off

    vtkNew<vtkIdTypeArray> conn;
    conn->SetNumberOfTuples(numTris * 3);
    vtkIdType* cPtr = conn->GetPointer(0);

    vtkNew<vtkIdTypeArray> cellScalars;
    cellScalars->SetName("Surface Net Scalars");
    cellScalars->SetNumberOfComponents(2);
    cellScalars->SetNumberOfTuples(numTris);
    vtkIdType* sPtr = cellScalars->GetPointer(0);

    // Threaded generate the triangle connectivity and the scalars.
    TransformMesh tm(ooPtr, ocPtr, osPtr, oPtr, cPtr, sPtr);
    vtkSMPTools::For(0, numPolys, 5000, tm);

    // Assemble everything
    vtkNew<vtkCellArray> newPolys;
    newPolys->SetData(offsets, conn);
    output->SetPolys(newPolys);
    int idx = output->GetCellData()->AddArray(cellScalars);
    output->GetCellData()->SetActiveAttribute(idx, vtkDataSetAttributes::SCALARS);
  } // Execute

}; // TransformMesh

} // anonymous namespace

//================= Begin VTK class proper =====================================
//------------------------------------------------------------------------------
// Construct object
vtkGeneralizedSurfaceNets3D::vtkGeneralizedSurfaceNets3D()
{
  this->Labels = vtkSmartPointer<vtkContourValues>::New();
  this->BackgroundLabel = (-100);

  this->BoundaryCapping = true;
  this->MergePoints = true;

  this->Smoothing = true;
  this->Smoother = vtkSmartPointer<vtkConstrainedSmoothingFilter>::New();
  this->Smoother->SetNumberOfIterations(30);
  this->Smoother->SetRelaxationFactor(0.5);
  this->Smoother->SetConstraintDistance(0.01);
  this->GenerateSmoothingStencils = true;
  this->SmoothingConstraints[0] = 0;
  this->SmoothingConstraints[1] = 0;
  this->SmoothingConstraints[2] = 0;
  this->SmoothingConstraints[3] = 0;

  this->OutputMeshType = MESH_TYPE_DEFAULT;

  this->Padding = 0.001;
  this->Validate = false;
  this->Locator = vtkSmartPointer<vtkStaticPointLocator>::New();
  this->Locator->SetNumberOfPointsPerBucket(2);
  this->PointOfInterest = (-1);
  // this->PointsOfInterest empty on instantiation
  this->MaximumNumberOfHullClips = VTK_ID_MAX;
  this->BatchSize = 1000;
  this->NumberOfThreadsUsed = 0;
  this->SpeedTest = false;

  // By default process active point scalars to obtain region ids
  this->SetInputArrayToProcess(
    0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, vtkDataSetAttributes::SCALARS);
}

//------------------------------------------------------------------------------
int vtkGeneralizedSurfaceNets3D::RequestData(vtkInformation* vtkNotUsed(request),
  vtkInformationVector** inputVector, vtkInformationVector* outputVector)
{
  // get the info objects
  vtkInformation* inInfo = inputVector[0]->GetInformationObject(0);
  vtkInformation* outInfo0 = outputVector->GetInformationObject(0);

  // get the input and output
  vtkPointSet* input = vtkPointSet::SafeDownCast(inInfo->Get(vtkDataObject::DATA_OBJECT()));
  vtkPolyData* output = vtkPolyData::SafeDownCast(outInfo0->Get(vtkDataObject::DATA_OBJECT()));

  vtkDebugMacro(<< "Generating 3D Generalized Surface Net");

  // Check the input, at least one point is needed.
  vtkIdType pId, numPts;
  vtkPoints* inPoints;
  if ((inPoints = input->GetPoints()) == nullptr || (numPts = inPoints->GetNumberOfPoints()) < 1)
  {
    vtkDebugMacro("Cannot tessellate; need at least 1 input point");
    return 1;
  }

  // Input points must be of type double
  vtkSmartPointer<vtkPoints> tPoints;
  if (inPoints->GetDataType() == VTK_DOUBLE)
  { // fast path no conversion
    tPoints = inPoints;
  }
  else
  { // convert points to double
    tPoints = vtkSmartPointer<vtkPoints>::New();
    tPoints->SetDataTypeToDouble();
    tPoints->SetNumberOfPoints(numPts);
    for (pId = 0; pId < numPts; ++pId)
    {
      tPoints->SetPoint(pId, inPoints->GetPoint(pId));
    }
  }

  // Temporary data object holds points to be tessellated
  vtkNew<vtkPolyData> tInput;
  tInput->SetPoints(tPoints);

  vtkNew<vtkTimerLog> timer;
  timer->StartTimer();

  // A locator is used to locate closest points.
  if (!this->Locator)
  {
    vtkErrorMacro(<< "Point locator required\n");
    return 0;
  }
  this->Locator->SetDataSet(tInput);
  this->Locator->BuildLocator();
  this->Locator->StaticOn();

  // Computational bounds and the padded bounding box
  double length = input->GetLength();
  double padding = this->Padding * length;

  // Region ids can be used to control which input points are processed.
  // A region id < 0 means that the associated point is "outside" and does
  // not contribute to the output. We can use this capability to process a
  // specified "PointOfInterest" (if any). Otherwise, we check the input for
  // segmented regions via a regions ids array.
  //
  // If region ids are provided,  array must be a single component tuple,
  // signed integer of type vtkIntArray with the number of tuples == number
  // of input points. (Implementation note: this could be expanded with
  // templates - not sure its worth the object bloat.)
  vtkSmartPointer<vtkIntArray> regionIds;

  // Limit processing to points of interested if so specified.
  if ((this->PointOfInterest >= 0 && this->PointOfInterest < numPts) || this->PointsOfInterest)
  {
    regionIds = vtkSmartPointer<vtkIntArray>::New();
    regionIds->SetName("Points of Interest");
    regionIds->SetNumberOfTuples(numPts);
    vtkSMPTools::Fill(regionIds->GetPointer(0), regionIds->GetPointer(0) + numPts, -100);
    if (this->PointOfInterest >= 0)
    {
      regionIds->SetValue(this->PointOfInterest, numPts); // mark POI in region numPts
    }
    if (this->PointsOfInterest)
    {
      vtkIdType numPOI = this->PointsOfInterest->GetNumberOfTuples();
      for (vtkIdType i = 0; i < numPOI; ++i)
      {
        vtkIdType poi = this->PointsOfInterest->GetValue(i);
        if (poi >= 0 && poi < numPts)
        {
          regionIds->SetValue(poi, numPts); // mark POI in region numPts
        }
      }
    }
  }
  else
  {
    vtkDataArray* rIds = this->GetInputArrayToProcess(0, inputVector);
    regionIds = vtkIntArray::FastDownCast(rIds);
    if (rIds && !regionIds)
    {
      vtkWarningMacro("Region Ids array must be of type vtkIntArray");
      regionIds = ConvertRegionLabels(rIds);
    }
    if (regionIds)
    {
      if (regionIds->GetNumberOfComponents() > 1)
      {
        vtkErrorMacro("Region Ids must have 1 component");
        regionIds = nullptr;
      }
    }
    // Surface nets requires region ids
    if ( !regionIds )
    {
      vtkErrorMacro("Region Ids array must be defined");
      return 1;
    }
  }

  timer->StopTimer();
  double binTime = timer->GetElapsedTime();

  // Process the points to generate Voronoi information, including the adjaceny
  // (wheels and spokes) data structure. Information is also gathered to allocate
  // memory for the output, and then generate the VTK filter output.
  timer->StartTimer();

  std::unique_ptr<VCore> vc = VCore::Execute(this->Locator, tPoints, regionIds, padding,
    this->MaximumNumberOfHullClips, this->NumberOfThreadsUsed, this);

  timer->StopTimer();
  double vorTime = timer->GetElapsedTime();

  // Done generating hulls; return if Voronoi speed test.
  if (this->SpeedTest)
  {
    cout << "Total time: " << (binTime+vorTime) << endl;
    this->Locator->StaticOff();
    this->Locator->FreeSearchStructure();
    return 1;
  }

  timer->StartTimer();
  // Optionally validate the adjacency graph (wheels/spokes)
  if (this->Validate)
  {
    ValidateAdjacencyGraph::Execute(vc.get());
  }

  // If smoothing and/or point merging is requested, composite the
  // topological point 4-tuples, sort them, and then create a point
  // renumbering map. We do this prior to creating output points and
  // surface primitives so that when they are created, we can renumber them
  // appropriately.
  if (this->MergePoints || this->Smoothing)
  {
    ProduceMergingInfo pmi(vc.get());
    vtkSMPTools::For(0, vc->NumThreadsUsed, pmi);
  }

  // With the information gathered, now build the surface net. This produces output
  // convex polyhedra.
  SurfaceOutput::Execute(vc.get(), output);

  timer->StopTimer();
  double surTime = timer->GetElapsedTime();
  timer->StartTimer();

  // For smoothing, it's best to convert the mesh to triangles.
  if ((this->Smoothing && this->OutputMeshType != MESH_TYPE_POLYGONS) ||
    (!this->Smoothing && this->OutputMeshType == MESH_TYPE_TRIANGLES))
  {
    TransformMesh::Execute(this->OutputMeshType, output);
  }

  // If smoothing is enabled, then invoke the filter and shallow copy its output
  // to this filter's output. Make sure there is output.
  if (this->Smoothing && output->GetNumberOfPoints() > 0)
  {
    this->Smoother->SetInputData(output);
    if (this->GenerateSmoothingStencils)
    {
      vtkNew<vtkCellArray> stencils;
      VCore::ProduceStencils::Execute(vc.get(),output,this->SmoothingConstraints,
                                      stencils.Get());
      this->Smoother->SetSmoothingStencils(stencils);
    }
    else
    {
      // Let the smoothing filter compute stencils
      this->Smoother->SetSmoothingStencils(nullptr);
    }
    this->Smoother->Update();
    vtkPolyData* smoothOutput = vtkPolyData::SafeDownCast(this->Smoother->GetOutput());
    output->ShallowCopy(smoothOutput);
  } // if Smoothing

  // Make sure the locator returns to a normal processing mode.
  this->Locator->StaticOff();
  this->Locator->FreeSearchStructure();

  timer->StopTimer();
  double smoothTime = timer->GetElapsedTime();

  std::cout << std::fixed;
  std::cout << std::setprecision(2);
  double totalTime = (binTime+vorTime+surTime+smoothTime);
  cout << "Total time: " << totalTime << endl;
  cout << "\tBinning: " << (binTime/totalTime)*100. << endl;
  cout << "\tVoronoi: " << (vorTime/totalTime)*100. << endl;
  cout << "\tSurface: " << (surTime/totalTime)*100. << endl;
  cout << "\tSmoothing: " << (smoothTime/totalTime)*100. << endl;

  return 1;
} // RequestData

//------------------------------------------------------------------------------
int vtkGeneralizedSurfaceNets3D::FillInputPortInformation(int, vtkInformation* info)
{
  info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkPointSet");
  return 1;
}

//------------------------------------------------------------------------------
// Overload standard modified time function. Since users have access to
// the locator, smoother, and contour labels, we need to take into account
// the modified time of each instance.
vtkMTimeType vtkGeneralizedSurfaceNets3D::GetMTime()
{
  vtkMTimeType mTime = this->Superclass::GetMTime();
  vtkMTimeType labelsTime = this->Labels->GetMTime();
  vtkMTimeType locatorTime = this->Locator->GetMTime();
  vtkMTimeType smootherTime = this->Smoother->GetMTime();

  mTime = (mTime > labelsTime ? mTime : labelsTime);
  mTime = (mTime > locatorTime ? mTime : locatorTime);
  mTime = (mTime > smootherTime ? mTime : smootherTime);

  return mTime;
}

//------------------------------------------------------------------------------
void vtkGeneralizedSurfaceNets3D::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  this->Labels->PrintSelf(os, indent.GetNextIndent());

  os << indent << "Boundary Capping: " << (this->BoundaryCapping ? "On\n" : "Off\n");
  os << indent << "Merge Points: " << (this->MergePoints ? "On\n" : "Off\n");

  os << indent << "Smoothing: " << (this->Smoothing ? "On\n" : "Off\n");
  os << indent << "Smoother: " << this->Smoother.Get() << endl;
  os << indent << "Generate Smoothing Stencils: "
     << (this->GenerateSmoothingStencils ? "On\n" : "Off\n");

  os << indent << "Output Mesh Type: " << this->OutputMeshType << endl;

  os << indent << "Padding: " << this->Padding << "\n";
  os << indent << "Validate: " << (this->Validate ? "On\n" : "Off\n");
  os << indent << "Locator: " << this->Locator << "\n";
  os << indent << "Point Of Interest: " << this->PointOfInterest << "\n";
  os << indent << "Points Of Interest: " << this->PointsOfInterest << "\n";
  os << indent << "Maximum Number Of Hull Clips: " << this->MaximumNumberOfHullClips << "\n";
  os << indent << "Batch Size: " << this->BatchSize << "\n";

  os << indent << "Speed Test: " << (this->SpeedTest ? "On\n" : "Off\n");
}

VTK_ABI_NAMESPACE_END
