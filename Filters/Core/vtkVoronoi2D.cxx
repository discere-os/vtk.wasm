// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkVoronoi2D.h"

#include "vtkCellArray.h"
#include "vtkCellData.h"
#include "vtkDelaunay2D.h"
#include "vtkDoubleArray.h"
#include "vtkIdTypeArray.h"
#include "vtkInformation.h"
#include "vtkInformationVector.h"
#include "vtkLocatorInterface.h"
#include "vtkMath.h"
#include "vtkObjectFactory.h"
#include "vtkPlane.h"
#include "vtkPointData.h"
#include "vtkPolyData.h"
#include "vtkSMPThreadLocalObject.h"
#include "vtkSMPTools.h"
#include "vtkStreamingDemandDrivenPipeline.h"
#include "vtkTransform.h"

#include <random>
#include <vector>

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkVoronoi2D);

//------------------------------------------------------------------------------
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

// Evaluate the 2D line equation. Normal n is expected to be a unit
// normal. The point o is a point on the line (typically the midpoint between
// two Voronoi points).
double EvaluateLine(double x[2], double o[2], double n[2])
{
  return ((x[0] - o[0]) * n[0] + (x[1] - o[1]) * n[1]);
}

//======= These structs and methods are for topologically merging points.

// The struct TopoCoord is the coordinate of a Voronoi tile vertex/point
// represented in terms of a 3-tuple: the three neighboring Voronoi generators
// which produce the tile vertex. The components of the 3-tuple are sorted in
// ascending order. It just so happens that due to the dual relationship of
// Voronoi and Delaunay, the TopoCoord also defines a Delaunay triangle,
// and the x-y point corresponding to the vertex/point position is the
// circumcenter of the triangle.
struct TopoCoord
{
  // Three points defining a topological coord tuple / Delaunay tet. std::array
  // has some nice properties including being easily sortable.
  std::array<vtkIdType, 3> Ids; // three points defining a topological tuple

  // Various flavors of constructors
  TopoCoord()
    : Ids{ 0 }
  {
  }
  TopoCoord(vtkIdType v0, vtkIdType v1, vtkIdType ptId)
    : Ids{ v0, v1, ptId }
  {
    std::sort(this->Ids.data(), this->Ids.data() + this->Ids.size());
  }

  // Copy constructor assumes that tuple ids are already sorted.
  TopoCoord(const TopoCoord& tt) { this->Ids = tt.Ids; }

  // Operator< used to support a subsequent sort operation of the 4-tuples
  // (used for uniquely identifying and producing a topologcally coincident
  // point).
  bool operator<(const TopoCoord& tuple) const { return this->Ids < tuple.Ids; }
}; // TopoCoord

// The struct DelTri is the ordered connectivity of a Delaunay traingle.
// It is used when producing an output Delaunay triangulation. Note that unlike
// TopoCoord, we do not sort the tuple because we want to preserve the winding
// order (consistent with the normal).
struct DelTri
{
  // Three points defining a triangle.
  std::array<vtkIdType, 3> Ids;

  // The tuple (v0,v1,v2) is expected to be ordered. We presume v0 is the
  // id of the generating tile which produced the Delaunay triangle.
  DelTri(vtkIdType v0, vtkIdType v1, vtkIdType v2)
    : Ids{ v0, v1, v2 }
  {
  }

  // Copy constructor
  DelTri(const DelTri& tt) { this->Ids = tt.Ids; }
}; // DelTri

// The MergeTuple is used to keep track of the ids of the tile vertices that
// produce a corresponding TopoCoord. All tile vertices with the same
// TopoCoord are topologically coincident.
struct MergeTuple : public TopoCoord
{
  vtkIdType TileVId; // the id of the tile vertex that produced this tuple

  MergeTuple()
    : TileVId(-1)
  {
  }
  bool operator!=(const MergeTuple& mt) const { return (this->Ids != mt.Ids); }
}; // MergeTuple

using TopoCoordType = std::vector<TopoCoord>;   // topological coordinates
using DelTriType = std::vector<DelTri>;         // Delaunay triangles
using MergeTupleType = std::vector<MergeTuple>; // support point merging/smoothing
using MergeMapType = std::vector<vtkIdType>;    // maps point ids

// The data structure for representing a Voronoi tile vertex and implicitly,
// a Voronoi tile edge. The tile vertex has a position X, and the current
// value of the half-space clipping function. In the counterclockwise direction,
// the PointId refers to the point id in the neighboring tile that, together
// with this tile's point id, produced a tile edge between the two points
// (i.e., a spoke). The radius**2 is computed on demand, including being
// clipped by the bounding box to reduce the size of the Flower neighborhood
// metric with large padding.
struct VVertex
{
  double X[2];       // position of this vertex
  vtkIdType PointId; // generating point id for the associated edge
  double Val;        // current value of the current half-space clipping function
  double R2;         // Radius**2 of circumcircle / flower petal

  VVertex(double tileX[2], double x[2], vtkIdType ptId)
    : X{ x[0], x[1] }
    , PointId(ptId)
    , Val(0.0)
    , R2(-1)
  {
    this->R2 = ((this->X[0] - tileX[0]) * (this->X[0] - tileX[0]) +
                (this->X[1] - tileX[1]) * (this->X[1] - tileX[1]));
  }

  VVertex(const VVertex& v) = default;
};

// Typedefs defined for convenience.
using VertexRingType = std::vector<VVertex>;
using VertexRingIterator = std::vector<VVertex>::iterator;

// Represent information about the Voronoi flower and circumflower. This is
// used to control the neighborhood point search process.
bool SortVPoints(VVertex* p0, VVertex* p1) { return (p0->R2 > p1->R2); }
struct FlowerMetric
{
  double MinRadius2;     // Minimum petal radius**2
  double MaxRadius2;     // Maximum petal radius**2
  double CircumFlower2;  // 4*MaxRadius2 or (2*MaxRadius)**2
  std::vector<VVertex*> SortP;
  vtkSmartPointer<vtkDoubleArray> Petals; // Flower petals w/ radii > annulus radius

  FlowerMetric()
    : CircumFlower2(0.0)
    , MinRadius2(0.0)
    , MaxRadius2(0.0)
  {
    this->SortP.reserve(256);
    this->Petals = vtkSmartPointer<vtkDoubleArray>::New();
    this->Petals->SetNumberOfComponents(3); //x-y-R2
    this->Petals->Allocate(256); //initial allocation
  }

  // Return the Voronoi flower represented by an array of spheres.
  vtkDoubleArray* GetPetals() { return this->Petals; }

  // Update the bounding Voronoi circumflower.
  double UpdateCircumFlower(VertexRingType& verts)
  {
    this->MinRadius2 = VTK_FLOAT_MAX;
    this->MaxRadius2 = VTK_FLOAT_MIN;

    // Determine the circumflower and minimal sphere radius by
    // checking against each of the flower petals.
    for (const auto& v : verts)
    {
      double r2 = v.R2;
      this->MinRadius2 = std::min(r2, this->MinRadius2);
      this->MaxRadius2 = std::max(r2, this->MaxRadius2);
    }
    this->CircumFlower2 = (4.0 * this->MaxRadius2); // (2*(max petal radius))**2
    return this->CircumFlower2;
  }

  // Update the flower petals which are passed off to the locator.
  // Only petals which exend past the minimal radius of the annular
  // request are added to the list of petals. It is presumed that
  // UpdateCircumFlower() has been invoked previously.
  void UpdatePetals(VertexRingType& verts, double annulusR2)
  {
    // If the radii of the flower spheres (petals) is highly variable (which
    // occurs when the spacing of points is highly variable), then there is
    // likely a lot of empty search space. Only add flower petals which extend
    // past the outer annulus request boundary. These petals are used to further
    // limit the point search space.
    this->Petals->Reset();

    constexpr double SphereRatio = 2.5, SphereRatio2 = SphereRatio*SphereRatio;
    if ( this->MinRadius2 > 0 &&
         ((this->MaxRadius2 / this->MinRadius2) < SphereRatio2) )
    {
      return; //it's not worth using the petals
    }

    constexpr double LargeSphereRatio = 0.4;
    int maxLargeSpheres = LargeSphereRatio * verts.size();

    this->SortP.clear();
    double minR2=VTK_FLOAT_MAX, maxR2=VTK_FLOAT_MIN;
    for (auto& v : verts)
    {
      // (2*R)**2 >= annulus request radius**2
      if ( (4*v.R2) >= annulusR2 )
      {
        minR2 = std::min(v.R2, minR2);
        maxR2 = std::max(v.R2, maxR2);
        this->SortP.emplace_back(&v);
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
        this->Petals->InsertNextTuple3(pt->X[0],pt->X[1],pt->R2);
      }
    } //it's worth using large sphere culling

    return;
  }
}; // FlowerMetric

// The following represents the convex Voronoi tile defined by an ordered
// (counterclockwise) ring of vertices. Note that during half-space clipping,
// NewVerts accumulates unclipped vertices and intersection vertices to
// redefine the tile. Use of std::vector.swap() is used between Verts and
// NewVerts to reduce copying.
struct VTile
{
  vtkIdType NPts;                   // total number of points in dataset
  const double* Points;             // input dataset points
  vtkIdType PointId;                // generating tile point id (in tile)
  double TileX[2];                  // generating tile point - x-y coordinates
  VertexRingType Verts;             // counterclockwise ordered loop of vertices
  VertexRingType NewVerts;          // accumulate new vertices to construct the tile
  vtkStaticPointLocator2D* Locator; // locator
  double PaddedBounds[4];           // the domain over which Voronoi is calculated
  double Bounds[4];                 // locator bounds
  int Divisions[2];                 // locator binning dimensions
  double H[2];                      // locator spacing
  double Padding2;                  // Bounding box padding distance
  vtkIdType NumClips;               // The number of clips so far
  FlowerMetric Metric;              // Voronoi flower metric

  // These are for managing degeneracies
  double Tol;
  double Tol2;

  // Instantiate with initial values. Typically tiles consist of 5 to 6
  // vertices. Preallocate for performance.
  VTile()
    : PointId(-1)
    , Locator(nullptr)
  {
    this->TileX[0] = 0.0;
    this->TileX[1] = 0.0;
    this->Verts.reserve(24);
    // Suppress paternalistic compiler warnings
    this->PaddedBounds[0] = this->PaddedBounds[1] = 0.0;
    this->PaddedBounds[2] = this->PaddedBounds[3] = 0.0;
    this->Bounds[0] = this->Bounds[1] = 0.0;
    this->Bounds[2] = this->Bounds[3] = 0.0;
    this->Divisions[0] = this->Divisions[1] = 0;
    this->H[0] = this->H[1] = 0.0;
    this->Padding2 = 1.0;
  }

  // Create an initial tile with a generating point - the resulting tile is
  // just the bounds rectangle, i.e., the four corners of the padded bounds
  // defining the tile containing the generating point. The tile vertices are
  // added in counterclockwise order (i.e., the tile normal is in the
  // z-direction). NOTE: the initial ordering direction of the points
  // controls how all of the tile polygons are generated.
  void Initialize(vtkIdType ptId, const double x[2])
  {
    // The generating tile point.
    this->PointId = ptId;

    // The generating point coordinates for the Voronoi tile.
    this->TileX[0] = x[0];
    this->TileX[1] = x[1];

    // Make sure that the tile is reset (if used multiple times as for
    // example in multiple threads).
    this->Verts.clear();

    // Initialize the number of clips
    this->NumClips = 0;

    // Now for each of the corners of the bounding box, add a tile
    // vertex. Note this is done in counterclockwise ordering. The initial
    // generating point id (<0, [-4,-1]) means that this point is on the
    // boundary. The numbering (-1,-2,-3,-4) corresponds to the top, lhs,
    // bottom, and rhs edges of the bounding box - useful for debugging
    // and trimming the Voronoi Flower when on the boundary.
    double v[2], *bds = this->PaddedBounds;
    v[0] = bds[1];
    v[1] = bds[3];
    this->Verts.emplace_back(VVertex(this->TileX, v, (-1)));

    v[0] = bds[0];
    v[1] = bds[3];
    this->Verts.emplace_back(VVertex(this->TileX, v, (-2)));

    v[0] = bds[0];
    v[1] = bds[2];
    this->Verts.emplace_back(VVertex(this->TileX, v, (-3)));

    v[0] = bds[1];
    v[1] = bds[2];
    this->Verts.emplace_back(VVertex(this->TileX, v, (-4)));

    // The initial tolerance is determined by the first half-space clip.
    // Here we indicate that the tolerance is uninitialized.
    this->Tol = this->Tol2 = (-1); // mark unset
  }

  // Initialize with a convex polygon. The points must be in counterclockwise order
  // (normal in the z-direction). Points must not be coincident. The polygon must be
  // convex.
  void Initialize(
    vtkIdType ptId, const double x[2], vtkPoints* pts, vtkIdType nPts, const vtkIdType* p)
  {
    // The generating tile point
    this->PointId = ptId;

    // The generating point for the Voronoi tile
    this->TileX[0] = x[0];
    this->TileX[1] = x[1];

    // Make sure that the tile is reset.
    this->Verts.clear();

    // Now for each of the points of the polygon, insert a vertex. The initial point
    // id <0 corresponds to the N points of the polygon.
    double v[3];
    for (vtkIdType i = 0; i < nPts; ++i)
    {
      pts->GetPoint(p[i], v);
      this->Verts.emplace_back(VVertex(this->TileX, v, ((i + 1) * (-1))));
    }

    // The initial tolerance is determined by the first half-space clip.
    // Here we indicate that the tolerance is uninitialized.
    this->Tol = this->Tol2 = (-1); // mark unset
  }

  // Convenience methods for moving around the modulo ring of the tile
  // vertices.
  VertexRingIterator Next(VertexRingIterator& itr)
  {
    if (itr == (this->Verts.end() - 1))
    {
      return this->Verts.begin();
    }
    return (itr + 1);
  }

  // Indicate whether the point provided would produce a half-space that
  // would intersect the tile.
  bool IntersectsTile(double x[2])
  {
    // Produce the half-space
    double o[2], normal[2];
    o[0] = (x[0] + this->TileX[0]) / 2.0;
    o[1] = (x[1] + this->TileX[1]) / 2.0;
    normal[0] = x[0] - this->TileX[0];
    normal[1] = x[1] - this->TileX[1];
    vtkMath::Normalize2D(normal);

    // Evaluate all the points of the convex polygon. Positive values indicate
    // an intersection occurs.
    for (auto v = this->Verts.begin(); v != this->Verts.end(); ++v)
    {
      if (EvaluateLine(v->X, o, normal) >= 0.0)
      {
        return true;
      }
    }
    return false;
  }

  // Populate a polydata with the tile. Used to produce output / for
  // debugging.
  void PopulateTileData(vtkPoints* centers, vtkCellArray* tile, vtkDoubleArray* radii)
  {
    vtkIdType nPts = static_cast<vtkIdType>(this->Verts.size());
    centers->SetNumberOfPoints(nPts);
    radii->SetNumberOfTuples(nPts);
    tile->InsertNextCell(static_cast<int>(nPts));

    vtkIdType i = 0;
    double r;
    for (auto v = this->Verts.begin(); v != this->Verts.end(); ++v)
    {
      centers->SetPoint(i, v->X[0], v->X[1], 0.0);
      r = sqrt((v->X[0] - this->TileX[0]) * (v->X[0] - this->TileX[0]) +
        (v->X[1] - this->TileX[1]) * (v->X[1] - this->TileX[1]));
      radii->SetTuple1(i, r);
      tile->InsertCellPoint(i++);
    }
  }

  // Determine whether the provided point is within the Voronoi flower
  // neighborhood metric. Return true if it is; false otherwise.
  bool InFlower(const double p[3])
  {
    // Check against the flower petals
    for (auto &v : this->Verts)
    {
      double fr2 = v.R2;
      double r2 = ((v.X[0] - p[0]) * (v.X[0] - p[0])) + ((v.X[1] - p[1]) * (v.X[1] - p[1]));

      if (r2 <= fr2)
      {
        return true;
      }
    }

    // Point not in the flower
    return false;
  }

  // Clip the convex tile with a 2D half-space line. Return whether there was
  // clip performed or not.
  bool ClipTile(double origin[2], double normal[3], vtkIdType neiPtId)
  {
    // Check to see if a tolerance has been determined. The first clip plane
    // (i.e., the first time this method is invoked for the current
    // tile) will be the closest point to the initial tile (due to radial sort),
    // so it is a good time to define the tolerance for this polygonal tile.
    // Note this means the tolerance is adaptive to point spacing.
    if (this->Tol < 0)
    {
      double e = std::numeric_limits<double>::epsilon();
      this->Tol = 10 * e * sqrt((origin[0]-this->TileX[0])*(origin[0]-this->TileX[0]) +
                                (origin[1]-this->TileX[1])*(origin[1]-this->TileX[1]));
      this->Tol2 = this->Tol * this->Tol;
    }

    // Evaluate all the points of the convex polygon. Positive valued points
    // are eventually clipped away from the tile.
    bool intersection = false;
    for (auto v = this->Verts.begin(); v != this->Verts.end(); ++v)
    {
      v->Val = EvaluateLine(v->X, origin, normal);
      v->Val = ((-this->Tol <= v->Val && v->Val <= this->Tol) ? 0.0 : v->Val);
      if (v->Val > 0)
      {
        intersection = true;
      }
    }
    if (!intersection)
    {
      return false;
    }

    // The tile intersects the half-space line. Add the remaining tile
    // vertices and new intersection points to modify the tile. Care is
    // taken to preserve the counterclockwise vertex ordering.
    this->NewVerts.clear();
    for (auto v = this->Verts.begin(); v != this->Verts.end(); ++v)
    {
      // If the vertex is inside the clip, just add it.
      if (v->Val <= 0.0)
      {
        this->NewVerts.emplace_back(VVertex(*v));
      }

      // Now see if the edge requires clipping. If so, create a new tile
      // vertex. Note that depending on the order of edge, the new vertex
      // has to be treated differently (i.e., the neigboring tile id).
      double t, x[2];
      VertexRingIterator vNext = this->Next(v);
      if ((v->Val <= 0.0 && vNext->Val > 0.0) || (v->Val > 0.0 && vNext->Val <= 0.0))
      {
        t = (-v->Val) / (vNext->Val - v->Val);
        x[0] = v->X[0] + t * (vNext->X[0] - v->X[0]);
        x[1] = v->X[1] + t * (vNext->X[1] - v->X[1]);
        vtkIdType pId = (v->Val < 0.0 ? neiPtId : v->PointId);
        this->NewVerts.emplace_back(VVertex(this->TileX, x, pId));
      } // check for intersecting edge
    }   // clip verts & edges

    // Now just swap the newly added vertices to update the tile.
    this->Verts.swap(this->NewVerts);

    return true;
  } // ClipTile

  /**
   * Insert the next point neighboring point p_j. The method will return
   * true if the v_i is modified as a result of inserting the point. Otherwise
   * the v_i is not modified.
   */
  bool InsertPoint(vtkIdType neiPtId, const double neiPt[3])
  {
    // Order the calculations to obtain the same result.
    double origin[2], normal[2];
    bool negate = false;
    if (neiPtId < this->PointId)
    {
      origin[0] = (neiPt[0] + this->TileX[0]) / 2.0;
      origin[1] = (neiPt[1] + this->TileX[1]) / 2.0;
      normal[0] = neiPt[0] - this->TileX[0];
      normal[1] = neiPt[1] - this->TileX[1];
    }
    else
    {
      origin[0] = (this->TileX[0] + neiPt[0]) / 2.0;
      origin[1] = (this->TileX[1] + neiPt[1]) / 2.0;
      normal[0] = this->TileX[0] - neiPt[0];
      normal[1] = this->TileX[1] - neiPt[1];
      negate = true;
    }
    vtkMath::Normalize2D(normal);
    if (negate)
    {
      normal[0] = (-normal[0]);
      normal[1] = (-normal[1]);
    }

    // Clip the tile with the half-space.
    return this->ClipTile(origin, normal, neiPtId);
  }

  // If spoke pruning is requested, then edges that are "small" relative to
  // the length of the spoke are deleted.
  void Prune(double pruneTol2)
  {
    VertexRingIterator vNext, endItr;
    for (auto v = this->Verts.begin(); v != this->Verts.end(); ++v)
    {
      vNext = this->Next(v);
      double eLen2 = (v->X[0] - vNext->X[0]) * (v->X[0] - vNext->X[0]) +
        (v->X[1] - vNext->X[1]) * (v->X[1] - vNext->X[1]);
      double spokeLen2;
      if (v->PointId >= 0)
      {
        const double* px = this->Points + 3 * v->PointId;
        spokeLen2 = (this->TileX[0] - px[0]) * (this->TileX[0] - px[0]) +
          (this->TileX[1] - px[1]) * (this->TileX[1] - px[1]);
      }
      else
      {
        spokeLen2 = this->Padding2;
      }
      v->Val = eLen2 / spokeLen2;
    }
    // Now remove spokes (if any) and erase them
    endItr = std::remove_if(
      this->Verts.begin(), this->Verts.end(), [&](VVertex& v) { return (v.Val <= pruneTol2); });
    this->Verts.erase(endItr, this->Verts.end());
  }

  // Generate a Voronoi tile by iterative clipping of the tile with nearby
  // points.  Termination of the clipping process occurs when the neighboring
  // points become "far enough" away from the generating point (i.e., the
  // Voronoi Flower neighborhood metric is satisfied).
  bool BuildTile(vtkDist2TupleArray& results, const double* pts, vtkIdType maxClips,
    bool prune, double pruneTol2)
  {
    // Ensure there are clips to be performed.
    if (maxClips <= 0)
    {
      return true;
    }

    const double* v;
    vtkIdType& numClips = this->NumClips;
    vtkIdType ptId, numPts = this->NPts;

    // Request neighboring points around the generating point in annular
    // rings. The rings are defined by an inner and outer radius
    // (min,max]. The requested points fall within the annulus, with annulus
    // radius r:(min<r<=max). The neighboring points are used to perform
    // half-space clipping of the Voronoi tile. (The original tile around the
    // generating point is defined from the bounding box of the domain.) The
    // Voronoi Flower and Circumflower neighborhood metrics are used to
    // terminate the clipping process. The Flower is defined as the set of all Flower
    // Petals (i.e., Delaunay circumcircles) located at the Voronoi tile
    // vertices. The Circumflower is the circle that bounds all petals, i.e.,
    // Voronoi Flower.
    constexpr int INIT_QUERY_SIZE = 8, QUERY_SIZE = 6;
    double circumFlower2 = VTK_FLOAT_MAX;
    double annulusMin2 = 0.0;
    double annulusMax2 = this->Locator->FindNPointsInAnnulus(
      INIT_QUERY_SIZE, this->TileX, results, annulusMin2,
      /*sort=*/true, /*petals=*/nullptr);
    vtkIdType numPtIds;
    bool initQuery = true;

    // Now add additional points until they are outside of the Voronoi
    // flower. For speed, we use the bounding Voronoi circumcircle to
    // determine whether points are outside of the flower. Note that in the
    // while() loop below, if the number of points pIds<=0, then all points
    // have been exhausted and the loop is exited.
    while ((numPtIds = results.size()) > 0 &&
           annulusMin2 <= circumFlower2 && numClips < maxClips)
    {
      if (initQuery)
      {
        for (vtkIdType i = 0; i < numPtIds && numClips < maxClips; ++i)
        {
          const vtkIdType& ptId = results[i].Id;
          v = pts + 3 * ptId;
          // Only check CircumFlower and InFlower() after the first pass
          if (this->InsertPoint(ptId, v))
          {
            numClips++;
          }
        } // process all points in requested annulus
        initQuery = false;
      } // If initial query

      else // Subsequent passes
      {
        // Radii only needed after first annular request. The flower has been
        // formed, so checks against the circumflower and flower are performed.
        for (vtkIdType i = 0; i < numPtIds && numClips < maxClips; ++i)
        {
          const vtkIdType& ptId = results[i].Id;
          const double& ptRadii2 = results[i].Dist2;
          v = pts + 3 * ptId;
          // check InCircumFlower() and InFlower() after the first pass
          if (ptRadii2 <= circumFlower2 && this->InFlower(v))
          {
            if (this->InsertPoint(ptId, v))
            {
              numClips++;
            }
          }
        } // process all points in requested annulus
      }

      // After the initial request FindNPointsInAnnulus(), we can start
      // checking search against the circumflower and Voronoi flower.
      double circumFlower2 = this->Metric.UpdateCircumFlower(this->Verts);

      // See if circumflower radius is less then radius of the annular request;
      // if so, the Voronoi tile has been formed.
      if (circumFlower2 < annulusMax2)
      {
        break;
      }

      // Grab the next ring / annulus of points
      annulusMin2 = annulusMax2;
      this->Metric.UpdatePetals(this->Verts,annulusMin2);
      annulusMax2 = this->Locator->FindNPointsInAnnulus(
        QUERY_SIZE, this->TileX, results, annulusMin2,
        /*sort=*/false, this->Metric.GetPetals());
    } // while points still in Voronoi circumflower

    // If requested, remove tile edges (and associated spokes) which are
    // small relative to the spoke length.
    if (prune)
    {
      this->Prune(pruneTol2);
    }

    return true;
  }
}; // VTile

// Used to accumulate the tile vertices within a thread from each tile.
// Later in Reduce() we composite the output from all of the threads.
struct TileVertex
{
  double X;
  double Y;
  TileVertex(double x, double y)
    : X(x)
    , Y(y)
  {
  }
};
using TileVertexType = std::vector<TileVertex>;

//======= These structs and methods are for creating the processing the
//======= adjacency graph / wheel and spokes data structure.

// The adjacency graph is composed of spokes and wheels. Spokes are used to
// track connecting edges between generating points (i.e., a connected edge,
// or spoke, connects two generating Voronoi points that produce a clipping
// half-space). A sorted list of spokes (sorted around each generating point
// in CCW order) forms a wheel. The spoke and wheel edge data structure is
// used later to optionally validate the topology, and ultimately generate
// the Delaunay triangulation, if requested. Note that the Wheels array is
// essentially an offset into the array of spokes, indicating the beginning
// of a group of n spokes that forms the wheel.  Each spoke may be classified
// differently, for example a spoke might connect the "infinite" or boundary
// Voronoi tile, which means it is not used to construct the Delaunay
// triangulation. Also a spoke is associated with a particular wheel, the
// other wheel it is connected to is recorded by the spoke neighbor id.
//
// Note: the wheels & spokes carry other information which is used somewhat
// mysteriously throughout the code. That is, the number of spokes in a wheel
// equals the number of edges and points in the Voronoi tile. Thus, the total
// number of unmerged output points (defining the Voronoi tiles) is equal to
// the total number of spokes.
struct Spoke
{
  vtkIdType NeiId; // Id of the wheel that the spoke is connected to (wheelId,NeiId)
  unsigned char Classification; // Indicate the classification of this spoke
  enum SpokeClass
  {
    VALID = 0,      // Valid edge, contributes to the output
    BOUNDARY = 1,   // Edge connected to the Voronoi boundary
  };
  Spoke()
    : NeiId(-1)
    , Classification(VALID)
  {
  }
  Spoke(vtkIdType id, unsigned char classification)
    : NeiId(id)
    , Classification(classification)
  {
  }
};

// Typedefs related to edge spoke structure. Note that the WheelsType
// vector is used to keep track of the number of spokes in a Voronoi
// tile, as well as the number of edges in the Voronoi tile (there is
// a one-to-one correspondance between spoke and tile edge).
using WheelsType = std::vector<vtkIdType>;
using SpokeType = std::vector<Spoke>;
using SpokerIterator = SpokeType::iterator;

// Class to manage batches of points. This is used to improve threaded
// performance, reduce memory, and quite importantly-preserve the results
// invariant property of this algorithm. (This means, that the order of the
// output Voronoi tiles is the same as the input points.)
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
  vtkIdType GetNumberOfBatches() { return this->NumBatches; }
  vtkIdType GetBatchItemRange(vtkIdType batchNum, vtkIdType& startId, vtkIdType& endId) const
  {
    startId = batchNum * this->BatchSize;
    endId = startId + this->BatchSize;
    endId = (endId > this->Num ? this->Num : endId);
    return (endId - startId);
  }
}; // BatchManager

// This is used to track information about each batch. Used to efficiently
// process items (e.g., generated points) in a batch.
struct BatchInfo
{
  vtkIdType Id;     // the batch id
  vtkIdType NumPts; // the number of Voronoi vertices produced in this batch
  BatchInfo(vtkIdType id, vtkIdType numPts)
    : Id(id)
    , NumPts(numPts)
  {
  }
};
// A list of batch information. Used by threads to record the
// batches they've processed.
using BatchInfoType = std::vector<BatchInfo>;

// Track local data on a per-thread basis. In the Reduce() method this
// information will be used to composite the data from each thread into a
// filter outputs and/or generate the wheel/spoke structure for later
// Delaunay generation.
struct LocalDataType
{
  vtkIdType NumberOfTiles;
  vtkIdType NumberOfPoints;
  int MaxSides;
  BatchInfoType LocalBatches; // the list of batches processed by this thread
  SpokeType LocalSpokes;      // connecting edges/spokes for each tile
  TileVertexType LocalPoints; // x-y coordinates defining the tile vertices
  TopoCoordType LocalTuples;  // points represented in topological tuple space
  DelTriType LocalTris;       // Delaunay triangles if generated
  VTile Tile;                 // computational tile does the core work
  vtkIdType ThreadId;         // assign a thread id [0,NumThreadsUsed)

  LocalDataType()
    : NumberOfTiles(0)
    , NumberOfPoints(0)
    , MaxSides(0)
    , ThreadId(-1)
  {
    this->LocalBatches.reserve(2048);
    this->LocalSpokes.reserve(2048);
    this->LocalPoints.reserve(2048);
    this->LocalTuples.reserve(2048);
    this->LocalTris.reserve(2048);
  }
};

// Map thread local data to thread id.
using ThreadMapType = std::vector<LocalDataType*>;

// FYI- These helper functions are created to break cyclic dependencies
// between classes.
// Helper function: Given an input point id (or tile id, since there is a
// tile for each input generator point), return the spoke offset. Only
// call this method after VoronoiTiles::Reduce() has been invoked.
vtkIdType GetWheelOffset(const WheelsType& offsets, vtkIdType id)
{
  return offsets[id];
}

// Helper function: Given an input point id (or tile id, since there is a
// tile for each point), return the number of points defining the tile
// polygon (i.e., also the number of tile edges, or number of spokes). Only
// call this method after VoronoiTiles::Reduce() has been invoked.
vtkIdType GetNumberOfSpokes(const WheelsType& offsets, vtkIdType id)
{
  return (offsets[id + 1] - offsets[id]);
}

// Use system <random> - create a simple convenience class. This generates
// random color indices [0,64).
struct RandomColors
{
  std::mt19937 RNG;
  std::uniform_int_distribution<int> Dist;
  RandomColors()
  {
    this->Dist.param(typename decltype(this->Dist)::param_type(0,64));
  }
  void Seed(vtkIdType s)
  {
    this->RNG.seed(s);
  }
  vtkIdType Next()
  {
    return this->Dist(RNG);
  }
};

// Functor used to generate the filter's adjacency graph (wheels and spokes).
// The threading is across the n threads used to compute the Voronoi tiles.
struct ProduceWheels
{
  const BatchManager& Batcher;
  const ThreadMapType& ThreadMap;
  const WheelsType& Wheels;
  SpokeType& Spokes;

  ProduceWheels(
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
    vtkIdType i, numSpokes, ptId;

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
        vtkIdType totalSpokes = batchInfo.NumPts;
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
}; // ProduceWheels

// The threaded core of the algorithm. This could be templated over point
// type and region type, but due to numerical sensitivity we'll just process
// double points, and integer region labels, for now.
struct VoronoiTiles
{
  const BatchManager& Batcher;      // Controls processing of tile generating points
  ThreadMapType ThreadMap;          // Keep track of local thread data for later access
  vtkIdType NPts;                   // The number of input (Voronoi tile generation) points
  const double* Points;             // Input points
  vtkIntArray* RegionIds;           // Optional region ids to control tessellation
  vtkStaticPointLocator2D* Locator; // Used to (quickly) find nearby points
  double PaddedBounds[4];           // the expanded domain over which Voronoi is calculated
  double Bounds[4];                 // spatial locator bounds
  int Divisions[2];                 // Internal parameters for computing
  double H[2];                      // Locator bin spacing
  double Padding;                   // The padding distance**2 around the bounding box

  vtkPoints* NewPoints;    // New Voronoi points generated
  vtkCellArray* Tiles;     // Actual output convex polygons (Voronoi tiles)
  int GenerateCellScalars; // Indicate how to compute output cell scalars
  vtkIdType MaxClips;      // Control the maximum number of half-space clips
  int NumThreadsUsed;      // Keep track of the number of threads used

  // This are used to create the spokes and wheels graph used to validate
  // the tessllation and produce a Delaunay triangulation.
  int MaxPoints;         // Maximum number of points in a tile
  int MaxSides;          // Maximum number of sides (i.e., spokes) in a generated Voronoi tile
  WheelsType Wheels;     // Wheel/spokes data structure: offset array to spokes
  vtkIdType NumSpokes;   // Total number of edges / spokes
  SpokeType Spokes;      // Spokes / edges with classification
  bool PruneSpokes;      // Indicate whether to prune small edges / spokes
  double PruneTol2;      // Specify a spoke prune tolerance
  vtkCellArray* DelTris; // If requested, triangles are placed here for Delaunay output

  // Used for controlling filter abort and accessing filter information
  vtkVoronoi2D* Filter;

  // Control whether points are merged and/or smoothing is performed. Define
  // the infrastructure for merging points.
  bool MergePoints;
  MergeTupleType MergeTuples; // temporary array for merging points
  MergeMapType MergeMap;      // maps tile vertex point ids to merged point ids
  vtkIdType NumMergedPts;     // after merging, the number of points remaining

  // Storage local to each thread. We don't want to allocate working arrays
  // on every thread invocation. Thread local storage saves lots of
  // new/delete (e.g. the PIds).
  vtkSMPThreadLocal<vtkDist2TupleArray> Dist2Tuples;
  vtkSMPThreadLocal<LocalDataType> LocalData;

  VoronoiTiles(BatchManager& batcher, vtkIdType npts, double* points, vtkIntArray* regionIds,
    vtkStaticPointLocator2D* loc, double padding, vtkPolyData* output, int scalarMode,
    vtkPolyData* delOutput, vtkIdType maxClips, vtkVoronoi2D* filter)
    : Batcher(batcher)
    , NPts(npts)
    , Points(points)
    , RegionIds(regionIds)
    , Locator(loc)
    , Padding(padding)
    , GenerateCellScalars(scalarMode)
    , MaxClips(maxClips)
    , NumThreadsUsed(0)
    , MaxSides(0)
    , NumSpokes(0)
    , DelTris(nullptr)
    , Filter(filter)

  {
    // Tiles and associated points are filled in later in Reduce()
    this->NewPoints = output->GetPoints();
    this->Wheels.resize(this->NPts + 1, 0); // initialized to zero
    this->Tiles = output->GetPolys();

    // Compute some local data for speed. Just need 2D info because everything
    // is happening in 2D.
    loc->GetBounds(this->Bounds);
    loc->GetDivisions(this->Divisions);
    this->H[0] = (this->Bounds[1] - this->Bounds[0]) / static_cast<double>(this->Divisions[0]);
    this->H[1] = (this->Bounds[3] - this->Bounds[2]) / static_cast<double>(this->Divisions[1]);

    // Define the Voronoi domain by padding out from bounds.
    for (int i = 0; i < 2; ++i)
    {
      this->PaddedBounds[2 * i] = this->Bounds[2 * i] - padding;
      this->PaddedBounds[2 * i + 1] = this->Bounds[2 * i + 1] + padding;
    }

    // Control spoke pruning
    this->PruneSpokes = filter->GetPruneSpokes();
    double pruneTol = filter->GetPruneTolerance();
    this->PruneTol2 = pruneTol * pruneTol;

    // Delaunay triangulation computed later (if requested). Note that the
    // input points are the output points of the Delaunay triangulation, so
    // only output triangles need to be generated.
    if (delOutput != nullptr)
    {
      this->DelTris = delOutput->GetPolys();
    }

    // Control merging coincident points
    this->MergePoints = this->Filter->GetMergePoints();
    this->NumMergedPts = 0;
  }

  // Allocate a little bit of memory to get started. Set some initial values
  // for each thread for accelerating computation.
  void Initialize()
  {
    LocalDataType& localData = this->LocalData.Local();
    localData.Tile.NPts = this->NPts;
    localData.Tile.Points = this->Points;
    localData.Tile.Locator = this->Locator;
    localData.Tile.Divisions[0] = this->Divisions[0];
    localData.Tile.Divisions[1] = this->Divisions[1];
    localData.Tile.PaddedBounds[0] = this->PaddedBounds[0];
    localData.Tile.PaddedBounds[1] = this->PaddedBounds[1];
    localData.Tile.PaddedBounds[2] = this->PaddedBounds[2];
    localData.Tile.PaddedBounds[3] = this->PaddedBounds[3];
    localData.Tile.Bounds[0] = this->Bounds[0];
    localData.Tile.Bounds[1] = this->Bounds[1];
    localData.Tile.Bounds[2] = this->Bounds[2];
    localData.Tile.Bounds[3] = this->Bounds[3];
    localData.Tile.H[0] = this->H[0];
    localData.Tile.H[1] = this->H[1];
    localData.Tile.Padding2 = this->Padding * this->Padding;
  }

  void operator()(vtkIdType batchId, vtkIdType endBatchId)
  {
    const BatchManager& batcher = this->Batcher;
    vtkIntArray* regionIds = this->RegionIds;
    vtkDist2TupleArray& d2Tuples = this->Dist2Tuples.Local();
    LocalDataType& localData = this->LocalData.Local();
    vtkIdType& numTiles = localData.NumberOfTiles;
    vtkIdType& numPoints = localData.NumberOfPoints;
    int& maxSides = localData.MaxSides;
    BatchInfoType& lBatches = localData.LocalBatches;
    TileVertexType& lPoints = localData.LocalPoints;
    TopoCoordType& lTups = localData.LocalTuples;
    DelTriType& lTris = localData.LocalTris;
    SpokeType& lSpokes = localData.LocalSpokes;
    VTile& tile = localData.Tile;
    bool isFirst = vtkSMPTools::GetSingleThread();
    vtkIdType checkAbortInterval = std::min((endBatchId - batchId) / 10 + 1, (vtkIdType)1000);

    // Process the tile generating points in batches. This performs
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
      batcher.GetBatchItemRange(batchId, ptId, endPtId);
      const double* x = this->Points + 3 * ptId;
      vtkIdType totalTilePts = 0;

      for (; ptId < endPtId; ++ptId, x += 3)
      {
        // If the generating point is an outside region, we do not need to
        // process this tile.
        if (regionIds && regionIds->GetComponent(ptId, 0) < 0)
        {
          continue;
        }

        // Initialize the Voronoi tile
        tile.Initialize(ptId, x);

        // If tile is successfully built, copy the convex tile polygon and
        // points it to thread local storage.
        int maxClips =
          (this->MaxClips < this->NPts ? this->MaxClips : (this->NPts > 1 ? (this->NPts - 1) : 0));
        if (tile.BuildTile(d2Tuples, this->Points, maxClips, this->PruneSpokes, this->PruneTol2))
        {
          // Now accumulate the tile / convex polygon in this thread. The wheels records
          // the number of points / edges / spokes of the tile.
          vtkIdType i, nPts = static_cast<vtkIdType>(tile.Verts.size());
          this->Wheels[ptId] = nPts; // the number of points / edges / spokes
          maxSides = (nPts > maxSides ? nPts : maxSides);

          // Now accumulate the tile points, spokes, topological coordinates and (optional)
          // Delaunay tris for this Voronoi tile.
          for (i = 0; i < nPts; ++i)
          {
            const VVertex& vL = tile.Verts[i];
            const VVertex& vR = tile.Verts[i==0 ? nPts-1 : i-1];
            vtkIdType LPtId = vL.PointId;
            vtkIdType RPtId = vR.PointId;
            lPoints.emplace_back(TileVertex(vL.X[0], vL.X[1]));
            lTups.emplace_back(TopoCoord(LPtId, RPtId, ptId));
            lSpokes.emplace_back(Spoke(LPtId, (LPtId < 0 ? Spoke::BOUNDARY : Spoke::VALID)));
            if ( this->DelTris ) // gather candidate triangles if Delaunay output requested
            {
              if ( ptId < LPtId && ptId < RPtId && //minimal id tri
                   LPtId >=0 && RPtId >= 0 &&      //all neighbors non-boundary
                   (!regionIds || (regionIds->GetValue(LPtId) >= 0 && //regions inside
                                   regionIds->GetValue(RPtId) >= 0)))
              {
                lTris.emplace_back(DelTri(ptId,RPtId,LPtId));
              }
            }
          }

          // Accumulate the number of points in this batch
          totalTilePts += nPts;
        } // if tile successfully generated
      }   // for all points in this batch
      lBatches.emplace_back(BatchInfo(batchId, totalTilePts));
    } // for all batches of points
  }

  void Reduce()
  {
    // Count the total number of points and tiles, plus optionally the number
    // of spokes. For each thread local data, keep track of the point id and
    // tile id offsets to update the cell connectivity list. This will be
    // used later to create the Voronoi output and/or Delaunay output.
    this->NumThreadsUsed = 0;
    this->NumSpokes = 0;
    this->MaxSides = 0;

    // Gather information along with a prefix sum of some information
    // across all the threads.
    for (auto& localData : this->LocalData)
    {
      this->ThreadMap.push_back(&localData);
      this->NumSpokes += localData.LocalSpokes.size();
      this->NumThreadsUsed++;
      this->MaxSides = (localData.MaxSides > this->MaxSides ? localData.MaxSides : this->MaxSides);
    } // loop over local thread output

    // Prefix sum over tiles to determine connectivity offsets,
    // as well total number of tile points (total number of
    // spokes == total number of [pre-merged] tile points).
    vtkIdType offset, totalSpokes = 0;
    for (vtkIdType id = 0; id < this->NPts; ++id)
    {
      offset = this->Wheels[id];
      this->Wheels[id] = totalSpokes;
      totalSpokes += offset;
    }
    // Cap off the wheels / tile offsets array.
    this->Wheels[this->NPts] = totalSpokes;

    // Now copy the spokes from local thread data to the global
    // spokes array.
    this->Spokes.resize(this->NumSpokes);

    // Parallel build the adjacency (wheel and spokes) graph.
    ProduceWheels produceWheels(this->Batcher, this->ThreadMap, this->Wheels, this->Spokes);
    vtkSMPTools::For(0, this->NumThreadsUsed, produceWheels);

    // If topological point merging is requested and needed (for Voronoi),
    // do it now. Composite the topological point 3-tuples, sort them, and
    // then create a point renumbering map. We do this prior to generating
    // output points and primitives so that when they are created, we
    // can renumber them appropriately.
    int outputType = this->Filter->GetOutputType();
    if (this->MergePoints && (outputType == vtkVoronoi2D::VORONOI ||
                              outputType == vtkVoronoi2D::VORONOI_AND_DELAUNAY))
    {
      VoronoiTiles::ProduceMergingInfo pmi(this);
      vtkSMPTools::For(0, this->NumThreadsUsed, pmi);
    }
  } // Reduce

  // Given two wheel ids, determine whether a valid edge connects the wheels.
  // This assumes that the wheel&spokes data structure have been built.
  bool IsValidSpoke(vtkIdType w0Id, vtkIdType w1Id)
  {
    vtkIdType numSpokes = GetNumberOfSpokes(this->Wheels, w0Id);
    Spoke* spokes = &(this->Spokes[this->Wheels[w0Id]]);

    for (vtkIdType i = 0; i < numSpokes; ++i, ++spokes)
    {
      if (spokes->NeiId == w1Id && spokes->Classification == Spoke::VALID)
      {
        return true;
      }
    } // for all spokes in this wheel
    return false;
  }

  // If point merging, build the data structures to support this. We use the
  // topological 3-tuples to merge topologically coincident points.
  // Note that the order in which the tuples are processed here is implicitly
  // related to the subsequent compositing of Voronoi tile points. That is,
  // topological tuples ti corresponds to Voronoi tile vertices vi.
  struct ProduceMergingInfo
  {
    VoronoiTiles* VT;

    ProduceMergingInfo(VoronoiTiles* vt)
      : VT(vt)
    {
      // Use the batch information to allocate the merging array.
      vtkIdType totalPts = vt->Wheels[vt->NPts];
      vt->MergeTuples.resize(totalPts);
    }

    void Initialize() {}

    void operator()(vtkIdType threadId, vtkIdType endThreadId)
    {
      const BatchManager& batcher = this->VT->Batcher;
      const WheelsType& wheels = this->VT->Wheels;
      MergeTupleType& mergeTuples = this->VT->MergeTuples;

      for (; threadId < endThreadId; ++threadId)
      {
        // Get the current local thread data. Also get indices into
        // the local data
        LocalDataType& localData = *(this->VT->ThreadMap[threadId]);
        TileVertexType::iterator pItr = localData.LocalPoints.begin();
        TopoCoordType::iterator tItr = localData.LocalTuples.begin();

        // Loop over the batches that the current thread processed earlier. The batches
        // are ordered and consistent with the local data.
        for (auto& batchInfo : localData.LocalBatches)
        {
          vtkIdType ptId, endPtId;
          vtkIdType numBatchPts = batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId);
          for (; ptId < endPtId; ++ptId) // produce tuples for this batch
          {
            vtkIdType numPts = GetNumberOfSpokes(wheels,ptId);
            if (numPts > 0) // process if tuples were produced by this point generator
            {
              vtkIdType startPtId = GetWheelOffset(wheels,ptId);
              vtkIdType pId = startPtId;
              for (int i = 0; i < numPts; ++i, ++pId, ++tItr)
              {
                mergeTuples[pId].Ids = tItr->Ids; // composite 3-tuple
                mergeTuples[pId].TileVId = pId;   // assign a global, unmerged point id
              }
            }
          } // for all points in this batch
        }   // for all batches
      }     // for all threads
    }

    // Now create the point renumbering map. It maps from the tile vertices
    // (which are disconnected and coincident) to the topologically merged
    // output points.
    void Reduce()
    {
      // Make sure there is data
      MergeTupleType& mergeTuples = this->VT->MergeTuples;
      if (mergeTuples.size() <= 0)
      {
        return;
      }

      // First we sort the tuples. This will create groups of 4-tuples with
      // the same tuple values. Each group is assigned an id (using a prefix
      // sum) to create the final point map.
      vtkSMPTools::Sort(mergeTuples.begin(), mergeTuples.end());

      // Count the number of merged points. Merged points have the same
      // tile vertex tuple ids.
      vtkIdType numMergedPts = 1;
      MergeTuple currentMT = mergeTuples[0];
      for (vtkIdType i = 1; i < mergeTuples.size(); ++i)
      {
        if (currentMT != mergeTuples[i])
        {
          numMergedPts++;
          currentMT = mergeTuples[i];
        }
      } // for all tile vertex merge tuples

      // Update the total number of points in the output.
      this->VT->NumMergedPts = numMergedPts;

      // Allocate merge map, and populate it with the merged point ids.
      MergeMapType& mergeMap = this->VT->MergeMap;
      mergeMap.resize(mergeTuples.size());

      // Traverse the tile vertex tuples again and record the merged point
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
        mergeMap[mergeTuples[i].TileVId] = currentMergeId;
      } // for all tile vertex merge tuples
    }   // Reduce

  }; // ProduceMergingInfo

  // A factory method to conveniently instantiate and execute the algorithm.
  static int Execute(vtkStaticPointLocator2D* loc, vtkIdType numPts, double* points,
    vtkIntArray* regionIds, double padding, vtkPolyData* output, int sMode, vtkPolyData* delOutput,
    vtkIdType pointOfInterest, vtkIdType maxClips, int& maxPts, int& maxSides, vtkVoronoi2D* filter);

}; // VoronoiTiles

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
  Wheel(VoronoiTiles* vt, vtkIdType id)
    : Id(id)
  {
    this->NumSpokes = GetNumberOfSpokes(vt->Wheels, id);
    this->Spokes = &vt->Spokes[vt->Wheels[id]];
  }
  // Setup the wheel for queries: an efficient form that does not require
  // wheel instantiation.
  void Initialize(VoronoiTiles* vt, vtkIdType id)
  {
    this->Id = id;
    this->NumSpokes = GetNumberOfSpokes(vt->Wheels, id);
    this->Spokes = &vt->Spokes[vt->Wheels[id]];
  }
}; // Wheel

// Classes for generating the Voronoi and Delaunay output data.
struct ProduceOutput
{
  vtkPolyData* Output;
  VoronoiTiles* VT;
  vtkIdType* CellScalars;
  int GenerateCellScalars;
  vtkIntArray* RegionIds;

  ProduceOutput(VoronoiTiles* vt, vtkPolyData* output)
    : Output(output)
    , VT(vt)
    , CellScalars(nullptr)
  {
    vtkIdTypeArray* scalars = vtkIdTypeArray::
      FastDownCast(this->Output->GetCellData()->GetScalars());
    if ( scalars )
    {
      this->CellScalars = scalars->GetPointer(0);
    }
    this->GenerateCellScalars = vt->GenerateCellScalars;
    this->RegionIds = vt->RegionIds;
  }

  // Optionally generate random numbers for cell scalars.
  vtkSMPThreadLocal<RandomColors> LocalGenerator;

  // Produce a cell attribute scalar. Recall that a generating point id
  // is also a Voronoi tile (cell) id.
  vtkIdType ProduceCellScalar(vtkIdType ptId, vtkIdType numSpokes,
    vtkIdType primId, vtkIdType threadId)
  {
    vtkIdType s = 0;
    switch (this->GenerateCellScalars)
    {
      case vtkVoronoi2D::POINT_IDS:
        s = ptId;
        break;
      case vtkVoronoi2D::REGION_IDS:
        s = this->VT->RegionIds->GetValue(ptId);
        break;
      case vtkVoronoi2D::NUMBER_SIDES:
        s = numSpokes;
        break;
      case vtkVoronoi2D::PRIM_IDS:
        s = primId;
        break;
      case vtkVoronoi2D::THREAD_IDS:
        s = threadId;
        break;
      case vtkVoronoi2D::RANDOM:
        auto& localGen = this->LocalGenerator.Local();
        // Make this repeatable, seed based on prim id
        localGen.Seed(primId);
        s = localGen.Next();
        break;
    }
    return s;
  } // Produce cell scalars
}; // ProduceOutput

// An optional class for outputting the Voronoi tessellation.
struct OutputVoronoi : public ProduceOutput
{
  double* Points;
  double Z;
  vtkIdType* Offsets;
  vtkIdType* Conn;

  OutputVoronoi(VoronoiTiles* vt, vtkPolyData* output,
                vtkIdType* offsets, vtkIdType* conn)
    : ProduceOutput(vt,output)
    , Offsets(offsets)
    , Conn(conn)
  {
    this->Points = vtkDoubleArray::FastDownCast(vt->NewPoints->GetData())->GetPointer(0);
    this->Z = vt->Points[2];
  }

  // Produce Voronoi tiles by compositing local thread data.
  void operator()(vtkIdType threadId, vtkIdType endThreadId)
  {
    const BatchManager& batcher = this->VT->Batcher;
    const WheelsType& wheels = this->VT->Wheels;

    for (; threadId < endThreadId; ++threadId)
    {
      LocalDataType& localData = *(this->VT->ThreadMap[threadId]);
      vtkIdType ptId, endPtId, ptOffset;
      double* pts;
      auto pItr = localData.LocalPoints.begin();

      // Process all point batches in the current thread. Recall that
      // a batch consists of a set of contiguous point ids. Also recall
      // that the point id and the tile id are the same (i.e., for every
      // generating point, a tile is created).
      for (auto& batchInfo : localData.LocalBatches)
      {
        vtkIdType numBatchPts = batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId);
        ptOffset = GetWheelOffset(wheels, ptId);
        vtkIdType totalTilePts = batchInfo.NumPts;

        // First copy all the tile points in this batch
        pts = this->Points + 3 * ptOffset;
        for (auto i = 0; i < totalTilePts; ++i, ++pItr)
        {
          *pts++ = pItr->X;
          *pts++ = pItr->Y;
          *pts++ = this->Z;
        } // for all points in this batch

        // Generate the cell array using the more efficient
        // vtkCellArray::SetData() method. Start by generating the
        // connectivity, writing into the output connectivity array.
        vtkIdType pId = ptOffset;
        vtkIdType* connPtr = this->Conn + ptOffset;
        std::generate(connPtr, connPtr + totalTilePts, [&] { return pId++; });

        // Now generate the cell offsets for this run of contiguous tiles.
        // Each point in the batch generates a tile.
        vtkIdType* offsetPtr = this->Offsets + ptId;
        for (auto i = 0; i < numBatchPts; ++i)
        {
          vtkIdType cellId = ptId + i;
          *offsetPtr++ = GetWheelOffset(wheels, cellId);
          if (this->CellScalars)
          {
            vtkIdType numSpokes = GetNumberOfSpokes(wheels,cellId);
            this->CellScalars[cellId] =
              this->ProduceCellScalar(cellId, numSpokes, cellId, threadId);
          } // if cell scalars
        }
      } // for each batch in this thread
    }   // for all local thread data
  }     // operator()

  // Factory method to produce the Voronoi tessellation.
  static void Execute(VoronoiTiles* vt, vtkPolyData* output)
  {
    // Copy the data into the global filter output. Points are placed in
    // the x-y plane. Allocate points.
    vt->NewPoints->SetNumberOfPoints(vt->NumSpokes);

    // Structures for cell definitions. Directly create the offsets and
    // connectivity for efficiency.
    vtkNew<vtkIdTypeArray> offsets;
    offsets->SetNumberOfTuples(vt->NPts + 1);
    vtkIdType* offsetsPtr = offsets->GetPointer(0);
    offsetsPtr[vt->NPts] = vt->NumSpokes;

    vtkNew<vtkIdTypeArray> connectivity;
    connectivity->SetNumberOfTuples(vt->NumSpokes);
    vtkIdType* connPtr = connectivity->GetPointer(0);

    vt->Tiles->SetData(offsets, connectivity);

    // If scalars requested, allocate them
    vtkDataArray* scalars = nullptr;
    if ( (scalars=output->GetCellData()->GetScalars()) )
    {
      scalars->SetNumberOfTuples(vt->NPts);
    }

    // Parallel copy the Voronoi-related local thread data (points, cells,
    // scalars) into the filter output.
    vtkIdType numThreads = vt->NumThreadsUsed;
    OutputVoronoi genTiles(vt, output, offsetsPtr, connPtr);
    vtkSMPTools::For(0, numThreads, genTiles);
  } // Execute()
}; // OutputVoronoi

// An optional class for outputting the Delaunay triangulation.
struct OutputDelaunay : public ProduceOutput
{
  std::vector<vtkIdType>& TriOffsets;
  vtkIdType* Conn;

  OutputDelaunay(VoronoiTiles* vt, vtkPolyData* output,
                 std::vector<vtkIdType>& triOffsets, vtkIdType *conn)
    : ProduceOutput(vt,output)
    , TriOffsets(triOffsets)
    , Conn(conn)
  {
  }

  // Produce Delaunay triangles by compositing local thread data.
  void operator()(vtkIdType threadId, vtkIdType endThreadId)
  {
    const std::vector<vtkIdType>& triOffsets = this->TriOffsets;

    for (; threadId < endThreadId; ++threadId)
    {
      LocalDataType& localData = *(this->VT->ThreadMap[threadId]);
      DelTriType& localTris = localData.LocalTris;
      vtkIdType triOffset = triOffsets[threadId];
      vtkIdType *conn = this->Conn + (3 * triOffset);

      // Composite the triangles from the thread local data
      vtkIdType i=0;
      for ( const auto& tri : localTris )
      {
        *conn++ = tri.Ids[0];
        *conn++ = tri.Ids[1];
        *conn++ = tri.Ids[2];

        if (this->CellScalars)
        {
          // Note that tri.Ids[0] is the originating Voronoi tile.
          // triId is the actual Deluanay triangle id.
          vtkIdType triId = triOffset + i++;
          this->CellScalars[triId] =
            this->ProduceCellScalar(tri.Ids[0], 3, triId, threadId);
        } // if cell scalars
      }
    }
  }

  // Generate the Delaunay triangulation. This means compositing
  // the triangles found previously.
  static void Execute(VoronoiTiles* vt, vtkPolyData* output)
  {
    // Generate triangle offsets and count the number of output triangles.
    // This requires a compositing / prefix sum operation.
    ThreadMapType& threadMap = vt->ThreadMap;
    vtkIdType numTris, totalTris = 0;
    vtkIdType numThreads = vt->NumThreadsUsed;
    std::vector<vtkIdType> triOffsets(numThreads+1);
    for ( auto threadId=0; threadId < numThreads; ++threadId)
    {
      triOffsets[threadId] = totalTris;
      numTris = static_cast<vtkIdType>(threadMap[threadId]->LocalTris.size());
      totalTris += numTris;
    }
    triOffsets[numThreads] = totalTris;

    // Compute the internal vtkCellArray offset and connectivity arrays.
    vtkNew<vtkIdTypeArray> offsets;
    offsets->SetNumberOfTuples(totalTris + 1);
    vtkIdType* offsetsPtr = offsets->GetPointer(0);
    vtkIdType offset=(-3); // lambda increments then returns
    std::generate(offsetsPtr, offsetsPtr + (totalTris+1),
                  [&] { return offset+=3; });

    vtkNew<vtkIdTypeArray> connectivity;
    connectivity->SetNumberOfTuples(totalTris * 3);
    vtkIdType* connPtr = connectivity->GetPointer(0);

    vt->DelTris->SetData(offsets, connectivity);

    // If scalars requested, allocate them
    vtkDataArray* scalars = nullptr;
    if ( (scalars=output->GetCellData()->GetScalars()) )
    {
      scalars->SetNumberOfTuples(totalTris);
    }

    // Now populate the Delaunay triangles vtkCellArray.
    OutputDelaunay genTris(vt, output, triOffsets, connPtr);
    vtkSMPTools::For(0, numThreads, genTris);
  } // Execute()

}; // OutputDelaunay

// Implementation of a factory method to conveniently instantiate and execute
// the Voronoi and/or Delaunay algorithms.
int VoronoiTiles::Execute(vtkStaticPointLocator2D* loc, vtkIdType numPts, double* points,
  vtkIntArray* regionIds, double padding, vtkPolyData* output, int sMode, vtkPolyData* delOutput,
  vtkIdType pointOfInterest, vtkIdType maxClips, int& maxPts, int& maxSides, vtkVoronoi2D* filter)
{
  // Set up batch processing: either all of the points, or a point of
  // interest.
  BatchManager batcher(numPts, filter->GetBatchSize());

  // Generate the Voronoi tessellation and associated information (i.e., adjacency graph)
  VoronoiTiles vt(batcher, numPts, points, regionIds, loc, padding, output,
                  sMode, delOutput, maxClips, filter);
  vtkSMPTools::For(0, batcher.GetNumberOfBatches(), vt);
  maxPts = vt.MaxSides;
  maxSides = vt.MaxSides;

  // If requested, produce the Voronoi output.
  int outputType = filter->GetOutputType();
  if (outputType == vtkVoronoi2D::VORONOI ||
      outputType == vtkVoronoi2D::VORONOI_AND_DELAUNAY)
  {
    OutputVoronoi::Execute(&vt, output);
  } // Produce Voronoi output

  // If requested, generate the Delaunay triangulation.
  if (delOutput != nullptr)
  {
    OutputDelaunay::Execute(&vt, delOutput);
  } // Produce Delaunay output

  // Okay get out
  return vt.NumThreadsUsed;
}

} // anonymous namespace

//================= Begin VTK class proper =====================================
//------------------------------------------------------------------------------
// Construct object
vtkVoronoi2D::vtkVoronoi2D()
{
  this->OutputType = VORONOI; // Voronoi tessellation placed in output 0
  this->Validate = false;
  this->PassPointData = true;
  this->GeneratePointScalars = NO_POINT_SCALARS;
  this->GenerateCellScalars = NO_CELL_SCALARS;
  this->MergePoints = true;

  this->Padding = 0.001;
  this->Locator = vtkSmartPointer<vtkStaticPointLocator2D>::New();
  this->Locator->SetNumberOfPointsPerBucket(2);
  this->Transform = nullptr;
  this->ProjectionPlaneMode = XY_PLANE;
  this->PointOfInterest = (-1);
  // this->PointsOfInterest empty on instantiation
  this->MaximumNumberOfTileClips = VTK_ID_MAX;
  this->GenerateVoronoiFlower = false;
  this->Spheres = vtkSmartPointer<vtkSpheres>::New();
  this->BatchSize = 1000;
  this->PruneSpokes = false;
  this->PruneTolerance = 0.001;

  this->MaximumNumberOfPoints = 0;
  this->MaximumNumberOfSides = 0;
  this->NumberOfThreadsUsed = 0;

  // Optional outputs 2-4 for 2) Delaunay triangulation, 3) Voronoi flower,
  // and 4) Voronoi tile at point of interest
  this->SetNumberOfOutputPorts(4);

  // By default process active point scalars to obtain region ids
  this->SetInputArrayToProcess(
    0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, vtkDataSetAttributes::SCALARS);
}

//------------------------------------------------------------------------------
int vtkVoronoi2D::RequestData(vtkInformation* vtkNotUsed(request),
  vtkInformationVector** inputVector, vtkInformationVector* outputVector)
{
  // get the info objects
  vtkInformation* inInfo = inputVector[0]->GetInformationObject(0);
  vtkInformation* outInfo = outputVector->GetInformationObject(0);

  // get the input and output
  vtkPointSet* input = vtkPointSet::SafeDownCast(inInfo->Get(vtkDataObject::DATA_OBJECT()));
  vtkPolyData* output = vtkPolyData::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));

  vtkDebugMacro(<< "Generating 2D Voronoi Tessellation");

  // Initialize; check input
  vtkIdType pId, numPts;
  vtkPoints* inPoints;
  if ((inPoints = input->GetPoints()) == nullptr || (numPts = inPoints->GetNumberOfPoints()) < 1)
  {
    vtkDebugMacro("Cannot tessellate; need at least 1 input point");
    return 1;
  }

  // If the user specified a transform, apply it to the input data.
  // Only the input points are transformed. Note points are always
  // converted to double.
  vtkSmartPointer<vtkPoints> tPoints;
  if (this->Transform)
  {
    tPoints = vtkSmartPointer<vtkPoints>::New();
    tPoints->SetDataTypeToDouble();
    this->Transform->TransformPoints(inPoints, tPoints);
  }
  else if (this->ProjectionPlaneMode == VTK_BEST_FITTING_PLANE)
  {
    // If the user asked this filter to compute the best fitting plane,
    // proceed to compute the plane and generate a transform that will
    // map the input points into that plane.
    this->SetTransform(vtkDelaunay2D::ComputeBestFittingPlane(input));
    tPoints = vtkSmartPointer<vtkPoints>::New();
    tPoints->SetDataTypeToDouble();
    this->Transform->TransformPoints(inPoints, tPoints);
  }
  else if (inPoints->GetDataType() == VTK_DOUBLE)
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

  // Construct the Voronoi output (if requested). This is
  // output #0
  vtkNew<vtkPoints> newPts; // Used by PointIfInterest
  vtkNew<vtkCellArray> tiles;
  if (this->OutputType == VORONOI || this->OutputType == VORONOI_AND_DELAUNAY)
  {
    newPts->SetDataTypeToDouble();
    output->SetPoints(newPts);
    output->SetPolys(tiles);
    if (this->PassPointData)
    {
      output->GetCellData()->PassData(input->GetPointData());
    }
    if (this->GenerateCellScalars != NO_CELL_SCALARS)
    {
      vtkNew<vtkIdTypeArray> vorScalars;
      vorScalars->SetNumberOfComponents(1);
      vorScalars->SetName("VoronoiScalars");
      int idx = output->GetCellData()->AddArray(vorScalars);
      output->GetCellData()->SetActiveAttribute(idx, vtkDataSetAttributes::SCALARS);
    }
  }

  // A locator is used to locate closest points.
  if (!this->Locator)
  {
    vtkErrorMacro(<< "Point locator required\n");
    return 0;
  }
  this->Locator->SetDataSet(tInput);
  this->Locator->BuildLocator();

  // Computational bounds
  double length = tInput->GetLength();
  double padding = this->Padding * length;

  // Optional second output (output #1) the Delaunay triangulation if
  // requested.
  vtkPolyData* delOutput = nullptr;
  if (this->OutputType == DELAUNAY || this->OutputType == VORONOI_AND_DELAUNAY)
  {
    vtkInformation* outInfo2 = outputVector->GetInformationObject(1);
    delOutput = vtkPolyData::SafeDownCast(outInfo2->Get(vtkDataObject::DATA_OBJECT()));
    delOutput->SetPoints(tPoints);
    vtkNew<vtkCellArray> delTris;
    delOutput->SetPolys(delTris);
    if (this->PassPointData)
    {
      delOutput->GetPointData()->PassData(input->GetPointData());
    }
    if (this->GenerateCellScalars != NO_CELL_SCALARS)
    {
      vtkNew<vtkIdTypeArray> delScalars;
      delScalars->SetNumberOfComponents(1);
      delScalars->SetName("DelaunayScalars");
      int idx = delOutput->GetCellData()->AddArray(delScalars);
      delOutput->GetCellData()->SetActiveAttribute(idx, vtkDataSetAttributes::SCALARS);
    }
  }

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
  }

  // Process the points to generate Voronoi tiles and the optional
  // Delaunay triangulation.
  double* inPtr = vtkDoubleArray::FastDownCast(tPoints->GetData())->GetPointer(0);
  this->NumberOfThreadsUsed = VoronoiTiles::Execute(this->Locator, numPts, inPtr, regionIds,
    padding, output, this->GenerateCellScalars, delOutput, this->PointOfInterest,
    this->MaximumNumberOfTileClips, this->MaximumNumberOfPoints, this->MaximumNumberOfSides, this);

  vtkDebugMacro(<< "Produced " << output->GetNumberOfCells() << " tiles and "
                << output->GetNumberOfPoints() << " points");

  if (delOutput)
  {
    vtkDebugMacro(<< "Produced Delaunay triangulation with " << delOutput->GetNumberOfCells()
                  << " triangles and " << delOutput->GetNumberOfPoints() << " points");
  }

  // If requested, generate in the third output a representation of the
  // Voronoi flower neighborhood metric for the PointOfInterest.
  if (!this->CheckAbort() && this->GenerateVoronoiFlower && this->PointOfInterest >= 0 &&
    this->PointOfInterest < numPts)
  {
    // Get the optional third and fourth outputs
    vtkInformation* outInfo3 = outputVector->GetInformationObject(2);
    vtkPolyData* output3 = vtkPolyData::SafeDownCast(outInfo3->Get(vtkDataObject::DATA_OBJECT()));

    // Populate a Voronoi tile with the output tile (PointOfInterest). This
    // assumes a single convex polygon has been output.
    double bds[6], tileX[3], x[3], center[3], factor = 3.5;
    vtkNew<vtkIdList> ptIds;
    output->GetBounds(bds);
    output->GetCenter(center);
    tiles->GetCellAtId(this->PointOfInterest, ptIds);
    VTile tile;
    tPoints->GetPoint(this->PointOfInterest, tileX);
    tile.Initialize(
      this->PointOfInterest, tileX, newPts, ptIds->GetNumberOfIds(), ptIds->GetPointer(0));

    // For now generate a zillion points and keep those that intersect the
    // tile.
    vtkNew<vtkPoints> fPts;
    fPts->SetDataTypeToDouble();
    vtkNew<vtkCellArray> fVerts;
    fVerts->InsertNextCell(1);
    vtkIdType i, pid;
    //    vtkNew<vtkMinimalStandardRandomSequence> random;
    //    random->Initialize(1177);
    vtkIdType npts;
    for (i = 0, npts = 0; i < 1000000; ++i)
    {
      // x[0] = random->GetNextRangeValue(
      //   center[0] + factor * (bds[0] - center[0]), center[0] + factor * (bds[1] - center[0]));
      // x[1] = random->GetNextRangeValue(
      //   center[1] + factor * (bds[2] - center[1]), center[1] + factor * (bds[3] - center[1]));
      // x[2] = 0.0;
      if (tile.IntersectsTile(x))
      {
        pid = fPts->InsertNextPoint(x);
        fVerts->InsertCellPoint(pid);
        npts++;
      }
    }

    fVerts->UpdateCellCount(npts);
    output3->SetPoints(fPts);
    output3->SetVerts(fVerts);

    // Now update the vtkSpheres implicit function, and create a third output
    // that has the PointOfInterested-associated tile, with scalar values at
    // each point which are the radii of the Voronoi petals (and when taken
    // together form the Voronoi Flower).
    vtkInformation* outInfo4 = outputVector->GetInformationObject(3);
    vtkPolyData* output4 = vtkPolyData::SafeDownCast(outInfo4->Get(vtkDataObject::DATA_OBJECT()));

    vtkNew<vtkPoints> centers;
    centers->SetDataTypeToDouble();
    vtkNew<vtkCellArray> singleTile;
    vtkNew<vtkDoubleArray> radii;
    radii->SetName("Voronoi Flower Radii");

    output4->SetPoints(centers);
    output4->SetPolys(singleTile);
    output4->GetPointData()->SetScalars(radii);

    // Update polydata (third output)
    tile.PopulateTileData(centers, singleTile, radii);

    // Update implicit function
    this->Spheres->SetCenters(centers);
    this->Spheres->SetRadii(radii);
  }

  return 1;
}

//------------------------------------------------------------------------------
vtkIdType vtkVoronoi2D::FindTile(double x[3])
{
  // Make sure the filter has executed (i.e., a locator is available), and the
  // request is within the bounding box of the input points.
  if (this->Locator == nullptr)
  {
    return (-1);
  }

  double bounds[6];
  this->Locator->GetBounds(bounds);
  if (x[0] < bounds[0] || x[0] > bounds[1] || x[1] < bounds[2] || x[1] > bounds[3])
  {
    return -1;
  }

  // Now simply request the closest point.
  return this->Locator->FindClosestPoint(x);
}

//------------------------------------------------------------------------------
void vtkVoronoi2D::GetTileData(vtkIdType tileId, vtkPolyData* tileData)
{
  // Initialize the tile polydata
  if (tileData)
  {
    tileData->Initialize();
  }
  else
  {
    return;
  }

  // Make sure the input is valid, a locator is available (i.e., the filter
  // has executed), and a Voronoi output has been produced.
  if (tileId < 0 || this->Locator == nullptr ||
    (this->OutputType != vtkVoronoi2D::VORONOI &&
     this->OutputType != vtkVoronoi2D::VORONOI_AND_DELAUNAY))
  {
    return;
  }

  // Get the output (this is output# 0).
  vtkPolyData* output = this->GetOutput();
  vtkPoints* vPts = output->GetPoints();
  vtkCellArray* vCells = output->GetPolys();

  // Define points. Reuse the locator's points.
  tileData->SetPoints(vPts);

  // Now grab the output tile
  vtkNew<vtkCellArray> tile;
  vtkNew<vtkIdList> pts;
  vCells->GetCellAtId(tileId, pts);
  tile->InsertNextCell(pts);
  tileData->SetPolys(tile);

  // Finally, copy the scalar cell (tile) data if created.
  vtkIdTypeArray* auxCellScalars =
    vtkIdTypeArray::FastDownCast(output->GetCellData()->GetArray("VoronoiScalars"));
  if (auxCellScalars)
  {
    vtkNew<vtkIdTypeArray> tileScalar;
    tileScalar->SetNumberOfComponents(1);
    tileScalar->SetNumberOfTuples(1);
    tileScalar->SetTuple1(0, auxCellScalars->GetComponent(tileId, 0));
    tileData->GetCellData()->SetScalars(tileScalar);
  }
}

//------------------------------------------------------------------------------
int vtkVoronoi2D::FillInputPortInformation(int port, vtkInformation* info)
{
  if (port == 0)
  {
    info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkPointSet");
  }
  else if (port == 1) // optional second input
  {
    info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkPolyData");
    info->Set(vtkAlgorithm::INPUT_IS_OPTIONAL(), 1);
  }
  return 1;
}

//------------------------------------------------------------------------------
// Since users have access to the locator we need to take into account the
// locator's modified time.
vtkMTimeType vtkVoronoi2D::GetMTime()
{
  vtkMTimeType mTime = this->vtkObject::GetMTime();
  vtkMTimeType time = this->Locator->GetMTime();
  return (time > mTime ? time : mTime);
}

//------------------------------------------------------------------------------
void vtkVoronoi2D::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  os << indent << "Output Type: " << this->OutputType << "\n";
  os << indent << "Validate: " << (this->Validate ? "On\n" : "Off\n");
  os << indent << "Pass Point Data: " << (this->PassPointData ? "On\n" : "Off\n");
  os << indent << "Generate Point Scalars: " << this->GeneratePointScalars << "\n";
  os << indent << "Generate Cell Scalars: " << this->GenerateCellScalars << "\n";
  os << indent << "Padding: " << this->Padding << "\n";
  os << indent << "Locator: " << this->Locator << "\n";
  os << indent << "Projection Plane Mode: " << this->ProjectionPlaneMode << "\n";
  os << indent << "Transform: " << (this->Transform ? "specified" : "none") << "\n";
  os << indent << "Point Of Interest: " << this->PointOfInterest << "\n";
  os << indent << "Points Of Interest: " << this->PointsOfInterest << "\n";
  os << indent << "Maximum Number Of Tile Clips: " << this->MaximumNumberOfTileClips << "\n";
  os << indent << "Generate Voronoi Flower: " << (this->GenerateVoronoiFlower ? "On\n" : "Off\n");
  os << indent << "Prune Spokes: " << (this->PruneSpokes ? "On\n" : "Off\n");
  os << indent << "Prune Tolerance: " << this->PruneTolerance << "\n";
  os << indent << "Batch Size: " << this->BatchSize << "\n";
}
VTK_ABI_NAMESPACE_END
