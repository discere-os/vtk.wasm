// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * Classes, structs, and typedefs in support of Voronoi processing. Names
 * have been chosen to avoid collisions when mixing both 2D and 3D
 * Voronoi algorithms in the same scope.
 */

#ifndef vtkVoronoiCore_h
#define vtkVoronoiCore_h

#include <algorithm> // for std::sort
#include <initializer_list>
#include <vector>

VTK_ABI_NAMESPACE_BEGIN

// Classification for Voronoi spokes (and associated faces).
enum vtkSpokeClassification
{
  BACKWARD_SPOKE = 0,  // Bit 0: Backward spoke
  FORWARD_SPOKE = 1,   // Bit 0: Forward spoke
  REGION_BOUNDARY = 2, // Bit 1: Region boundary spoke
  DOMAIN_BOUNDARY = 4, // Bit 2: Domain boundary spoke
  PRUNED = 8,          // Bit 3: Spoke is pruned (deleted)
};

/**
 * Support the adjacency graph (wheels and spokes data structure).
 */
struct vtkVoronoiSpoke
{
  vtkIdType NeiId; // Id of the wheel that the spoke is connected to (wheelId,NeiId)
  unsigned char Classification; // Indicate the classification of this spoke
  vtkVoronoiSpoke()
    : NeiId(-1)
    , Classification(0)
  {
  }
  vtkVoronoiSpoke(vtkIdType neiId, unsigned char classification)
    : NeiId(neiId)
    , Classification(classification)
  {
  }
}; // vtkVoronoiSpoke

/**
 * Typedefs related to edge spoke structure. Note that the
 * vtkVoronoiWheelsType vector is used to keep track of the number of spokes
 * (and equivalently, the number of faces) in each Voronoi tile/hull (due to
 * dual property, there is a one-to-one correspondance between spoke and a
 * tile edge/hull face). The vtkVoronoiWheelsType vector is basically an
 * array of offsets into the spokes vector.
 */
using vtkVoronoiSpokesType = std::vector<vtkVoronoiSpoke>;
using vtkVoronoiSpokesIterator = vtkVoronoiSpokesType::iterator;
using vtkVoronoiWheelsType = std::vector<vtkIdType>;

// Gather spokes into a wheel. Define some basic operators.  Note that every
// wheel is associated with an input (tile/hull generating) point. So access
// to the wheel and its associated spokes is via point id.
struct vtkVoronoiWheel
{
  vtkVoronoiWheelsType& Wheels; // The array of wheels
  vtkIdType Id;  // The associated point/tile id: so wheelId == pointId
  int NumSpokes; // The number of emanating spokes
  vtkVoronoiSpoke* Spokes; // The array of spokes connected to this wheel

  // Default instantiation.
  vtkVoronoiWheel(vtkVoronoiWheelsType& wheels)
    : Wheels(wheels)
    , Id(0)
    , NumSpokes(0)
    , Spokes(nullptr)
  {
  }

  // Setup the wheel for queries: an efficient form that does not require
  // repeated wheel instantiation.
  void Initialize(vtkIdType id)
  {
    this->Id = id;
    this->NumSpokes = (this->Wheels[id + 1] - this->Wheels[id]);
    this->Spokes = &this->Spokes[this->Wheels[id]];
  }
}; // vtkVoronoiWheel

/**
 * The adjacency graph, a collection of wheels and spokes, is a topological
 * construct that connects Voronoi hull face neighbors.  Each n-dimensional
 * Voronoi hull is represented by a set of spokes, which correspond to the
 * (n-1) faces of the hull. Spokes are classified, and a dual construct of
 * the hull faces.
 */
struct vtkVoronoiAdjacencyGraph
{
  vtkVoronoiWheelsType Wheels; // Wheel/spokes data structure: offset array to spokes
  vtkVoronoiSpokesType Spokes; // Spokes / edges with classification

  void Initialize(vtkIdType numWheels, vtkIdType numSpokes);
  const vtkVoronoiWheelsType& GetWheels() { return this->Wheels; }
  vtkVoronoiSpokesType& GetSpokes() { return this->Spokes; }
  const vtkIdType GetNumberOfWheels() { return (this->Wheels.size()-1); }
  const vtkIdType GetNumberOfSpokes() { return this->Spokes.size(); }
  const bool IsValidSpoke(vtkIdType ptId0, vtkIdType ptId1);
  const vtkIdType GetNumberOfSpokes(vtkIdType ptId); //#spokes for a specified wheel
  vtkVoronoiSpoke* GetSpokes(vtkIdType ptId, vtkIdType& numSpokes);
  static void CountFaces(const vtkVoronoiSpoke* spokes, int numSpokes,
    int& numDomainBoundaryFaces, int& numRegionBoundaryFaces, int& numForwardFaces);

  /**
   * Return true if the graph meets the conditions necessary to form a valid
   * Voronoi tessellation.
   */
  bool IsValid();
}; // vtkVoronoiAdjacencyGraph

/**
 * Define hull/tile vertex types.
 */
struct vtkVoronoiHullVertex
{
  double X[3];
  vtkVoronoiHullVertex(double x, double y, double z)
    : X{ x, y, z }
  {
  }
  vtkVoronoiHullVertex(const double x[3])
    : X{ x[0], x[1], x[2] }
  {
  }
};
using vtkVoronoiHullVertexType = std::vector<vtkVoronoiHullVertex>;

struct vtkVoronoiTileVertex
{
  double X[2];
  vtkVoronoiTileVertex(double x, double y)
    : X{ x, y}
  {
  }
  vtkVoronoiTileVertex(const double x[2])
    : X{ x[0], x[1] }
  {
  }
};
using vtkVoronoiTileVertexType = std::vector<vtkVoronoiTileVertex>;

/**
 * A topological coordinate of dimension N are the N+1 ids of neighboring N+1
 * Voronoi generator points whose spokes form half spaces intersecting at a
 * tile (2D) / hull (3D) vertex. In non-degenerate situations, the
 * topological coordinate enumerates a Delaunay simplex (triangle 2D or
 * tetrahedron 3D). The topological coordinate is used to topological merge
 * coincident points, generate a Delaunay triangulation, characterize local
 * topology (e.g., for smoothing), and verify the correctness of the
 * resulting Voronoi tessellation or its dual Delaunay triangulation.
 */
struct vtkVoronoiTopoCoord3D
{
  /**
   * Points defining a topological coord tuple / Delaunay simplex. std::array
   * has some nice properties including being easily sortable.
   */
  std::array<vtkIdType, 4> Ids;

  /**
   * Various flavors of constructors.
   */
  vtkVoronoiTopoCoord3D() : Ids{0}
  {
  }
  /**
   * Define with the N+1 point generators: the N generators producing
   * the hull vertex, plus the current point generator.
   */
  vtkVoronoiTopoCoord3D(vtkIdType p0, vtkIdType p1, vtkIdType p2, vtkIdType ptId)
    : Ids{p0,p1,p2,ptId}
  {
    std::sort(this->Ids.data(), this->Ids.data() + this->Ids.size());
  }
  /**
   * Copy constructor assumes that tuple ids are already sorted.
   */
  vtkVoronoiTopoCoord3D(const vtkVoronoiTopoCoord3D& tt) { this->Ids = tt.Ids; }

  /**
   * Operator< used to support a subsequent sort operation of the n-tuples
   * (used for uniquely identifying and producing a topologcally coincident
   * point).
   */
  bool operator<(const vtkVoronoiTopoCoord3D& tuple) const
    { return this->Ids < tuple.Ids; }
};
using vtkVoronoiTopoCoords3DType = std::vector<vtkVoronoiTopoCoord3D>;

struct vtkVoronoiTopoCoord2D
{
  /**
   * Points defining a topological coord tuple / Delaunay simplex. std::array
   * has some nice properties including being easily sortable.
   */
  std::array<vtkIdType, 3> Ids;

  /**
   * Various flavors of constructors.
   */
  vtkVoronoiTopoCoord2D() : Ids{0}
  {
  }
  /**
   * Define with the N+1 point generators: the N generators producing
   * the hull vertex, plus the current point generator.
   */
  vtkVoronoiTopoCoord2D(vtkIdType p0, vtkIdType p1, vtkIdType ptId)
    : Ids{p0,p1,ptId}
  {
    std::sort(this->Ids.data(), this->Ids.data() + this->Ids.size());
  }
  /**
   * Copy constructor assumes that tuple ids are already sorted.
   */
  vtkVoronoiTopoCoord2D(const vtkVoronoiTopoCoord2D& tt) { this->Ids = tt.Ids; }

  /**
   * Operator< used to support a subsequent sort operation of the n-tuples
   * (used for uniquely identifying and producing a topologcally coincident
   * point).
   */
  bool operator<(const vtkVoronoiTopoCoord2D& tuple) const
    { return this->Ids < tuple.Ids; }
};
using vtkVoronoiTopoCoords2DType = std::vector<vtkVoronoiTopoCoord2D>;

/**
 * Merge tuples contain an additional point id, which is the global id of a
 * tile/hull point, with most of these points being duplicates. Later, these
 * duplicate points are topologically merged to produce a final,
 * non-duplicate point id (suitable for producing connected, conformal
 * output).
 */
struct vtkVoronoiMergeTuple3D : public vtkVoronoiTopoCoord3D
{
  vtkIdType PtId; // the id of the hull vertex

  vtkVoronoiMergeTuple3D() : vtkVoronoiTopoCoord3D(), PtId(-1) {}
  bool operator!=(const vtkVoronoiMergeTuple3D& mt) const
    { return (this->Ids != mt.Ids); }
}; // vtkVoronoiMergeTuple3D

struct vtkVoronoiMergeTuple2D : public vtkVoronoiTopoCoord2D
{
  vtkIdType PtId; // the id of the tile vertex

 vtkVoronoiMergeTuple2D() : vtkVoronoiTopoCoord2D(), PtId(-1) {}
  bool operator!=(const vtkVoronoiMergeTuple2D& mt) const
    { return (this->Ids != mt.Ids); }
}; // vtkVoronoiMergeTuple2D

using vtkMergeTuples3DType = std::vector<vtkVoronoiMergeTuple3D>;
using vtkMergeTuples2DType = std::vector<vtkVoronoiMergeTuple2D>;
using vtkMergeMapType = std::vector<vtkIdType>;

/**
 * Convenience type for cell connectivity.
 */
using vtkVoronoiCellConnType = std::vector<vtkIdType>;

/**
 * Class to manage batches of points. This is used to improve threaded
 * performance and reduce memory.
 */
struct vtkVoronoiBatchManager
{
  vtkIdType Num;        // Number of total items (e.g., points) to process
  vtkIdType BatchSize;  // The desired batch size (clamped by Num)
  vtkIdType NumBatches; // The total number of batches to process
  vtkVoronoiBatchManager(vtkIdType num, vtkIdType batchSize)
    : Num(num)
    , BatchSize(batchSize)
  {
    this->NumBatches = static_cast<vtkIdType>(ceil(static_cast<double>(num) / batchSize));
  }
  vtkIdType GetNumberOfBatches() const { return this->NumBatches; }
  vtkIdType GetBatchItemRange(vtkIdType batchNum, vtkIdType& startId, vtkIdType& endId) const
  {
    startId = batchNum * this->BatchSize;
    endId = startId + this->BatchSize;
    endId = (endId > this->Num ? this->Num : endId);
    return (endId - startId);
  }
}; // vtkVoronoiBatchManager

/**
 * Keep track of batches of generating points. The threading occurs
 * over contiguous batches of points.
 */
using vtkBatchIdsType = std::vector<vtkIdType>;

/**
 * Functor class used to topologically merge (nearly) coincident points.  It
 * basically sorts topological coordinates, and then assigns a global point
 * id to each run (of identical topological coordinates).  The resulting
 * merge map can then be used to generate merged point ids when producing
 * global output. The class is templated on the compositor type, which
 * provides the topological coordinates and information about the number of
 * points produced by each hull; and merge tuples, which is the global array
 * that maps hull points into merged global points. The class also requires
 * the batch manager, which contains information about the points processed
 * by each thread. This class will treat both 2D and 3D merge tuples.
 * On output, this class produces the total number of merged points, and a
 * merge map that maps the tile/hull points into final point ids.
 */
using MergeMapType = std::vector<vtkIdType>; // maps point ids

template <class TCompositor, class TMergeTuples>
struct TopologicalMerge
{
  TCompositor& Compositor;
  TMergeTuples& MergeTuples;
  vtkVoronoiBatchManager& Batcher;

  vtkIdType NumMergedPts;   // after merging, the number of points remaining
  vtkMergeMapType MergeMap; // maps tile/hull point ids to merged point ids

  TopologicalMerge(TCompositor& compositor, TMergeTuples& mergeTuples,
                   vtkVoronoiBatchManager& batcher)
    : Compositor(compositor)
    , MergeTuples(mergeTuples)
    , Batcher(batcher) {}

  /**
   * Methods related to merging coincident points. The number of merged
   * points is the number of remaining points after merging (ie., after
   * removing duplicates). The MergeMap maps the hull point ids (which
   * contain duplicates) to global point ids (no duplicates).
   */
  vtkIdType GetNumberOfMergedPoints() {return this->NumMergedPts; }
  const vtkMergeMapType& GetMergeMap() { return this->MergeMap; }

  // Provide methods in support of vtkSMPTools
  void Initialize() {}
  void operator()(vtkIdType threadId, vtkIdType endThreadId);
  void Reduce();
}; // TopologicalMerge

VTK_ABI_NAMESPACE_END
#include "vtkVoronoiCore.txx"

#endif
// VTK-HeaderTest-Exclude: vtkVoronoiCore.h
