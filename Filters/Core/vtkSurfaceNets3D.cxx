// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkSurfaceNets3D.h"

#include "vtkArrayDispatch.h"
#include "vtkCellArray.h"
#include "vtkCellData.h"
#include "vtkFloatArray.h"
#include "vtkImageData.h"
#include "vtkImageTransform.h"
#include "vtkInformation.h"
#include "vtkInformationVector.h"
#include "vtkLabelMapLookup.h"
#include "vtkLogger.h"
#include "vtkPointData.h"
#include "vtkObjectFactory.h"
#include "vtkPolyData.h"
#include "vtkSMPThreadLocalObject.h"
#include "vtkSMPTools.h"
#include "vtkStreamingDemandDrivenPipeline.h"
#include "vtkTriangle.h"

#include <memory>

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkSurfaceNets3D);

//============================================================================
// The generation of surface nets consists of two major steps: 1) Extract a
// boundary surface from the labeled data, and 2) smooth the surface to
// improve its quality. (In the case of 3D, the "surface" is either a quad or
// triangle mesh.) Note that the smoothing of the surface requires smoothing
// stencils, which connect points in the center of voxel cells to potential
// points from face neighbors, and is used in an iterative smoothing
// process. In this implementation of surface nets, a
// vtkConstrainedSmoothingFilter performs the smoothing.
//
// A templated surface nets extraction algorithm implementation follows. It
// uses an edge-by-edge parallel algorithm (aka flying edges approach) for
// performance. There are four passes to surface extraction algorithm: 1)
// classify x-edges. 2) classify y-z-edges, 3) perform a prefix sum to
// determine where to write / allocate output data, and 4) an output
// generation pass (i.e., generate points, polygons, and optional scalar
// data). An optional fifth step smooths this output mesh to improve mesh
// quality.
//
// Some terminology: Eight voxel points (which in VTK is point-associated data) are
// combined to create regular hexahedron (which in VTK are voxel
// cells). (Note that since surface nets operates on the "dual" of a standard
// VTK image, there is potential confusion for the meaning of a voxel. In the
// surface nets algorithm, a voxel is a region of constant value surrounding
// a data point, and a cube/voxel cell is the hexahedral region connecting eight
// voxels). We associate a triad with each voxel which is composed of
// the three voxel edges emanating from the voxel origin (lower-left corner)
// in the +x, +y, +z directions.  The triad carries information about the
// classification of the three voxel edges and associated voxel. Triads are
// combined (from neighboring voxels) to create voxel cell edge and face "cases"
// which in turn defines the polygonals and smoothing stencils to
// generate. This triad information is also aggregated to configure the
// filter output, and controls the generation of the output boundary polygons
// (and smoothing stencils).
//
// Implementation detail: a triad is associated with each voxel, except on
// the boundaries. On the boundaries, a layer of extra triads "pads" the
// volume.  This is done to simplify the generation of the surface net (i.e.,
// due to typical boundary effects when processing images), and to enable the
// resulting boundary edges to extend 1/2 voxel beyond the edges of the
// volume, since we are stretching VTK's definition of a voxel (value at a
// point) to be a region of constant value.
//
// The reason for triads is that they can be independently computed in
// parallel (without race conditions), and then later combined to provide
// information about the voxel cell that they define. The triads are combined
// to produce a 12-bit "edge case" number, and a 6-bit "face case"
// number. The edge case number indicates, for each of the 12 voxel edges,
// which edges are "intersected" meaning the end values of an edge are in two
// separate labeled regions. The face case number is used to define a
// smoothing stencil: for each of the six voxel faces, which faces are
// connected via a smoothing edge to their face neighbor.
//
// The edge case number ranges from [0,2**12), considering the XIntersection,
// YIntersection, and ZIntersection bits from all the contributing triads
// on each of the 12 voxel edges; and the face case number ranges from
// [0,2**6) (indicating stencil connections on the 6 voxel faces). There is a
// dependent relationship between the edge and face case numbers. For every
// intersected edge, then the two voxel faces using that edge will also be
// "intersected" by a smoothing stencil connection. Therefore, an edge case
// number can be converted into a face case number. Note because the edge
// case number exceeds what is representable by an 8-bit unsigned char, the
// edge case number is represented by a 16-bit unsigned short (but is
// converted to an 8-bit unsigned char, face case number as needed). (One
// interesting note about edge cases: although as implemented here the 12
// voxel edges can be set independently, this is geometrically impossible
// since if one edge is intersected, than at least two others must be as
// well. It would be a fun little research project to flesh out the
// relationships between edge cases and face cases etc.)

namespace
{ // anonymous

// The SurfaceNets struct below implements the core of the surface nets'
// algorithm. It uses a flying edges approach to parallel process data
// edge-by-edge, which provides edge-based parallel tasking, reduces the
// number of voxel lookups and eliminates costly coincident point merging.
//
// Logically, the surface extraction portion of the Surface Nets algorithm is
// implemented over four passes.  In Pass#1 and Pass#2, the triads are
// classified and used to gather information about the voxels. In particular,
// the information gathered is whether the x-edge, y-edge, and/or z-edge
// requires "intersection", whether a point needs to be inserted into the
// center of the voxel, and whether the voxel origin point/triad origin is
// inside any labeled region, or outside. In Pass#3, a prefix sum is used
// to characterize the output, and allocate the appropriate output
// arrays. Finally, in Pass#4, the final output points, surface, and
// smoothing stencils are produced. Following the surface extraction, an
// optional smoothing operation is used to improve the quality of the
// output. Prior to smoothing, a quad polygon surface mesh is produced; but
// if smoothing occurs the quad polygon mesh is (typically) triangulated
// since smoothing generally causes the quads to become non-planar.
//
// A key concept of this implementation is EdgeMetaData (often referred to as
// eMD[5]). The edge metadata maintains information about each volume x-edge
// (i.e., row) which is necessary for threading the implementation. The
// information maintained is: eMD[0]- the number points produced along the
// x-row; eMD[1]- the number of quad primitives produced from this row;
// eMD[2]- the number of stencil edges; and the eMD[3],eMD[4]- xMin_i and
// xMax_i (minimum index of first intersection, maximum index of intersection
// for row i, the so-called trim edges used for computational trimming). Note
// that portions of the eMD is transformed: initially eMD[0-2] it retains
// counts for the number of points, number of quads, and number of stencil
// edges, respectively. In Pass3 a prefix sum operation is used to accumulate
// this information in preparation for the final output data generation
// Pass4. Note that eMD defines a y-z "plane" of volume x-edges (including
// padding) which keeps track of information needed to thread the algorithm
// across the volume x-edges.
//
// Another way to look at this: the edge metadata characterizes each row of
// voxel triads. eMD keeps track of the number of points, quads, and stencil
// edges generated by a row of voxel triads. It also maintains a clipped region
// [xMin_i,xMax_i) or [xL,xR) along the edge of voxel triads in which primitives
// may be generated (i.e., tracks computational trimming). The edge metadata
// provides bookkeeping necessary to support threaded computing.

// Some structs and typedefs to clarify code.
using TriadType = unsigned char;
using EdgeCaseType = unsigned short;
using FaceCaseType = unsigned char;
using TrimmedEdgesCaseType = unsigned char;
using ManifoldPointCaseType = unsigned char;

struct EdgeMetaDataType
{
  vtkIdType NumPoints = 0;       // number of points produced along this row
  vtkIdType NumQuads = 0;        // number of quad primitives produced along this row
  vtkIdType NumStencilEdges = 0; // number of stencil edges
  vtkIdType XMin = 0;            // minimum index of first intersection along this row
  vtkIdType XMax = -1;           // maximum index of intersection along this row
};

// const values to access the correct dimension of the data
enum Dim : std::uint8_t
{
  X = 0,
  Y = 1,
  Z = 2
};

template <typename T>
struct SurfaceNets
{
  // The triad classification carries information on eight different bits.
  // 1. Bit 1 indicates whether the origin of the triad is inside or outside
  //    *any* labeled region.
  // 2. Bit 2 indicates whether the x-edge needs intersection (i.e., a surface net
  //    passes through it);
  // 3. Bit 3 indicates whether the y-edge needs intersection;
  // 4. Bit 4 indicates whether the z-edge needs intersection.
  // 5. Bit 5 indicates whether a point will be generated in the voxel cube/cell associated with a
  //    triad. This bit (ProducePoint) is used to simplify and speed up code.
  // 6. BIts 6-8 are used to store the ManifoldPointCaseType computed by
  //    EdgeCaseToManifoldPointCaseMap().
  //
  // Triad edges require intersection when the two end point values are not equal to one another,
  // and at least one of the end point values is "Inside" a labeled region.)
  enum TriadClassification : std::uint8_t
  {
    Outside = 0,                 // triad origin point is outside any labeled region
    Inside = 1,                  // triad origin inside some labeled region
    XIntersection = 2,           // triad x-axis requires intersection
    YIntersection = 4,           // triad y-axis requires intersection
    ZIntersection = 8,           // triad z-axis requires intersection
    ProducePoint = 16,           // the voxel associated with this triad will produce a point
    ManifoldPoint = 16,          // Point that is Manifold
    NonManifoldPointCase1 = 32,  // Point that is Non-Manifold of case type 1
    NonManifoldPointCase2 = 64,  // Point that is Non-Manifold of case type 2
    NonManifoldPointCase3 = 96,  // Point that is Non-Manifold of case type 3
    NonManifoldPointCase4 = 128, // Point that is Non-Manifold of case type 4
    NonManifoldPointCase5 = 160, // Point that is Non-Manifold of case type 5
    NonManifoldPointCase6 = 192, // Point that is Non-Manifold of case type 6
    NonManifoldPointCase7 = 224  // Point that is Non-Manifold of case type 7
  };

  // Given a pointer to a voxel's triad, first determine the seven triad cases
  // (from the points defining a voxel cell: (x,y,z); ([x+1],y,z); (x,[y+1],z);
  // ([x+1],[y+1],z); (x,y,[z+1]); ([x+1],y,[z+1]); (x,[y+1],[z+1]), and then
  // compute the edge case number for this voxel cell. Note that a resulting
  // value of zero means that the voxel cell is not intersected (i.e., no edge is
  // intersected). This method assumes that the triadPtr is not on the boundary
  // of the padded volume.
  EdgeCaseType GetEdgeCase(TriadType* triadPtr)
  {
    TriadType triads[7];
    triads[0] = triadPtr[0];
    triads[1] = triadPtr[1];
    triads[2] = triadPtr[this->TriadDims[X]];
    triads[3] = triadPtr[this->TriadDims[X] + 1];
    triads[4] = triadPtr[this->TriadSliceOffset];
    triads[5] = triadPtr[this->TriadSliceOffset + 1];
    triads[6] = triadPtr[this->TriadSliceOffset + this->TriadDims[X]];

    // Process the selected twelve edges from the seven triads to produce an
    // edge case number. The triad numbering is the same as a vtkVoxel point
    // numbering. The edge numbering is also the same as a vtkVoxel edge
    // numbering: first the four voxel x-edges, then the four y-edges, then the
    // four voxel z-edges.
    // x-edges
    EdgeCaseType edgeCase = (triads[0] & TriadClassification::XIntersection) >> 1;
    edgeCase |= (triads[2] & TriadClassification::XIntersection);
    edgeCase |= (triads[4] & TriadClassification::XIntersection) << 1;
    edgeCase |= (triads[6] & TriadClassification::XIntersection) << 2;
    // y-edges
    edgeCase |= (triads[0] & TriadClassification::YIntersection) << 2;
    edgeCase |= (triads[1] & TriadClassification::YIntersection) << 3;
    edgeCase |= (triads[4] & TriadClassification::YIntersection) << 4;
    edgeCase |= (triads[5] & TriadClassification::YIntersection) << 5;
    // z-edges
    edgeCase |= (triads[0] & TriadClassification::ZIntersection) << 5;
    edgeCase |= (triads[1] & TriadClassification::ZIntersection) << 6;
    edgeCase |= (triads[2] & TriadClassification::ZIntersection) << 7;
    edgeCase |= (triads[3] & TriadClassification::ZIntersection) << 8;

    return edgeCase;
  } // GetEdgeCase

  // Given a voxel cell edge case, convert it to a voxel face case. While
  // this could be done through a table, the size of the table is large
  // enough that a procedural approach simplifies the code. Basically, each
  // intersected voxel cell edge will activate two voxel faces.
  static FaceCaseType GetFaceCase(EdgeCaseType edgeCase)
  {
    FaceCaseType faceCase = 0;
    // Process each of the voxel's twelve edges. If edge is set, then set
    // the two faces using the edge.
    if (edgeCase & 1) // edge 0, faces 2 & 4
    {
      faceCase |= 20;
    }
    if (edgeCase & 2) // edge 1, faces 3 & 4
    {
      faceCase |= 24;
    }
    if (edgeCase & 4) // edge 2, faces 2 & 5
    {
      faceCase |= 36;
    }
    if (edgeCase & 8) // edge 3, faces 3 & 5
    {
      faceCase |= 40;
    }
    if (edgeCase & 16) // edge 4, faces 0 & 4
    {
      faceCase |= 17;
    }
    if (edgeCase & 32) // edge 5, faces 1 & 4
    {
      faceCase |= 18;
    }
    if (edgeCase & 64) // edge 6, faces 0 & 5
    {
      faceCase |= 33;
    }
    if (edgeCase & 128) // edge 7, faces 1 & 5
    {
      faceCase |= 34;
    }
    if (edgeCase & 256) // edge 8, faces 0 & 2
    {
      faceCase |= 5;
    }
    if (edgeCase & 512) // edge 9, faces 1 & 2
    {
      faceCase |= 6;
    }
    if (edgeCase & 1024) // edge 10, faces 0 & 3
    {
      faceCase |= 9;
    }
    if (edgeCase & 2048) // edge 11, faces 1 & 3
    {
      faceCase |= 10;
    }

    return faceCase;
  } // GetFaceCase

  // Perform analysis of voxel edge case: count the number of edge intersections on each
  // of the six voxel cell faces. Return the maximum number of edge intersections on any face.
  unsigned char CountFaceIntersections(EdgeCaseType edgeCase, unsigned char faceCounts[6])
  {
    std::fill_n(faceCounts, 6, 0);

    // Process each of the voxel's twelve edges. If edge is set, then increment
    // the two face counts using the edge.
    if (edgeCase & 1) // edge 0, faces 2 & 4
    {
      faceCounts[2]++;
      faceCounts[4]++;
    }
    if (edgeCase & 2) // edge 1, faces 3 & 4
    {
      faceCounts[3]++;
      faceCounts[4]++;
    }
    if (edgeCase & 4) // edge 2, faces 2 & 5
    {
      faceCounts[2]++;
      faceCounts[5]++;
    }
    if (edgeCase & 8) // edge 3, faces 3 & 5
    {
      faceCounts[3]++;
      faceCounts[5]++;
    }
    if (edgeCase & 16) // edge 4, faces 0 & 4
    {
      faceCounts[0]++;
      faceCounts[4]++;
    }
    if (edgeCase & 32) // edge 5, faces 1 & 4
    {
      faceCounts[1]++;
      faceCounts[4]++;
    }
    if (edgeCase & 64) // edge 6, faces 0 & 5
    {
      faceCounts[0]++;
      faceCounts[5]++;
    }
    if (edgeCase & 128) // edge 7, faces 1 & 5
    {
      faceCounts[1]++;
      faceCounts[5]++;
    }
    if (edgeCase & 256) // edge 8, faces 0 & 2
    {
      faceCounts[0]++;
      faceCounts[2]++;
    }
    if (edgeCase & 512) // edge 9, faces 1 & 2
    {
      faceCounts[1]++;
      faceCounts[2]++;
    }
    if (edgeCase & 1024) // edge 10, faces 0 & 3
    {
      faceCounts[0]++;
      faceCounts[3]++;
    }
    if (edgeCase & 2048) // edge 11, faces 1 & 3
    {
      faceCounts[1]++;
      faceCounts[3]++;
    }

    return *std::max_element(faceCounts, faceCounts + 6);
  } // CountFaceIntersections

  // Table to check whether a generated point at the center of a 2x2x2 grid is manifold point.
  // In "Parallel hexahedral meshing from volume fractions", Steven J. Owen, Matthew L. Staten,
  // Marguerite C. Sorensen (https://doi.org/10.1007/s00366-012-0292-8), seven canonical
  // non-manifold configurations (ignoring orientation) are described for a 2×2×2 grid of voxels.
  // This function maps all such configurations, including all rotated/reflected variants,
  // to an edge case type. As it turns out, 80 / 256 = 31.25% of voxel cases are non-manifold.
  //
  // In SurfaceNets, when a face is shared by two voxels, it can be generated only if they have
  // different labels. Therefore, cases 3, 5, and 6, in which there can be 1, 2, and 2 faces
  // respectively shared by voxels, also consider all possible edge case variations.
  static constexpr std::array<ManifoldPointCaseType, 4096> EdgeCaseToManifoldPointCaseMap()
  {
    std::array<ManifoldPointCaseType, 4096> map{}; // initialized to zero (manifold)
    // --------------------------------------------------------------------
    // Mathematical background:
    //
    // We work in a 3D binary grid: {0,1}^3
    // → There are exactly 8 possible coordinates: (x,y,z) with x,y,z ∈ {0,1}.
    // → Each coordinate triple represents the position of a voxel in a 2×2×2 cube.
    //
    // Hamming distance definition:
    // d_H(a,b) = number of coordinates where a != b.
    // - d_H = 1 → voxels share a face.
    // - d_H = 2 → voxels touch at an edge or vertex (no shared face).
    // - d_H = 3 → voxels are opposite corners of the cube.
    //
    // For k chosen voxels:
    // - There are C(k,2) voxel pairs.
    // - We compute all pairwise Hamming distances.
    // - Sort them → get a "distance signature".
    //
    // The sorted distance signature is permutation-invariant and acts as a
    // shape descriptor in the binary cube space.
    // Each manifold case (case1..case7) is defined by a unique signature:
    // --------------------------------------------------------------------
    // Case 1: Two voxels are at opposite corners (body diagonal).
    //         Example: voxels at (0,0,0) and (1,1,1).
    //
    //   Pseudo-3D view:
    //       · ·
    //       · ■    (back layer z=1)
    //   ■ ·        (front layer z=0)
    //   · ·
    //
    //   Number of placements: 4.
    //   Reason: 2 voxels, signature [3]
    // --------------------------------------------------------------------
    map[2457] = 1; // ((0, 0, 0), (1, 1, 1)) with voxel case 129
    map[1641] = 1; // ((1, 0, 0), (0, 1, 1)) with voxel case 66
    map[1686] = 1; // ((0, 1, 0), (1, 0, 1)) with voxel case 36
    map[2406] = 1; // ((1, 1, 0), (0, 0, 1)) with voxel case 24
    // --------------------------------------------------------------------
    // Case 2: Two voxels are diagonally adjacent across a face (no shared edge).
    //         Example: voxels at (0,0,0) and (1,0,1).
    //
    //   Pseudo-3D view:
    //       · ·
    //       ■ ·
    //   ■ ·
    //   · ·
    //
    //   # Voxel-configurations =  12.
    //   Reason: 2 voxels, signature [2]
    // --------------------------------------------------------------------
    map[2355] = 2; // ((0, 0, 0), (1, 1, 0)) with voxel case 9
    map[917] = 2;  // ((0, 0, 0), (1, 0, 1)) with voxel case 33
    map[1369] = 2; // ((0, 0, 0), (0, 1, 1)) with voxel case 65
    map[1587] = 2; // ((1, 0, 0), (0, 1, 0)) with voxel case 6
    map[869] = 2;  // ((1, 0, 0), (0, 0, 1)) with voxel case 18
    map[2729] = 2; // ((1, 0, 0), (1, 1, 1)) with voxel case 130
    map[1366] = 2; // ((0, 1, 0), (0, 0, 1)) with voxel case 20
    map[3226] = 2; // ((0, 1, 0), (1, 1, 1)) with voxel case 132
    map[2726] = 2; // ((1, 1, 0), (1, 0, 1)) with voxel case 40
    map[3178] = 2; // ((1, 1, 0), (0, 1, 1)) with voxel case 72
    map[2508] = 2; // ((0, 0, 1), (1, 1, 1)) with voxel case 144
    map[1740] = 2; // ((1, 0, 1), (0, 1, 1)) with voxel case 96
    // --------------------------------------------------------------------
    // Case 3: Three voxels where, one pair shares a face, one pair shares only a vertex,
    //         and one pair is opposite corners. Shape looks like an "L" but spans entire cube.
    //         Example: voxels at (0,0,0), (1,0,0), and (1,1,1).
    //
    //   Pseudo-3D view:
    //       · ·
    //       · ■
    //   ■ ■
    //   · ·
    //
    //   # Voxel-configurations =  24.
    //   Reason: 3 voxels, signature [1, 2, 3]
    // --------------------------------------------------------------------
    map[1912] = 3; // ((0, 0, 0), (1, 0, 0), (0, 1, 1)) with voxel case 67-0
    map[1913] = 3; // ((0, 0, 0), (1, 0, 0), (0, 1, 1)) with voxel case 67-1
    map[3000] = 3; // ((0, 0, 0), (1, 0, 0), (1, 1, 1)) with voxel case 131-0
    map[3001] = 3; // ((0, 0, 0), (1, 0, 0), (1, 1, 1)) with voxel case 131-1
    map[1927] = 3; // ((0, 0, 0), (0, 1, 0), (1, 0, 1)) with voxel case 37-0
    map[1943] = 3; // ((0, 0, 0), (0, 1, 0), (1, 0, 1)) with voxel case 37-1
    map[3467] = 3; // ((0, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 133-0
    map[3483] = 3; // ((0, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 133-1
    map[2167] = 3; // ((0, 0, 0), (1, 1, 0), (0, 0, 1)) with voxel case 25-0
    map[2423] = 3; // ((0, 0, 0), (1, 1, 0), (0, 0, 1)) with voxel case 25-1
    map[443] = 3;  // ((0, 0, 0), (1, 1, 0), (1, 1, 1)) with voxel case 137-0
    map[2491] = 3; // ((0, 0, 0), (1, 1, 0), (1, 1, 1)) with voxel case 137-1
    map[2269] = 3; // ((0, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 145-0
    map[2525] = 3; // ((0, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 145-1
    map[2845] = 3; // ((0, 0, 0), (1, 0, 1), (1, 1, 1)) with voxel case 161-0
    map[2973] = 3; // ((0, 0, 0), (1, 0, 1), (1, 1, 1)) with voxel case 161-1
    map[3537] = 3; // ((0, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 193-0
    map[3545] = 3; // ((0, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 193-1
    map[1207] = 3; // ((1, 0, 0), (0, 1, 0), (1, 0, 1)) with voxel case 38-0
    map[1719] = 3; // ((1, 0, 0), (0, 1, 0), (1, 0, 1)) with voxel case 38-1
    map[635] = 3;  // ((1, 0, 0), (0, 1, 0), (0, 1, 1)) with voxel case 70-0
    map[1659] = 3; // ((1, 0, 0), (0, 1, 0), (0, 1, 1)) with voxel case 70-1
    map[2887] = 3; // ((1, 0, 0), (1, 1, 0), (0, 0, 1)) with voxel case 26-0
    map[2919] = 3; // ((1, 0, 0), (1, 1, 0), (0, 0, 1)) with voxel case 26-1
    map[3659] = 3; // ((1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 74-0
    map[3691] = 3; // ((1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 74-1
    map[1837] = 3; // ((1, 0, 0), (0, 0, 1), (0, 1, 1)) with voxel case 82-0
    map[1901] = 3; // ((1, 0, 0), (0, 0, 1), (0, 1, 1)) with voxel case 82-1
    map[1261] = 3; // ((1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 98-0
    map[1773] = 3; // ((1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 98-1
    map[3809] = 3; // ((1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 194-0
    map[3817] = 3; // ((1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 194-1
    map[3444] = 3; // ((0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 28-0
    map[3446] = 3; // ((0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 28-1
    map[3764] = 3; // ((0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 44-0
    map[3766] = 3; // ((0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 44-1
    map[2002] = 3; // ((0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 52-0
    map[2006] = 3; // ((0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 52-1
    map[734] = 3;  // ((0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 100-0
    map[1758] = 3; // ((0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 100-1
    map[3614] = 3; // ((0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 164-0
    map[3742] = 3; // ((0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 164-1
    map[3042] = 3; // ((1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 56-0
    map[3046] = 3; // ((1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 56-1
    map[3374] = 3; // ((1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 88-0
    map[3438] = 3; // ((1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 88-1
    map[494] = 3;  // ((1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 152-0
    map[2542] = 3; // ((1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 152-1
    // --------------------------------------------------------------------
    // Case 4: Three voxels arranged so that all three share a common edge,
    //         but no common face, i.e. Forms an equilateral triangle in the cube.
    //         Example: voxels at (0,0,1), (1,0,0), and (0,1,0).
    //
    //   Pseudo-3D view:
    //       ■ ·
    //       · ·
    //   · ■
    //   ■ ·
    //
    //   # Voxel-configurations =  8.
    //   Reason: 3 voxels, signature [2, 2, 2]
    // --------------------------------------------------------------------
    map[2999] = 4; // ((0, 0, 0), (1, 1, 0), (1, 0, 1)) with voxel case 41
    map[3451] = 4; // ((0, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 73
    map[2013] = 4; // ((0, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 97
    map[1911] = 4; // ((1, 0, 0), (0, 1, 0), (0, 0, 1)) with voxel case 22
    map[3771] = 4; // ((1, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 134
    map[3053] = 4; // ((1, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 146
    map[3550] = 4; // ((0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 148
    map[3822] = 4; // ((1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 104
    // --------------------------------------------------------------------
    // Case 5: Four voxels with two face-adjacent pairs, two vertex-adjacent pairs,
    //         and two body diagonals. Shape is like a bent rectangle spanning the cube.
    //         Example: voxels at (0,0,0), (0,0,1), (1,1,0), and (1,1,1).
    //
    //   Pseudo-3D view:
    //       ■ ·
    //       · ■
    //   ■ ·
    //   · ■
    //
    //   # Voxel-configurations =  6.
    //   Reason: 4 voxels, signature [1, 1, 2, 2, 3, 3]
    // --------------------------------------------------------------------
    /* Duplicate cases with respect to the edge case, but with different voxel case:
    map[4080] = 5; // ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 195-0
    map[4081] = 5; // ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 195-1
    map[4088] = 5; // ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 195-2
    map[4089] = 5; // ((0, 0, 0), (1, 0, 0), (0, 1, 1), (1, 1, 1)) with voxel case 195-3
    map[3855] = 5; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 165-0
    map[3871] = 5; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 165-1
    map[3983] = 5; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 165-2
    map[3999] = 5; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 165-3
    map[255] = 5;  // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 153-0
    map[511] = 5;  // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 153-1
    map[2303] = 5; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 153-2
    map[2559] = 5; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 153-3
    //*/
    map[255] = 5;  // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 102-0
    map[767] = 5;  // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 102-1
    map[1279] = 5; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 102-2
    map[1791] = 5; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 102-3
    map[3855] = 5; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 90-0
    map[3887] = 5; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 90-1
    map[3919] = 5; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 90-2
    map[3951] = 5; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 90-3
    map[4080] = 5; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 60-0
    map[4082] = 5; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 60-1
    map[4084] = 5; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 60-2
    map[4086] = 5; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 60-3
    // --------------------------------------------------------------------
    // Case 6: Four voxels where three lie in the same horizontal layer and are
    //         face-adjacent in an L-shape, and the fourth is above one corner,
    //         touching the others only along edges.
    //         Example: voxels at (0,0,1), (1,0,0), (0,1,0), and (1,1,0).
    //
    //   Pseudo-3D view:
    //       ■ ·
    //       · ·
    //   · ■
    //   ■ ■
    //
    //   # Voxel-configurations =  24.
    //   Reason: 4 voxels, signature [1, 1, 2, 2, 2, 3]
    // --------------------------------------------------------------------
    /* Duplicate cases with respect to the edge case, but with different voxel case:
    map[4010] = 6; // ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 135-0
    map[4011] = 6; // ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 135-1
    map[4026] = 6; // ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 135-2
    map[4027] = 6; // ((0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 1)) with voxel case 135-3
    map[3930] = 6; // ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 75-0
    map[3931] = 6; // ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 75-1
    map[3962] = 6; // ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 75-2
    map[3963] = 6; // ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 1)) with voxel case 75-3
    map[2812] = 6; // ((0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 147-0
    map[2813] = 6; // ((0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 147-1
    map[3068] = 6; // ((0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 147-2
    map[3069] = 6; // ((0, 0, 0), (1, 0, 0), (0, 0, 1), (1, 1, 1)) with voxel case 147-3
    map[1532] = 6; // ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 99-0
    map[1533] = 6; // ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 99-1
    map[2044] = 6; // ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 99-2
    map[2045] = 6; // ((0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 1, 1)) with voxel case 99-3
    map[4005] = 6; // ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 45-0
    map[4007] = 6; // ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 45-1
    map[4021] = 6; // ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 45-2
    map[4023] = 6; // ((0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 1)) with voxel case 45-3
    map[3279] = 6; // ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 149-0
    map[3295] = 6; // ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 149-1
    map[3535] = 6; // ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 149-2
    map[3551] = 6; // ((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 149-3
    map[975] = 6; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 101-0
    map[991] = 6; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 101-1
    map[1999] = 6; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 101-2
    map[2015] = 6; // ((0, 0, 0), (0, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 101-3
    map[2803] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 57-0
    map[2807] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 57-1
    map[3059] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 57-2
    map[3063] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 57-3
    map[3135] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 89-0
    map[3199] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 89-1
    map[3391] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 89-2
    map[3455] = 6; // ((0, 0, 0), (1, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 89-3
    map[831] = 6; // ((0, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 169-0
    map[959] = 6; // ((0, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 169-1
    map[2879] = 6; // ((0, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 169-2
    map[3007] = 6; // ((0, 0, 0), (1, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 169-3
    map[1523] = 6; // ((0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 201-0
    map[1531] = 6; // ((0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 201-1
    map[3571] = 6; // ((0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 201-2
    map[3579] = 6; // ((0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 201-3
    map[3925] = 6; // ((0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 225-0
    map[3933] = 6; // ((0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 225-1
    map[4053] = 6; // ((0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 225-2
    map[4061] = 6; // ((0, 0, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 225-3
    //*/
    map[3925] = 6; // ((1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 30-0
    map[3927] = 6; // ((1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 30-1
    map[3957] = 6; // ((1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 30-2
    map[3959] = 6; // ((1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1)) with voxel case 30-3
    map[1523] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 54-0
    map[1527] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 54-1
    map[2035] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 54-2
    map[2039] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1)) with voxel case 54-3
    map[831] = 6;  // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 86-0
    map[895] = 6;  // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 86-1
    map[1855] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 86-2
    map[1919] = 6; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 1, 1)) with voxel case 86-3
    map[3135] = 6; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 166-0
    map[3263] = 6; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 166-1
    map[3647] = 6; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 166-2
    map[3775] = 6; // ((1, 0, 0), (0, 1, 0), (1, 0, 1), (1, 1, 1)) with voxel case 166-3
    map[2803] = 6; // ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 198-0
    map[2811] = 6; // ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 198-1
    map[3827] = 6; // ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 198-2
    map[3835] = 6; // ((1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 1, 1)) with voxel case 198-3
    map[975] = 6;  // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 154-0
    map[1007] = 6; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 154-1
    map[3023] = 6; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 154-2
    map[3055] = 6; // ((1, 0, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 154-3
    map[3279] = 6; // ((1, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 106-0
    map[3311] = 6; // ((1, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 106-1
    map[3791] = 6; // ((1, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 106-2
    map[3823] = 6; // ((1, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 106-3
    map[4005] = 6; // ((1, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 210-0
    map[4013] = 6; // ((1, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 210-1
    map[4069] = 6; // ((1, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 210-2
    map[4077] = 6; // ((1, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)) with voxel case 210-3
    map[1532] = 6; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 156-0
    map[1534] = 6; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 156-1
    map[3580] = 6; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 156-2
    map[3582] = 6; // ((0, 1, 0), (1, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 156-3
    map[2812] = 6; // ((0, 1, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 108-0
    map[2814] = 6; // ((0, 1, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 108-1
    map[3836] = 6; // ((0, 1, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 108-2
    map[3838] = 6; // ((0, 1, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 108-3
    map[3930] = 6; // ((0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)) with voxel case 180-0
    map[3934] = 6; // ((0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)) with voxel case 180-1
    map[4058] = 6; // ((0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)) with voxel case 180-2
    map[4062] = 6; // ((0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)) with voxel case 180-3
    map[4010] = 6; // ((1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)) with voxel case 120-0
    map[4014] = 6; // ((1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)) with voxel case 120-1
    map[4074] = 6; // ((1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)) with voxel case 120-2
    map[4078] = 6; // ((1, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1)) with voxel case 120-3
    // --------------------------------------------------------------------
    // Case 7: Four voxels placed so each shares exactly three edges with the others,
    //         forming a twisted diagonal pattern through the grid.
    //         Example: voxels at (0,0,1), (1,0,0), (0,1,0), and (1,1,1).
    //
    //   Pseudo-3D view:
    //       ■ ·
    //       · ■
    //   · ■
    //   ■ ·
    //
    //   # Voxel-configurations =  2.
    //   Reason: 4 voxels, signature [2, 2, 2, 2, 2, 2]
    // --------------------------------------------------------------------
    /* Duplicate cases with respect to the edge case, but with different voxel case:
    map[4095] = 7; // ((0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)) with voxel case 105
    //*/
    map[4095] = 7; // ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)) with voxel case 150
    return map;
  }
  static ManifoldPointCaseType GetManifoldPointCase(EdgeCaseType edgeCase)
  {
    static constexpr auto map = SurfaceNets::EdgeCaseToManifoldPointCaseMap();
    return map[edgeCase];
  }
  static uint8_t GetNumberOfPoints(ManifoldPointCaseType manifoldPointCase)
  {
    // The +1 is used to create anchor stencil point for smoothing.
    static constexpr uint8_t pointsPerManifoldPointCase[8] = { 1, 2 + 1, 2 + 1, 2 + 1, 3 + 1, 2 + 1,
      2 + 1, 4 + 1 };
    return pointsPerManifoldPointCase[manifoldPointCase];
  }

  /**
   * Given the quad id (bits 0..3 for yz-plane quads, 4..7 for xz-plane, 8..11 for xy-plane),
   * and whether s0 is background, the map returns the correct non-manifold duplicate point index.
   *
   * The table was generated by first splitting all populated voxels in the 2x2x2 grid into groups,
   * such that each group either has 1 voxel, or >=2 voxels in which there is at least one
   * pair of voxels with 1 Hamming distance. Then using this groups, each voxel generating a
   * specific quad returns as duplicate point index the group id that it belongs to.
   *
   * Whether s0 is background or not, helps us determine which sub case to pick when one edge case
   * can yield two different non-manifold configurations.
   */
  static constexpr std::array<std::array<std::array<int8_t, 12>, 2>, 4096>
  EdgeCaseToNonManifoldPointIndicesMap()
  {
    // initialized to zero (manifold, no duplicates)
    std::array<std::array<std::array<int8_t, 12>, 2>, 4096> map{};
    // --------------------------------------------------------------------
    // Case 1 with # Voxel-configurations = 4:
    map[2457][0] = map[2457][1] = { 0, -1, -1, 1, 0, -1, -1, 1, 0, -1, -1, 1 }; // 129
    map[1641][0] = map[1641][1] = { 0, -1, -1, 1, -1, 0, 1, -1, -1, 0, 1, -1 }; // 66
    map[1686][0] = map[1686][1] = { -1, 0, 1, -1, 0, -1, -1, 1, -1, 1, 0, -1 }; // 36
    map[2406][0] = map[2406][1] = { -1, 0, 1, -1, -1, 0, 1, -1, 1, -1, -1, 0 }; // 24
    // --------------------------------------------------------------------
    // Case 2 with # Voxel-configurations = 12:
    map[2355][0] = map[2355][1] = { 0, 1, -1, -1, 0, 1, -1, -1, 0, -1, -1, 1 }; // 9
    map[917][0] = map[917][1] = { 0, -1, 1, -1, 0, -1, -1, 1, 0, 1, -1, -1 };   // 33
    map[1369][0] = map[1369][1] = { 0, -1, -1, 1, 0, -1, 1, -1, 0, -1, 1, -1 }; // 65
    map[1587][0] = map[1587][1] = { 0, 1, -1, -1, 1, 0, -1, -1, -1, 0, 1, -1 }; // 6
    map[869][0] = map[869][1] = { 0, -1, 1, -1, -1, 0, 1, -1, 1, 0, -1, -1 };   // 18
    map[2729][0] = map[2729][1] = { 0, -1, -1, 1, -1, 0, -1, 1, -1, 0, -1, 1 }; // 130
    map[1366][0] = map[1366][1] = { -1, 0, 1, -1, 0, -1, 1, -1, 1, -1, 0, -1 }; // 20
    map[3226][0] = map[3226][1] = { -1, 0, -1, 1, 0, -1, -1, 1, -1, -1, 0, 1 }; // 132
    map[2726][0] = map[2726][1] = { -1, 0, 1, -1, -1, 0, -1, 1, -1, 1, -1, 0 }; // 40
    map[3178][0] = map[3178][1] = { -1, 0, -1, 1, -1, 0, 1, -1, -1, -1, 1, 0 }; // 72
    map[2508][0] = map[2508][1] = { -1, -1, 0, 1, -1, -1, 0, 1, 0, -1, -1, 1 }; // 144
    map[1740][0] = map[1740][1] = { -1, -1, 0, 1, -1, -1, 1, 0, -1, 0, 1, -1 }; // 96
    // --------------------------------------------------------------------
    // Case 3 with # Voxel-configurations = 24:
    map[1912][0] = map[1912][1] = { -1, -1, -1, 1, 0, 0, 1, -1, 0, 0, 1, -1 }; // 67-0
    map[1913][0] = map[1913][1] = { 0, -1, -1, 1, 0, 0, 1, -1, 0, 0, 1, -1 };  // 67-1
    map[3000][0] = map[3000][1] = { -1, -1, -1, 1, 0, 0, -1, 1, 0, 0, -1, 1 }; // 131-0
    map[3001][0] = map[3001][1] = { 0, -1, -1, 1, 0, 0, -1, 1, 0, 0, -1, 1 };  // 131-1
    map[1927][0] = map[1927][1] = { 0, 0, 1, -1, -1, -1, -1, 1, 0, 1, 0, -1 }; // 37-0
    map[1943][0] = map[1943][1] = { 0, 0, 1, -1, 0, -1, -1, 1, 0, 1, 0, -1 };  // 37-1
    map[3467][0] = map[3467][1] = { 0, 0, -1, 1, -1, -1, -1, 1, 0, -1, 0, 1 }; // 133-0
    map[3483][0] = map[3483][1] = { 0, 0, -1, 1, 0, -1, -1, 1, 0, -1, 0, 1 };  // 133-1
    map[2167][0] = map[2167][1] = { 0, 1, 0, -1, 0, 1, 0, -1, -1, -1, -1, 1 }; // 25-0
    map[2423][0] = map[2423][1] = { 0, 1, 0, -1, 0, 1, 0, -1, 0, -1, -1, 1 };  // 25-1
    map[443][0] = map[443][1] = { 0, 1, -1, 1, 0, 1, -1, 1, 0, -1, -1, -1 };   // 137-0
    map[2491][0] = map[2491][1] = { 0, 1, -1, 1, 0, 1, -1, 1, 0, -1, -1, 1 };  // 137-1
    map[2269][0] = map[2269][1] = { 0, -1, 0, 1, 0, -1, 0, 1, -1, -1, -1, 1 }; // 145-0
    map[2525][0] = map[2525][1] = { 0, -1, 0, 1, 0, -1, 0, 1, 0, -1, -1, 1 };  // 145-1
    map[2845][0] = map[2845][1] = { 0, -1, 1, 1, 0, -1, -1, -1, 0, 1, -1, 1 }; // 161-0
    map[2973][0] = map[2973][1] = { 0, -1, 1, 1, 0, -1, -1, 1, 0, 1, -1, 1 };  // 161-1
    map[3537][0] = map[3537][1] = { 0, -1, -1, -1, 0, -1, 1, 1, 0, -1, 1, 1 }; // 193-0
    map[3545][0] = map[3545][1] = { 0, -1, -1, 1, 0, -1, 1, 1, 0, -1, 1, 1 };  // 193-1
    map[1207][0] = map[1207][1] = { 0, 1, 0, -1, 1, 0, -1, 0, -1, -1, 1, -1 }; // 38-0
    map[1719][0] = map[1719][1] = { 0, 1, 0, -1, 1, 0, -1, 0, -1, 0, 1, -1 };  // 38-1
    map[635][0] = map[635][1] = { 0, 1, -1, 1, 1, 0, 1, -1, -1, 0, -1, -1 };   // 70-0
    map[1659][0] = map[1659][1] = { 0, 1, -1, 1, 1, 0, 1, -1, -1, 0, 1, -1 };  // 70-1
    map[2887][0] = map[2887][1] = { 0, 0, 1, -1, -1, -1, 1, -1, 1, 0, -1, 0 }; // 26-0
    map[2919][0] = map[2919][1] = { 0, 0, 1, -1, -1, 0, 1, -1, 1, 0, -1, 0 };  // 26-1
    map[3659][0] = map[3659][1] = { 0, 0, -1, 1, -1, -1, 1, -1, -1, 0, 1, 0 }; // 74-0
    map[3691][0] = map[3691][1] = { 0, 0, -1, 1, -1, 0, 1, -1, -1, 0, 1, 0 };  // 74-1
    map[1837][0] = map[1837][1] = { 0, -1, 1, 1, -1, 0, -1, -1, 1, 0, 1, -1 }; // 82-0
    map[1901][0] = map[1901][1] = { 0, -1, 1, 1, -1, 0, 1, -1, 1, 0, 1, -1 };  // 82-1
    map[1261][0] = map[1261][1] = { 0, -1, 0, 1, -1, 0, 1, 0, -1, -1, 1, -1 }; // 98-0
    map[1773][0] = map[1773][1] = { 0, -1, 0, 1, -1, 0, 1, 0, -1, 0, 1, -1 };  // 98-1
    map[3809][0] = map[3809][1] = { 0, -1, -1, -1, -1, 0, 1, 1, -1, 0, 1, 1 }; // 194-0
    map[3817][0] = map[3817][1] = { 0, -1, -1, 1, -1, 0, 1, 1, -1, 0, 1, 1 };  // 194-1
    map[3444][0] = map[3444][1] = { -1, -1, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0 }; // 28-0
    map[3446][0] = map[3446][1] = { -1, 0, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0 };  // 28-1
    map[3764][0] = map[3764][1] = { -1, -1, 1, -1, 0, 0, -1, 1, -1, 1, 0, 0 }; // 44-0
    map[3766][0] = map[3766][1] = { -1, 0, 1, -1, 0, 0, -1, 1, -1, 1, 0, 0 };  // 44-1
    map[2002][0] = map[2002][1] = { -1, 0, -1, -1, 0, -1, 1, 1, 1, 1, 0, -1 }; // 52-0
    map[2006][0] = map[2006][1] = { -1, 0, 1, -1, 0, -1, 1, 1, 1, 1, 0, -1 };  // 52-1
    map[734][0] = map[734][1] = { -1, 0, 1, 0, 0, -1, 0, 1, -1, 1, -1, -1 };   // 100-0
    map[1758][0] = map[1758][1] = { -1, 0, 1, 0, 0, -1, 0, 1, -1, 1, 0, -1 };  // 100-1
    map[3614][0] = map[3614][1] = { -1, 0, 1, 1, 0, -1, -1, -1, -1, 1, 0, 1 }; // 164-0
    map[3742][0] = map[3742][1] = { -1, 0, 1, 1, 0, -1, -1, 1, -1, 1, 0, 1 };  // 164-1
    map[3042][0] = map[3042][1] = { -1, 0, -1, -1, -1, 0, 1, 1, 1, 1, -1, 0 }; // 56-0
    map[3046][0] = map[3046][1] = { -1, 0, 1, -1, -1, 0, 1, 1, 1, 1, -1, 0 };  // 56-1
    map[3374][0] = map[3374][1] = { -1, 0, 1, 1, -1, 0, -1, -1, 1, -1, 1, 0 }; // 88-0
    map[3438][0] = map[3438][1] = { -1, 0, 1, 1, -1, 0, 1, -1, 1, -1, 1, 0 };  // 88-1
    map[494][0] = map[494][1] = { -1, 0, 1, 0, -1, 0, 1, 0, 1, -1, -1, -1 };   // 152-0
    map[2542][0] = map[2542][1] = { -1, 0, 1, 0, -1, 0, 1, 0, 1, -1, -1, 0 };  // 152-1
    //--------------------------------------------------------------------
    // Case 4 with # Voxel-configurations = 8:
    map[2999][0] = map[2999][1] = { 0, 1, 2, -1, 0, 1, -1, 2, 0, 2, -1, 1 }; // 41
    map[3451][0] = map[3451][1] = { 0, 1, -1, 2, 0, 1, 2, -1, 0, -1, 2, 1 }; // 73
    map[2013][0] = map[2013][1] = { 0, -1, 1, 2, 0, -1, 2, 1, 0, 1, 2, -1 }; // 97
    map[1911][0] = map[1911][1] = { 0, 1, 2, -1, 1, 0, 2, -1, 2, 0, 1, -1 }; // 22
    map[3771][0] = map[3771][1] = { 0, 1, -1, 2, 1, 0, -1, 2, -1, 0, 1, 2 }; // 134
    map[3053][0] = map[3053][1] = { 0, -1, 1, 2, -1, 0, 1, 2, 1, 0, -1, 2 }; // 146
    map[3550][0] = map[3550][1] = { -1, 0, 1, 2, 0, -1, 1, 2, 1, -1, 0, 2 }; // 148
    map[3822][0] = map[3822][1] = { -1, 0, 1, 2, -1, 0, 2, 1, -1, 1, 2, 0 }; // 104
    //--------------------------------------------------------------------
    // Case 5 with # Voxel-configurations = 6:
    map[4080][0] = { -1, -1, -1, -1, 0, 0, 1, 1, 0, 0, 1, 1 }; // 195-0
    map[4081][0] = { 0, -1, -1, -1, 0, 0, 1, 1, 0, 0, 1, 1 };  // 195-1
    map[4088][0] = { -1, -1, -1, 1, 0, 0, 1, 1, 0, 0, 1, 1 };  // 195-2
    map[4089][0] = { 0, -1, -1, 1, 0, 0, 1, 1, 0, 0, 1, 1 };   // 195-3
    map[3855][0] = { 0, 0, 1, 1, -1, -1, -1, -1, 0, 1, 0, 1 }; // 165-0
    map[3871][0] = { 0, 0, 1, 1, 0, -1, -1, -1, 0, 1, 0, 1 };  // 165-1
    map[3983][0] = { 0, 0, 1, 1, -1, -1, -1, 1, 0, 1, 0, 1 };  // 165-2
    map[3999][0] = { 0, 0, 1, 1, 0, -1, -1, 1, 0, 1, 0, 1 };   // 165-3
    map[255][0] = { 0, 1, 0, 1, 0, 1, 0, 1, -1, -1, -1, -1 };  // 153-0
    map[511][0] = { 0, 1, 0, 1, 0, 1, 0, 1, 0, -1, -1, -1 };   // 153-1
    map[2303][0] = { 0, 1, 0, 1, 0, 1, 0, 1, -1, -1, -1, 1 };  // 153-2
    map[2559][0] = { 0, 1, 0, 1, 0, 1, 0, 1, 0, -1, -1, 1 };   // 153-3
    map[255][1] = { 0, 1, 0, 1, 1, 0, 1, 0, -1, -1, -1, -1 };  // 102-0
    map[767][1] = { 0, 1, 0, 1, 1, 0, 1, 0, -1, 0, -1, -1 };   // 102-1
    map[1279][1] = { 0, 1, 0, 1, 1, 0, 1, 0, -1, -1, 1, -1 };  // 102-2
    map[1791][1] = { 0, 1, 0, 1, 1, 0, 1, 0, -1, 0, 1, -1 };   // 102-3
    map[3855][1] = { 0, 0, 1, 1, -1, -1, -1, -1, 1, 0, 1, 0 }; // 90-0
    map[3887][1] = { 0, 0, 1, 1, -1, 0, -1, -1, 1, 0, 1, 0 };  // 90-1
    map[3919][1] = { 0, 0, 1, 1, -1, -1, 1, -1, 1, 0, 1, 0 };  // 90-2
    map[3951][1] = { 0, 0, 1, 1, -1, 0, 1, -1, 1, 0, 1, 0 };   // 90-3
    map[4080][1] = { -1, -1, -1, -1, 0, 0, 1, 1, 1, 1, 0, 0 }; // 60-0
    map[4082][1] = { -1, 0, -1, -1, 0, 0, 1, 1, 1, 1, 0, 0 };  // 60-1
    map[4084][1] = { -1, -1, 1, -1, 0, 0, 1, 1, 1, 1, 0, 0 };  // 60-2
    map[4086][1] = { -1, 0, 1, -1, 0, 0, 1, 1, 1, 1, 0, 0 };   // 60-3
    //--------------------------------------------------------------------
    // Case 6 with # Voxel-configurations = 24:
    map[4010][0] = { -1, 0, -1, 1, -1, 0, -1, 1, 0, 0, 0, 1 }; // 135-0
    map[4011][0] = { 0, 0, -1, 1, -1, 0, -1, 1, 0, 0, 0, 1 };  // 135-1
    map[4026][0] = { -1, 0, -1, 1, 0, 0, -1, 1, 0, 0, 0, 1 };  // 135-2
    map[4027][0] = { 0, 0, -1, 1, 0, 0, -1, 1, 0, 0, 0, 1 };   // 135-3
    map[3930][0] = { -1, 0, -1, 1, 0, -1, 1, -1, 0, 0, 1, 0 }; // 75-0
    map[3931][0] = { 0, 0, -1, 1, 0, -1, 1, -1, 0, 0, 1, 0 };  // 75-1
    map[3962][0] = { -1, 0, -1, 1, 0, 0, 1, -1, 0, 0, 1, 0 };  // 75-2
    map[3963][0] = { 0, 0, -1, 1, 0, 0, 1, -1, 0, 0, 1, 0 };   // 75-3
    map[2812][0] = { -1, -1, 0, 1, 0, 0, 0, 1, -1, 0, -1, 1 }; // 147-0
    map[2813][0] = { 0, -1, 0, 1, 0, 0, 0, 1, -1, 0, -1, 1 };  // 147-1
    map[3068][0] = { -1, -1, 0, 1, 0, 0, 0, 1, 0, 0, -1, 1 };  // 147-2
    map[3069][0] = { 0, -1, 0, 1, 0, 0, 0, 1, 0, 0, -1, 1 };   // 147-3
    map[1532][0] = { -1, -1, 0, 1, 0, 0, 1, 0, 0, -1, 1, -1 }; // 99-0
    map[1533][0] = { 0, -1, 0, 1, 0, 0, 1, 0, 0, -1, 1, -1 };  // 99-1
    map[2044][0] = { -1, -1, 0, 1, 0, 0, 1, 0, 0, 0, 1, -1 };  // 99-2
    map[2045][0] = { 0, -1, 0, 1, 0, 0, 1, 0, 0, 0, 1, -1 };   // 99-3
    map[4005][0] = { 0, -1, 1, -1, -1, 0, -1, 1, 0, 1, 0, 0 }; // 45-0
    map[4007][0] = { 0, 0, 1, -1, -1, 0, -1, 1, 0, 1, 0, 0 };  // 45-1
    map[4021][0] = { 0, -1, 1, -1, 0, 0, -1, 1, 0, 1, 0, 0 };  // 45-2
    map[4023][0] = { 0, 0, 1, -1, 0, 0, -1, 1, 0, 1, 0, 0 };   // 45-3
    map[3279][0] = { 0, 0, 0, 1, -1, -1, 0, 1, -1, -1, 0, 1 }; // 149-0
    map[3295][0] = { 0, 0, 0, 1, 0, -1, 0, 1, -1, -1, 0, 1 };  // 149-1
    map[3535][0] = { 0, 0, 0, 1, -1, -1, 0, 1, 0, -1, 0, 1 };  // 149-2
    map[3551][0] = { 0, 0, 0, 1, 0, -1, 0, 1, 0, -1, 0, 1 };   // 149-3
    map[975][0] = { 0, 0, 1, 0, -1, -1, 0, 1, 0, 1, -1, -1 };  // 101-0
    map[991][0] = { 0, 0, 1, 0, 0, -1, 0, 1, 0, 1, -1, -1 };   // 101-1
    map[1999][0] = { 0, 0, 1, 0, -1, -1, 0, 1, 0, 1, 0, -1 };  // 101-2
    map[2015][0] = { 0, 0, 1, 0, 0, -1, 0, 1, 0, 1, 0, -1 };   // 101-3
    map[2803][0] = { 0, 1, -1, -1, 0, 1, 0, 0, -1, 0, -1, 1 }; // 57-0
    map[2807][0] = { 0, 1, 0, -1, 0, 1, 0, 0, -1, 0, -1, 1 };  // 57-1
    map[3059][0] = { 0, 1, -1, -1, 0, 1, 0, 0, 0, 0, -1, 1 };  // 57-2
    map[3063][0] = { 0, 1, 0, -1, 0, 1, 0, 0, 0, 0, -1, 1 };   // 57-3
    map[3135][0] = { 0, 1, 0, 0, 0, 1, -1, -1, -1, -1, 0, 1 }; // 89-0
    map[3199][0] = { 0, 1, 0, 0, 0, 1, 0, -1, -1, -1, 0, 1 };  // 89-1
    map[3391][0] = { 0, 1, 0, 0, 0, 1, -1, -1, 0, -1, 0, 1 };  // 89-2
    map[3455][0] = { 0, 1, 0, 0, 0, 1, 0, -1, 0, -1, 0, 1 };   // 89-3
    map[831][0] = { 0, 1, 1, 1, 0, 1, -1, -1, 0, 1, -1, -1 };  // 169-0
    map[959][0] = { 0, 1, 1, 1, 0, 1, -1, 1, 0, 1, -1, -1 };   // 169-1
    map[2879][0] = { 0, 1, 1, 1, 0, 1, -1, -1, 0, 1, -1, 1 };  // 169-2
    map[3007][0] = { 0, 1, 1, 1, 0, 1, -1, 1, 0, 1, -1, 1 };   // 169-3
    map[1523][0] = { 0, 1, -1, -1, 0, 1, 1, 1, 0, -1, 1, -1 }; // 201-0
    map[1531][0] = { 0, 1, -1, 1, 0, 1, 1, 1, 0, -1, 1, -1 };  // 201-1
    map[3571][0] = { 0, 1, -1, -1, 0, 1, 1, 1, 0, -1, 1, 1 };  // 201-2
    map[3579][0] = { 0, 1, -1, 1, 0, 1, 1, 1, 0, -1, 1, 1 };   // 201-3
    map[3925][0] = { 0, -1, 1, -1, 0, -1, 1, -1, 0, 1, 1, 1 }; // 225-0
    map[3933][0] = { 0, -1, 1, 1, 0, -1, 1, -1, 0, 1, 1, 1 };  // 225-1
    map[4053][0] = { 0, -1, 1, -1, 0, -1, 1, 1, 0, 1, 1, 1 };  // 225-2
    map[4061][0] = { 0, -1, 1, 1, 0, -1, 1, 1, 0, 1, 1, 1 };   // 225-3
    map[3925][1] = { 0, -1, 1, -1, 0, -1, 1, -1, 1, 0, 0, 0 }; // 30-0
    map[3927][1] = { 0, 0, 1, -1, 0, -1, 1, -1, 1, 0, 0, 0 };  // 30-1
    map[3957][1] = { 0, -1, 1, -1, 0, 0, 1, -1, 1, 0, 0, 0 };  // 30-2
    map[3959][1] = { 0, 0, 1, -1, 0, 0, 1, -1, 1, 0, 0, 0 };   // 30-3
    map[1523][1] = { 0, 1, -1, -1, 1, 0, 0, 0, 0, -1, 1, -1 }; // 54-0
    map[1527][1] = { 0, 1, 0, -1, 1, 0, 0, 0, 0, -1, 1, -1 };  // 54-1
    map[2035][1] = { 0, 1, -1, -1, 1, 0, 0, 0, 0, 0, 1, -1 };  // 54-2
    map[2039][1] = { 0, 1, 0, -1, 1, 0, 0, 0, 0, 0, 1, -1 };   // 54-3
    map[831][1] = { 0, 1, 1, 1, 1, 0, -1, -1, 1, 0, -1, -1 };  // 86-0
    map[895][1] = { 0, 1, 1, 1, 1, 0, 1, -1, 1, 0, -1, -1 };   // 86-1
    map[1855][1] = { 0, 1, 1, 1, 1, 0, -1, -1, 1, 0, 1, -1 };  // 86-2
    map[1919][1] = { 0, 1, 1, 1, 1, 0, 1, -1, 1, 0, 1, -1 };   // 86-3
    map[3135][1] = { 0, 1, 0, 0, 1, 0, -1, -1, -1, -1, 1, 0 }; // 166-0
    map[3263][1] = { 0, 1, 0, 0, 1, 0, -1, 0, -1, -1, 1, 0 };  // 166-1
    map[3647][1] = { 0, 1, 0, 0, 1, 0, -1, -1, -1, 0, 1, 0 };  // 166-2
    map[3775][1] = { 0, 1, 0, 0, 1, 0, -1, 0, -1, 0, 1, 0 };   // 166-3
    map[2803][1] = { 0, 1, -1, -1, 1, 0, 1, 1, -1, 0, -1, 1 }; // 198-0
    map[2811][1] = { 0, 1, -1, 1, 1, 0, 1, 1, -1, 0, -1, 1 };  // 198-1
    map[3827][1] = { 0, 1, -1, -1, 1, 0, 1, 1, -1, 0, 1, 1 };  // 198-2
    map[3835][1] = { 0, 1, -1, 1, 1, 0, 1, 1, -1, 0, 1, 1 };   // 198-3
    map[975][1] = { 0, 0, 1, 0, -1, -1, 1, 0, 1, 0, -1, -1 };  // 154-0
    map[1007][1] = { 0, 0, 1, 0, -1, 0, 1, 0, 1, 0, -1, -1 };  // 154-1
    map[3023][1] = { 0, 0, 1, 0, -1, -1, 1, 0, 1, 0, -1, 0 };  // 154-2
    map[3055][1] = { 0, 0, 1, 0, -1, 0, 1, 0, 1, 0, -1, 0 };   // 154-3
    map[3279][1] = { 0, 0, 0, 1, -1, -1, 1, 0, -1, -1, 1, 0 }; // 106-0
    map[3311][1] = { 0, 0, 0, 1, -1, 0, 1, 0, -1, -1, 1, 0 };  // 106-1
    map[3791][1] = { 0, 0, 0, 1, -1, -1, 1, 0, -1, 0, 1, 0 };  // 106-2
    map[3823][1] = { 0, 0, 0, 1, -1, 0, 1, 0, -1, 0, 1, 0 };   // 106-3
    map[4005][1] = { 0, -1, 1, -1, -1, 0, -1, 1, 1, 0, 1, 1 }; // 210-0
    map[4013][1] = { 0, -1, 1, 1, -1, 0, -1, 1, 1, 0, 1, 1 };  // 210-1
    map[4069][1] = { 0, -1, 1, -1, -1, 0, 1, 1, 1, 0, 1, 1 };  // 210-2
    map[4077][1] = { 0, -1, 1, 1, -1, 0, 1, 1, 1, 0, 1, 1 };   // 210-3
    map[1532][1] = { -1, -1, 1, 0, 0, 0, 1, 0, 1, -1, 0, -1 }; // 156-0
    map[1534][1] = { -1, 0, 1, 0, 0, 0, 1, 0, 1, -1, 0, -1 };  // 156-1
    map[3580][1] = { -1, -1, 1, 0, 0, 0, 1, 0, 1, -1, 0, 0 };  // 156-2
    map[3582][1] = { -1, 0, 1, 0, 0, 0, 1, 0, 1, -1, 0, 0 };   // 156-3
    map[2812][1] = { -1, -1, 1, 0, 0, 0, 0, 1, -1, 1, -1, 0 }; // 108-0
    map[2814][1] = { -1, 0, 1, 0, 0, 0, 0, 1, -1, 1, -1, 0 };  // 108-1
    map[3836][1] = { -1, -1, 1, 0, 0, 0, 0, 1, -1, 1, 0, 0 };  // 108-2
    map[3838][1] = { -1, 0, 1, 0, 0, 0, 0, 1, -1, 1, 0, 0 };   // 108-3
    map[3930][1] = { -1, 0, -1, 1, 0, -1, 1, -1, 1, 1, 0, 1 }; // 180-0
    map[3934][1] = { -1, 0, 1, 1, 0, -1, 1, -1, 1, 1, 0, 1 };  // 180-1
    map[4058][1] = { -1, 0, -1, 1, 0, -1, 1, 1, 1, 1, 0, 1 };  // 180-2
    map[4062][1] = { -1, 0, 1, 1, 0, -1, 1, 1, 1, 1, 0, 1 };   // 180-3
    map[4010][1] = { -1, 0, -1, 1, -1, 0, -1, 1, 1, 1, 1, 0 }; // 120-0
    map[4014][1] = { -1, 0, 1, 1, -1, 0, -1, 1, 1, 1, 1, 0 };  // 120-1
    map[4074][1] = { -1, 0, -1, 1, -1, 0, 1, 1, 1, 1, 1, 0 };  // 120-2
    map[4078][1] = { -1, 0, 1, 1, -1, 0, 1, 1, 1, 1, 1, 0 };   // 120-3
    //--------------------------------------------------------------------
    // Case 7 with # Voxel-configurations = 2:
    map[4095][0] = { 0, 1, 2, 3, 0, 1, 3, 2, 0, 2, 3, 1 }; // 105
    map[4095][1] = { 0, 1, 2, 3, 1, 0, 2, 3, 2, 0, 1, 3 }; // 150
    return map;
  }
  template <uint8_t QuadId>
  static int8_t GetNonManiFoldPointIndex(EdgeCaseType edgeCase, bool s0IsBackground)
  {
    static_assert(QuadId < 12, "QuadId must be between 0 and 11 (inclusive)");
    static constexpr auto eToNMDPmap = SurfaceNets::EdgeCaseToNonManifoldPointIndicesMap();
    return eToNMDPmap[edgeCase][s0IsBackground][QuadId];
  }

  /**
   * Given a non-manifold edge case, and whether s0 is background, return the corresponding manifold
   * sub edge cases.
   *
   * For each non-manifold edge case, the function generates all possible sub edge cases
   * needed to cover the groups of duplicate points. Each sub-case is represented as a bitset
   * where bits set to 1 indicate the points belonging to that group.
   *
   * The sub-cases are computed by analyzing the point indices of the non-manifold edge case.
   * The number of sub-cases for a given edge case is determined by the number of duplicate points
   * which represents the number of unique groups. For each group, a bitset is generated with 1s at
   * the indices corresponding to points in that group, and 0s elsewhere. For manifold cases
   * (i.e., no duplicate points), the sub-case is simply the edge case itself.
   *
   * The mapping also takes into account whether the first point (s0) is part of the background
   * or not. Some edge cases can yield two distinct manifold configurations depending on the
   * background state of s0.
   *
   * The resulting table is a constexpr array of shape [4096][2][5]:
   * - 4096: total number of possible non-manifold edge cases
   * - 2: background state of s0 (false/true)
   * - 4: maximum number of sub-cases needed to cover all duplicate points in any edge case
   *
   * This precomputed mapping allows efficient stencil generation for manifold processing
   * without evaluating duplicate point groups at runtime.
   */
  static constexpr std::array<std::array<std::array<EdgeCaseType, 4>, 2>, 4096>
  EdgeCaseToManifoldSubEdgeCasesMap()
  {
    std::array<std::array<std::array<EdgeCaseType, 4>, 2>, 4096> map{};
    // initialize assuming all edge cases are manifold manifold
    for (EdgeCaseType edgeCase = 0; edgeCase < 4095; ++edgeCase)
    {
      // manifold case, the sub edge case is the edge case itself
      map[edgeCase][0] = map[edgeCase][1] = { edgeCase, 0, 0, 0 };
    }
    // --------------------------------------------------------------------
    // Case 1 with # Voxel-configurations = 4: TODO needs work in stencils
    map[2457][0] = map[2457][1] = { 273, 2184, 0, 0 }; // 129
    map[1641][0] = map[1641][1] = { 545, 1096, 0, 0 }; // 66
    map[1686][0] = map[1686][1] = { 1042, 644, 0, 0 }; // 36
    map[2406][0] = map[2406][1] = { 2082, 324, 0, 0 }; // 24
    //--------------------------------------------------------------------
    // Case 2 with # Voxel-configurations = 16: TODO: this is great
    map[2355][0] = map[2355][1] = { 273, 2082, 0, 0 };  // 9
    map[917][0] = map[917][1] = { 273, 644, 0, 0 };     // 33
    map[1369][0] = map[1369][1] = { 273, 1096, 0, 0 };  // 65
    map[1587][0] = map[1587][1] = { 545, 1042, 0, 0 };  // 6
    map[869][0] = map[869][1] = { 545, 324, 0, 0 };     // 18
    map[2729][0] = map[2729][1] = { 545, 2184, 0, 0 };  // 130
    map[1366][0] = map[1366][1] = { 1042, 324, 0, 0 };  // 20
    map[3226][0] = map[3226][1] = { 1042, 2184, 0, 0 }; // 132
    map[2726][0] = map[2726][1] = { 2082, 644, 0, 0 };  // 40
    map[3178][0] = map[3178][1] = { 2082, 1096, 0, 0 }; // 72
    map[2508][0] = map[2508][1] = { 324, 2184, 0, 0 };  // 144
    map[1740][0] = map[1740][1] = { 644, 1096, 0, 0 };  // 96
    //--------------------------------------------------------------------
    // Case 3 with # Voxel-configurations = 64:
    map[1912][0] = map[1912][1] = { 816, 1096, 0, 0 };  // 67-0
    map[1913][0] = map[1913][1] = { 817, 1096, 0, 0 };  // 67-1
    map[3000][0] = map[3000][1] = { 816, 2184, 0, 0 };  // 131-0
    map[3001][0] = map[3001][1] = { 817, 2184, 0, 0 };  // 131-1
    map[1927][0] = map[1927][1] = { 1283, 644, 0, 0 };  // 37-0
    map[1943][0] = map[1943][1] = { 1299, 644, 0, 0 };  // 37-1
    map[3467][0] = map[3467][1] = { 1283, 2184, 0, 0 }; // 133-0
    map[3483][0] = map[3483][1] = { 1299, 2184, 0, 0 }; // 133-1
    map[2167][0] = map[2167][1] = { 85, 2082, 0, 0 };   // 25-0
    map[2423][0] = map[2423][1] = { 341, 2082, 0, 0 };  // 25-1
    map[443][0] = map[443][1] = { 273, 170, 0, 0 };     // 137-0
    map[2491][0] = map[2491][1] = { 273, 2218, 0, 0 };  // 137-1
    map[2269][0] = map[2269][1] = { 85, 2184, 0, 0 };   // 145-0
    map[2525][0] = map[2525][1] = { 341, 2184, 0, 0 };  // 145-1
    map[2845][0] = map[2845][1] = { 273, 2572, 0, 0 };  // 161-0
    map[2973][0] = map[2973][1] = { 273, 2700, 0, 0 };  // 161-1
    map[3537][0] = map[3537][1] = { 273, 3264, 0, 0 };  // 193-0
    map[3545][0] = map[3545][1] = { 273, 3272, 0, 0 };  // 193-1
    map[1207][0] = map[1207][1] = { 165, 1042, 0, 0 };  // 38-0
    map[1719][0] = map[1719][1] = { 677, 1042, 0, 0 };  // 38-1
    map[635][0] = map[635][1] = { 545, 90, 0, 0 };      // 70-0
    map[1659][0] = map[1659][1] = { 545, 1114, 0, 0 };  // 70-1
    map[2887][0] = map[2887][1] = { 2563, 324, 0, 0 };  // 26-0
    map[2919][0] = map[2919][1] = { 2595, 324, 0, 0 };  // 26-1
    map[3659][0] = map[3659][1] = { 2563, 1096, 0, 0 }; // 74-0
    map[3691][0] = map[3691][1] = { 2595, 1096, 0, 0 }; // 74-1
    map[1837][0] = map[1837][1] = { 545, 1292, 0, 0 };  // 82-0
    map[1901][0] = map[1901][1] = { 545, 1356, 0, 0 };  // 82-1
    map[1261][0] = map[1261][1] = { 165, 1096, 0, 0 };  // 98-0
    map[1773][0] = map[1773][1] = { 677, 1096, 0, 0 };  // 98-1
    map[3809][0] = map[3809][1] = { 545, 3264, 0, 0 };  // 194-0
    map[3817][0] = map[3817][1] = { 545, 3272, 0, 0 };  // 194-1
    map[3444][0] = map[3444][1] = { 3120, 324, 0, 0 };  // 28-0
    map[3446][0] = map[3446][1] = { 3122, 324, 0, 0 };  // 28-1
    map[3764][0] = map[3764][1] = { 3120, 644, 0, 0 };  // 44-0
    map[3766][0] = map[3766][1] = { 3122, 644, 0, 0 };  // 44-1
    map[2002][0] = map[2002][1] = { 1042, 960, 0, 0 };  // 52-0
    map[2006][0] = map[2006][1] = { 1042, 964, 0, 0 };  // 52-1
    map[734][0] = map[734][1] = { 90, 644, 0, 0 };      // 100-0
    map[1758][0] = map[1758][1] = { 1114, 644, 0, 0 };  // 100-1
    map[3614][0] = map[3614][1] = { 1042, 2572, 0, 0 }; // 164-0
    map[3742][0] = map[3742][1] = { 1042, 2700, 0, 0 }; // 164-1
    map[3042][0] = map[3042][1] = { 2082, 960, 0, 0 };  // 56-0
    map[3046][0] = map[3046][1] = { 2082, 964, 0, 0 };  // 56-1
    map[3374][0] = map[3374][1] = { 2082, 1292, 0, 0 }; // 88-0
    map[3438][0] = map[3438][1] = { 2082, 1356, 0, 0 }; // 88-1
    map[494][0] = map[494][1] = { 170, 324, 0, 0 };     // 152-0
    map[2542][0] = map[2542][1] = { 2218, 324, 0, 0 };  // 152-1
    //--------------------------------------------------------------------
    // Case 4 with # Voxel-configurations = 128:
    map[2999][0] = map[2999][1] = { 273, 2082, 644, 0 };  // 41
    map[3451][0] = map[3451][1] = { 273, 2082, 1096, 0 }; // 73
    map[2013][0] = map[2013][1] = { 273, 644, 1096, 0 };  // 97
    map[1911][0] = map[1911][1] = { 545, 1042, 324, 0 };  // 22
    map[3771][0] = map[3771][1] = { 545, 1042, 2184, 0 }; // 134
    map[3053][0] = map[3053][1] = { 545, 324, 2184, 0 };  // 146
    map[3550][0] = map[3550][1] = { 1042, 324, 2184, 0 }; // 148
    map[3822][0] = map[3822][1] = { 2082, 644, 1096, 0 }; // 104
    //--------------------------------------------------------------------
    // Case 5 with # Voxel-configurations = 512:
    map[4080][0] = { 816, 3264, 0, 0 };  // 195-0
    map[4081][0] = { 817, 3264, 0, 0 };  // 195-1
    map[4088][0] = { 816, 3272, 0, 0 };  // 195-2
    map[4089][0] = { 817, 3272, 0, 0 };  // 195-3
    map[3855][0] = { 1283, 2572, 0, 0 }; // 165-0
    map[3871][0] = { 1299, 2572, 0, 0 }; // 165-1
    map[3983][0] = { 1283, 2700, 0, 0 }; // 165-2
    map[3999][0] = { 1299, 2700, 0, 0 }; // 165-3
    map[255][0] = { 85, 170, 0, 0 };     // 153-0
    map[511][0] = { 341, 170, 0, 0 };    // 153-1
    map[2303][0] = { 85, 2218, 0, 0 };   // 153-2
    map[2559][0] = { 341, 2218, 0, 0 };  // 153-3
    map[255][1] = { 165, 90, 0, 0 };     // 102-0
    map[767][1] = { 677, 90, 0, 0 };     // 102-1
    map[1279][1] = { 165, 1114, 0, 0 };  // 102-2
    map[1791][1] = { 677, 1114, 0, 0 };  // 102-3
    map[3855][1] = { 2563, 1292, 0, 0 }; // 90-0
    map[3887][1] = { 2595, 1292, 0, 0 }; // 90-1
    map[3919][1] = { 2563, 1356, 0, 0 }; // 90-2
    map[3951][1] = { 2595, 1356, 0, 0 }; // 90-3
    map[4080][1] = { 3120, 960, 0, 0 };  // 60-0
    map[4082][1] = { 3122, 960, 0, 0 };  // 60-1
    map[4084][1] = { 3120, 964, 0, 0 };  // 60-2
    map[4086][1] = { 3122, 964, 0, 0 };  // 60-3
    //--------------------------------------------------------------------
    // Case 6 with # Voxel-configurations = 24:
    map[4010][0] = { 1826, 2184, 0, 0 }; // 135-0
    map[4011][0] = { 1827, 2184, 0, 0 }; // 135-1
    map[4026][0] = { 1842, 2184, 0, 0 }; // 135-2
    map[4027][0] = { 1843, 2184, 0, 0 }; // 135-3
    map[3930][0] = { 2834, 1096, 0, 0 }; // 75-0
    map[3931][0] = { 2835, 1096, 0, 0 }; // 75-1
    map[3962][0] = { 2866, 1096, 0, 0 }; // 75-2
    map[3963][0] = { 2867, 1096, 0, 0 }; // 75-3
    map[2812][0] = { 628, 2184, 0, 0 };  // 147-0
    map[2813][0] = { 629, 2184, 0, 0 };  // 147-1
    map[3068][0] = { 884, 2184, 0, 0 };  // 147-2
    map[3069][0] = { 885, 2184, 0, 0 };  // 147-3
    map[1532][0] = { 436, 1096, 0, 0 };  // 99-0
    map[1533][0] = { 437, 1096, 0, 0 };  // 99-1
    map[2044][0] = { 948, 1096, 0, 0 };  // 99-2
    map[2045][0] = { 949, 1096, 0, 0 };  // 99-3
    map[4005][0] = { 3361, 644, 0, 0 };  // 45-0
    map[4007][0] = { 3363, 644, 0, 0 };  // 45-1
    map[4021][0] = { 3377, 644, 0, 0 };  // 45-2
    map[4023][0] = { 3379, 644, 0, 0 };  // 45-3
    map[3279][0] = { 1095, 2184, 0, 0 }; // 149-0
    map[3295][0] = { 1111, 2184, 0, 0 }; // 149-1
    map[3535][0] = { 1351, 2184, 0, 0 }; // 149-2
    map[3551][0] = { 1367, 2184, 0, 0 }; // 149-3
    map[975][0] = { 331, 644, 0, 0 };    // 101-0
    map[991][0] = { 347, 644, 0, 0 };    // 101-1
    map[1999][0] = { 1355, 644, 0, 0 };  // 101-2
    map[2015][0] = { 1371, 644, 0, 0 };  // 101-3
    map[2803][0] = { 721, 2082, 0, 0 };  // 57-0
    map[2807][0] = { 725, 2082, 0, 0 };  // 57-1
    map[3059][0] = { 977, 2082, 0, 0 };  // 57-2
    map[3063][0] = { 981, 2082, 0, 0 };  // 57-3
    map[3135][0] = { 1053, 2082, 0, 0 }; // 89-0
    map[3199][0] = { 1117, 2082, 0, 0 }; // 89-1
    map[3391][0] = { 1309, 2082, 0, 0 }; // 89-2
    map[3455][0] = { 1373, 2082, 0, 0 }; // 89-3
    map[831][0] = { 273, 558, 0, 0 };    // 169-0
    map[959][0] = { 273, 686, 0, 0 };    // 169-1
    map[2879][0] = { 273, 2606, 0, 0 };  // 169-2
    map[3007][0] = { 273, 2734, 0, 0 };  // 169-3
    map[1523][0] = { 273, 1250, 0, 0 };  // 201-0
    map[1531][0] = { 273, 1258, 0, 0 };  // 201-1
    map[3571][0] = { 273, 3298, 0, 0 };  // 201-2
    map[3579][0] = { 273, 3306, 0, 0 };  // 201-3
    map[3925][0] = { 273, 3652, 0, 0 };  // 225-0
    map[3933][0] = { 273, 3660, 0, 0 };  // 225-1
    map[4053][0] = { 273, 3780, 0, 0 };  // 225-2
    map[4061][0] = { 273, 3788, 0, 0 };  // 225-3
    map[3925][1] = { 3601, 324, 0, 0 };  // 30-0
    map[3927][1] = { 3603, 324, 0, 0 };  // 30-1
    map[3957][1] = { 3633, 324, 0, 0 };  // 30-2
    map[3959][1] = { 3635, 324, 0, 0 };  // 30-3
    map[1523][1] = { 481, 1042, 0, 0 };  // 54-0
    map[1527][1] = { 485, 1042, 0, 0 };  // 54-1
    map[2035][1] = { 993, 1042, 0, 0 };  // 54-2
    map[2039][1] = { 997, 1042, 0, 0 };  // 54-3
    map[831][1] = { 545, 286, 0, 0 };    // 86-0
    map[895][1] = { 545, 350, 0, 0 };    // 86-1
    map[1855][1] = { 545, 1310, 0, 0 };  // 86-2
    map[1919][1] = { 545, 1374, 0, 0 };  // 86-3
    map[3135][1] = { 2093, 1042, 0, 0 }; // 166-0
    map[3263][1] = { 2221, 1042, 0, 0 }; // 166-1
    map[3647][1] = { 2605, 1042, 0, 0 }; // 166-2
    map[3775][1] = { 2733, 1042, 0, 0 }; // 166-3
    map[2803][1] = { 545, 2258, 0, 0 };  // 198-0
    map[2811][1] = { 545, 2266, 0, 0 };  // 198-1
    map[3827][1] = { 545, 3282, 0, 0 };  // 198-2
    map[3835][1] = { 545, 3290, 0, 0 };  // 198-3
    map[975][1] = { 651, 324, 0, 0 };    // 154-0
    map[1007][1] = { 683, 324, 0, 0 };   // 154-1
    map[3023][1] = { 2699, 324, 0, 0 };  // 154-2
    map[3055][1] = { 2731, 324, 0, 0 };  // 154-3
    map[3279][1] = { 2183, 1096, 0, 0 }; // 106-0
    map[3311][1] = { 2215, 1096, 0, 0 }; // 106-1
    map[3791][1] = { 2695, 1096, 0, 0 }; // 106-2
    map[3823][1] = { 2727, 1096, 0, 0 }; // 106-3
    map[4005][1] = { 545, 3460, 0, 0 };  // 210-0
    map[4013][1] = { 545, 3468, 0, 0 };  // 210-1
    map[4069][1] = { 545, 3524, 0, 0 };  // 210-2
    map[4077][1] = { 545, 3532, 0, 0 };  // 210-3
    map[1532][1] = { 1208, 324, 0, 0 };  // 156-0
    map[1534][1] = { 1210, 324, 0, 0 };  // 156-1
    map[3580][1] = { 3256, 324, 0, 0 };  // 156-2
    map[3582][1] = { 3258, 324, 0, 0 };  // 156-3
    map[2812][1] = { 2168, 644, 0, 0 };  // 108-0
    map[2814][1] = { 2170, 644, 0, 0 };  // 108-1
    map[3836][1] = { 3192, 644, 0, 0 };  // 108-2
    map[3838][1] = { 3194, 644, 0, 0 };  // 108-3
    map[3930][1] = { 1042, 2888, 0, 0 }; // 180-0
    map[3934][1] = { 1042, 2892, 0, 0 }; // 180-1
    map[4058][1] = { 1042, 3016, 0, 0 }; // 180-2
    map[4062][1] = { 1042, 3020, 0, 0 }; // 180-3
    map[4010][1] = { 2082, 1928, 0, 0 }; // 120-0
    map[4014][1] = { 2082, 1932, 0, 0 }; // 120-1
    map[4074][1] = { 2082, 1992, 0, 0 }; // 120-2
    map[4078][1] = { 2082, 1996, 0, 0 }; // 120-3
    //--------------------------------------------------------------------
    // Case 7 with # Voxel-configurations = 2:
    map[4095][0] = { 273, 2082, 644, 1096 }; // 105
    map[4095][1] = { 545, 1042, 324, 2184 }; // 150

    return map;
  }
  static std::array<EdgeCaseType, 4> GetManifoldSubEdgeCases(
    EdgeCaseType edgeCase, bool s0IsBackground)
  {
    static constexpr auto eToMSEmap = SurfaceNets::EdgeCaseToManifoldSubEdgeCasesMap();
    return eToMSEmap[edgeCase][s0IsBackground];
  }
  static uint8_t GetNumberOfManifoldSubEdgeCases(ManifoldPointCaseType manifoldPointCase)
  {
    static constexpr uint8_t pointsPerManifoldPointCase[8] = { 1, 2, 2, 2, 3, 2, 2, 4 };
    return pointsPerManifoldPointCase[manifoldPointCase];
  }

  // Obtain information indicating whether quad polygons are to be generated
  // from the triad specified.  A triad may produce up to three quad polygons
  // corresponding to the lower left corner of a voxel. One is an x-y quad; an
  // x-z quad, and a y-z quad.
  static bool GenerateXYQuad(TriadType triad)
  {
    return (triad & TriadClassification::ZIntersection) > 0;
  }
  static bool GenerateXZQuad(TriadType triad)
  {
    return (triad & TriadClassification::YIntersection) > 0;
  }
  static bool GenerateYZQuad(TriadType triad)
  {
    return (triad & TriadClassification::XIntersection) > 0;
  }
  static bool ProducesQuad(TriadType triad)
  {
    static constexpr TriadType triadMask = TriadClassification::XIntersection |
      TriadClassification::YIntersection | TriadClassification::ZIntersection;
    return (triad & triadMask) > 0;
  }
  static uint8_t GetNumberOfQuads(TriadType triad)
  {
    uint8_t numQuads = SurfaceNets::GenerateXYQuad(triad);
    numQuads += SurfaceNets::GenerateXZQuad(triad);
    numQuads += SurfaceNets::GenerateYZQuad(triad);
    return numQuads;
  }

  // This smoothing stencil table is indexed by the voxel face case.  For each
  // voxel cell, up to six stencil edges may be generated corresponding to
  // connections to each of the cell's six face neighbors. The table consists
  // of: 1) the number of edge connections, and 2) 0/1 values indicating
  // which of the six edge are to be generated. The table of stencil cases was
  // generated programmatically (see GenerateStencils).
  static const unsigned char StencilFaceCases[64][7];

  static unsigned char GetNumberOfStencilFaceEdges(FaceCaseType faceCase)
  {
    return SurfaceNets::StencilFaceCases[faceCase][0];
  }
  static const unsigned char* GetStencilFaceEdges(FaceCaseType faceCase)
  {
    return SurfaceNets::StencilFaceCases[faceCase];
  }
  void GenerateFaceStencils(unsigned char stencils[][7]);

  // This smoothing stencil table is indexed by the voxel *edge* case. It
  // indexes into the face-case-based smoothing stenciles. This table is
  // constructed programmatically.
  unsigned char GetNumberOfStencilEdges(EdgeCaseType edgeCase)
  {
    return SurfaceNets::StencilFaceCases[this->StencilTable[edgeCase]][0];
  }
  unsigned char GetNumberOfStencilEdges(
    EdgeCaseType edgeCase, ManifoldPointCaseType manifoldPointCase)
  {
    const uint8_t numManifoldSubEdgeCases =
      SurfaceNets::GetNumberOfManifoldSubEdgeCases(manifoldPointCase);
    auto manifoldEdgeCases = SurfaceNets::GetManifoldSubEdgeCases(
      edgeCase, false /*mirror cases would generate the same number of faces*/);
    // Start with creating an anchor stencil for non-manifold points, if needed.
    unsigned char totalEdges = numManifoldSubEdgeCases != 1;
    for (uint8_t j = 0; j < numManifoldSubEdgeCases; ++j)
    {
      totalEdges += this->GetNumberOfStencilEdges(manifoldEdgeCases[j]);
    }
    return totalEdges;
  }
  const unsigned char* GetStencilEdges(EdgeCaseType edgeCase)
  {
    return SurfaceNets::StencilFaceCases[this->StencilTable[edgeCase]];
  }
  void GenerateEdgeStencils(int optLevel = 0);

  // Return whether a triad, and its associated voxel cell, requires the
  // generation of a point.
  static bool ProducesPoint(TriadType triad)
  {
    return (triad & TriadClassification::ProducePoint) > 0;
  }
  static ManifoldPointCaseType ExtractManifoldPointCase(TriadType triad) { return triad >> 5; }
  static uint8_t ExtractNumberOfPoints(TriadType triad)
  {
    return SurfaceNets::GetNumberOfPoints(SurfaceNets::ExtractManifoldPointCase(triad));
  }
  static uint8_t ExtractNumberOfProducedPoints(TriadType triad)
  {
    return SurfaceNets::ProducesPoint(triad) * SurfaceNets::ExtractNumberOfPoints(triad);
  }

  // Input and output data.
  T* Scalars;                // input image scalars
  float* NewPts;             // output points
  vtkCellArray* NewQuads;    // output quad polygons
  T* NewScalars;             // output 2-component cell scalars if requested
  vtkIntArray* EdgeCases;    // output edge case array
  vtkCellArray* NewStencils; // output smoothing stencils

  // Internal variable to handle label processing.
  vtkIdType NumLabels;
  const double* LabelValues;
  T BackgroundLabel; // the label of any outside region

  // Internal variables used by the various algorithm methods. Interfaces VTK
  // image data in an efficient form more convenient to the algorithm.
  vtkIdType Dims[3];
  int Min[3];
  int Max[3];
  int Inc[3];

  // Algorithm-derived data for bookkeeping data locations when parallel computing.
  std::vector<TriadType> Triads;
  vtkIdType TriadDims[3];
  vtkIdType TriadSliceOffset;
  std::vector<EdgeMetaDataType> EdgeMetaData;

  // The stencil table used to obtain smoothing stencils from the voxel *edge
  // case*. This table indexes into the StencilFaceCases[64][7] using the voxel
  // edge case - this saves a few cycles (i.e., GetFaceCase(edgeCase) is not
  // called in inner loops). Also, it adds some flexibility to use different
  // smoothing stencils (e.g., optimized to better smooth edges).
  unsigned int StencilTable[4096];

  // Instantiate key data members.
  SurfaceNets()
    : Scalars(nullptr)
    , NewPts(nullptr)
    , NewQuads(nullptr)
    , NewScalars(nullptr)
    , NewStencils(nullptr)
    , NumLabels(0)
    , LabelValues(nullptr)
    , BackgroundLabel(0)
    , Dims{ 0, 0, 0 }
    , Min{ 0, 0, 0 }
    , Max{ 0, 0, 0 }
    , Inc{ 0, 0, 0 }
    , TriadDims{ 0, 0, 0 }
    , TriadSliceOffset(0)
  {
    this->GenerateEdgeStencils(1);
  }

  // Classify the triad y-edges. Use the triad cases at both ends of the y-edge
  // first; if necessary, access the voxel values. The indices i and row are
  // expressed in the triad coordinates.
  TriadClassification ClassifyYEdge(
    T* inPtr, vtkIdType i, TriadType triad0, vtkIdType row, TriadType triad1)
  {
    // If on padded boundary, edge is never intersected.
    if (row >= this->Dims[Y])
    {
      return TriadClassification::Outside;
    }

    const TriadType inout0 = triad0 & TriadClassification::Inside;
    const TriadType inout1 = triad1 & TriadClassification::Inside;
    if (inout0 == inout1)
    {
      if (inout0 == TriadClassification::Outside) // both triad origins are outside
      {
        return TriadClassification::Outside;
      }
      else // both triad origins are inside, need to check regions
      {
        const vtkIdType idx = i - 1; // shift into volume (i.e, no padding)
        const T& s0 = inPtr[idx];
        const T& s1 = inPtr[idx + this->Inc[Y]];
        return s0 == s1 ? TriadClassification::Outside : TriadClassification::YIntersection;
      }
    }
    else // one triad origin point is inside, one outside, so y-edge-intersection
    {
      return TriadClassification::YIntersection;
    }
  } // ClassifyYEdge

  // Classify the triad z-edges. Use the triad cases at both ends of the z-edge
  // first; if necessary, access the voxel values. The indices i and slice are
  // expressed in the triad coordinates.
  TriadClassification ClassifyZEdge(
    T* inPtr, vtkIdType i, TriadType triad0, vtkIdType slice, TriadType triad1)
  {
    // If on padded boundary, edge is never intersected.
    if (slice >= this->Dims[Z])
    {
      return TriadClassification::Outside;
    }

    const TriadType inout0 = triad0 & TriadClassification::Inside;
    const TriadType inout1 = triad1 & TriadClassification::Inside;
    if (inout0 == inout1)
    {
      if (inout0 == TriadClassification::Outside) // both triad origins are outside
      {
        return TriadClassification::Outside;
      }
      else // both triad origins are inside, need to check regions
      {
        const vtkIdType idx = i - 1; // shift into volume (i.e., no padding)
        const T& s0 = inPtr[idx];
        const T& s1 = inPtr[idx + this->Inc[Z]];
        return s0 == s1 ? TriadClassification::Outside : TriadClassification::ZIntersection;
      }
    }
    else // one triad origin point is inside, one outside, so z-edge-intersection
    {
      return TriadClassification::ZIntersection;
    }
  } // ClassifyZEdge

  // Composite trimming information to determine which portion of the
  // volume x-edge (row,slice) to process. In particular, gather the 2x2
  // trim edge metadata that forms a row of voxel cells.
  EdgeMetaDataType* Get2x2EdgeTrim(vtkIdType row, vtkIdType slice, vtkIdType& xMin, vtkIdType& xMax)
  {
    // Gather the metadata for the four (2x2) edge rows that form a column of voxel cells.
    std::array<EdgeMetaDataType*, 4> eMDPtrs;
    eMDPtrs[0] = this->EdgeMetaData.data() + (slice * this->TriadDims[Y] + row); // current edge row
    eMDPtrs[1] = eMDPtrs[0] + 1;                                                 // to the right
    eMDPtrs[2] = eMDPtrs[0] + this->TriadDims[Y];                                // above
    eMDPtrs[3] = eMDPtrs[2] + 1; // above and to the right

    // Determine the trim over the 2x2 bundle of metadata.
    xMin = this->TriadDims[X];
    xMax = 0;
    for (auto& eMDPtr : eMDPtrs)
    {
      xMin = std::min(xMin, eMDPtr->XMin);
      xMax = std::max(xMax, eMDPtr->XMax);
    }
    return eMDPtrs[0];
  } // Get2x2EdgeTrim

  // Composite the trimming information to determine which portion of the
  // volume x-edge (row,slice) to process. Since processing occurs across 3x3
  // bundles of edges, we need to composite the metadata from these nine
  // edges to determine trimming. Also get the 3x3 triads and 3x3 bundle of
  // edge metadata. This function always return not nullptr ePtrs, and tPtrs for
  // the 4,5,7,8 indices. The index 0 is not nullptr if row != 0 && slice != 0.
  // The index 1 is not nullptr if slice != 0. The index 2 is not nullptr if
  // row != 0 && slice != 0. So there are basically 4 cases.
  // if return value is 0: row == 0 && slice == 0
  // if return value is 1: row != 0 && slice == 0
  // if return value is 2: row == 0 && slice != 0
  // if return value is 3: row != 0 && slice != 0
  TrimmedEdgesCaseType Get3x3EdgeTrim(vtkIdType row, vtkIdType slice, vtkIdType& xMin,
    vtkIdType& xMax, std::array<EdgeMetaDataType*, 9>& eMDPtrs,
    std::array<TriadType*, 9>& triadPtrs)
  {
    // Grab the metadata for the 3x3 bundle of rows. Watch out for
    // bundles near the (-x,-y,-z) boundaries. (The (+x,+y,+z) boundaries
    // are always okay due to the nature of the padding, and iteration
    // over rows and slices).
    const vtkIdType& sliceOffset = this->TriadSliceOffset;
    TrimmedEdgesCaseType trimmedEdgesCase = (row != 0) + ((slice != 0) << 1);

    // Initialize the triads and edge metadata. This simplifies the code.
    std::fill_n(eMDPtrs.begin(), 9, nullptr);
    std::fill_n(triadPtrs.begin(), 9, nullptr);

    // These portions of the bundle are always valid, with no boundary issues.
    eMDPtrs[4] = this->EdgeMetaData.data() + (slice * this->TriadDims[Y] + row); // current edge row
    triadPtrs[4] = this->Triads.data() + row * this->TriadDims[X] + slice * sliceOffset;

    eMDPtrs[5] = eMDPtrs[4] + 1; // to the right of the current edge
    triadPtrs[5] = triadPtrs[4] + this->TriadDims[X];

    eMDPtrs[7] = eMDPtrs[4] + this->TriadDims[Y]; // above the current edge
    triadPtrs[7] = triadPtrs[4] + sliceOffset;

    eMDPtrs[8] = eMDPtrs[7] + 1; // above and to the right of the current edge
    triadPtrs[8] = triadPtrs[7] + this->TriadDims[X];

    // May be near the -x,-y,-z boundaries.
    // If at origin of y-z plane.
    if (row != 0 && slice != 0)
    {
      eMDPtrs[0] = eMDPtrs[4] - 1 - this->TriadDims[Y];
      triadPtrs[0] = triadPtrs[4] - this->TriadDims[X] - sliceOffset;
    }

    if (slice != 0) // if not on -z boundary
    {
      eMDPtrs[1] = eMDPtrs[4] - this->TriadDims[Y];
      triadPtrs[1] = triadPtrs[4] - sliceOffset;

      eMDPtrs[2] = eMDPtrs[4] + 1 - this->TriadDims[Y];
      triadPtrs[2] = triadPtrs[4] + this->TriadDims[X] - sliceOffset;
    }

    if (row != 0) // if not on -y boundary
    {
      eMDPtrs[3] = eMDPtrs[4] - 1;
      triadPtrs[3] = triadPtrs[4] - this->TriadDims[X];

      eMDPtrs[6] = eMDPtrs[4] - 1 + this->TriadDims[Y];
      triadPtrs[6] = triadPtrs[4] - this->TriadDims[X] + sliceOffset;
    }

    // Determine the trim over 3x3 bundle of metadata. This relies
    // on the earlier initialization of eMD.
    xMin = this->TriadDims[X];
    xMax = 0;
    for (const auto& eMDPtr : eMDPtrs)
    {
      if (eMDPtr != nullptr)
      {
        xMin = std::min(xMin, eMDPtr->XMin);
        xMax = std::max(xMax, eMDPtr->XMax);
      }
    }
    return trimmedEdgesCase;
  } // Get3x3EdgeTrim

  // The following two methods are used to help generate output points,
  // polygons, stencils, and scalar data. They manage the numbering of points
  // for each row of voxel cells. This avoids having to use a locator to merge
  // coincident points.  The x-row iterator works across 3x3 bundles of
  // volume x-edges, with the current edge being processed in the center of
  // the bundle. The edge bundle metadata is passed in to initialize the
  // point ids. Note that while a 3x3 bundle is advanced, only six of the nine
  // values actually are used. (Empirical performance experiments show that
  // trying to optimize to six values actually slows execution slightly,
  // probably a compiler optimization hit.)
  void InitRowIterator(
    const std::array<EdgeMetaDataType*, 9>& eMDPtrs, std::array<vtkIdType, 9>& pointIds)
  {
    for (int idx = 0; idx < 9; ++idx)
    {
      const auto eMDPtr = eMDPtrs[idx];
      pointIds[idx] = (eMDPtr != nullptr ? eMDPtr->NumPoints : -1);
    }
  }

  // Increment the point ids which are used to generate points, quads, and
  // stencils. The point ids are incremented if the current voxel, or the voxels
  // surrounding it, have points generated inside of them.  Note that the
  // point ids refer to the nine edges in the 3x3 edge bundle centered around
  // the current edge being processed.
  void AdvanceRowIterator(vtkIdType i, std::array<TriadType*, 9>& triadPtrs,
    std::array<vtkIdType, 9>& pointIds, const TrimmedEdgesCaseType& trimmedEdgesCase)
  {
    pointIds[4] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[4][i]);
    pointIds[5] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[5][i]);
    pointIds[7] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[7][i]);
    pointIds[8] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[8][i]);
    switch (trimmedEdgesCase)
    {
      case 1: // if not on -y boundary
      {
        // do the checks only for 3 and 6 ids
        pointIds[3] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[3][i]);
        pointIds[6] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[6][i]);
        break;
      }
      case 2: // if not on -z boundary
      {
        // do the checks only for 1 and 2 ids
        pointIds[1] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[1][i]);
        pointIds[2] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[2][i]);
        break;
      }
      case 3: // if not on -y boundary and not on -z boundary
      {
        // do the checks for 0, 1, 2, 3, 6 ids
        pointIds[0] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[0][i]);
        pointIds[1] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[1][i]);
        pointIds[2] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[2][i]);
        pointIds[3] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[3][i]);
        pointIds[6] += SurfaceNets::ExtractNumberOfProducedPoints(triadPtrs[6][i]);
        break;
      }
      case 0:
      default:
        break;
    }
  }

  // Given an i,j,k triad index, create a new point in the center of the
  // triad. It is possible for some points to be generated outside the
  // actual image (i.e., in the padded boundary triads).  The point is
  // generated in image space, later it will be transformed into world space
  // via vtkImageTransform. (Recall that the volume is padded out in the
  // x-y-z directions.)
  void GeneratePoint(vtkIdType ptId, vtkIdType i, vtkIdType j, vtkIdType k)
  {
    float* p = this->NewPts + 3 * ptId;
    p[X] = this->Min[X] + static_cast<float>(i) - 0.5;
    p[Y] = this->Min[Y] + static_cast<float>(j) - 0.5;
    p[Z] = this->Min[Z] + static_cast<float>(k) - 0.5;
  }

  // Produce the output polygons (quads) for this triad. Note that at most
  // three quads (the "lower left" quads) corresponding to edge numbers (0,
  // 4, 8) can be produced (i.e., for the edges of the voxel triad). Scalar
  // data indicating the regions/labels on either side of the quad are also
  // written.
  struct GenerateQuadsImpl
  {
    template <typename CellStateT>
    void operator()(CellStateT& state, vtkIdType i, vtkIdType row, vtkIdType slice,
      SurfaceNets* snet, EdgeCaseType edgeCase, const std::array<TriadType*, 9>& triadPtrs,
      std::array<vtkIdType, 9>& pointIds, vtkIdType& quadId)
    {
      using ValueType = typename CellStateT::ValueType;

      auto offsetIter = state.GetOffsets()->GetPointer(quadId);
      auto connIter = state.GetConnectivity()->GetPointer(quadId * 4);

      // Prepare to write scalar data. s0 is the triad origin.
      const T backgroundLabel = snet->BackgroundLabel;
      const T s0Origin = snet->GetVoxelForTriad(i, row, slice);
      const bool s0IsBackground = s0Origin == backgroundLabel;
      const TriadType& triad = triadPtrs[4][i];

      const uint8_t numPoints4 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[4][i]);
      if (SurfaceNets::GenerateXYQuad(triad))
      {
        const uint8_t numPoints4_1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[4][i - 1]);
        const uint8_t numPoints3_1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[3][i - 1]);
        const uint8_t numPoints3 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[3][i]);
        /*
        // (i, row, slice)
        const vtkIdType c0 = numPoints4 == 1
          ? pointIds[4]
          : pointIds[4] + SurfaceNets::GetNonManiFoldPointIndex<8>(edgeCase, s0IsBackground);
        // (i - 1, row, slice)
        vtkIdType c1 = numPoints4_1 == 1 ? pointIds[4] - 1
                                         : pointIds[4] - numPoints4_1 +
            SurfaceNets::GetNonManiFoldPointIndex<9>(snet->GetEdgeCase(triadPtrs[4] + i - 1),
              snet->GetVoxelForTriad(i - 1, row, slice) == backgroundLabel);
        // (i - 1, row - 1, slice);
        const vtkIdType c2 = numPoints3_1 == 1 ? pointIds[3] - 1
                                               : pointIds[3] - numPoints3_1 +
            SurfaceNets::GetNonManiFoldPointIndex<11>(snet->GetEdgeCase(triadPtrs[3] + i - 1),
              snet->GetVoxelForTriad(i - 1, row - 1, slice) == backgroundLabel);
        // (i, row - 1, slice)
        vtkIdType c3 = numPoints3 == 1 ? pointIds[3]
                                       : pointIds[3] +
            SurfaceNets::GetNonManiFoldPointIndex<10>(snet->GetEdgeCase(triadPtrs[3] + i),
              snet->GetVoxelForTriad(i, row - 1, slice) == backgroundLabel);
        //*/
        // (i, row, slice)
        int8_t c0Index = SurfaceNets::GetNonManiFoldPointIndex<8>(edgeCase, s0IsBackground);
        const vtkIdType c0 = numPoints4 == 1 ? pointIds[4] : pointIds[4] + c0Index;
        // (i - 1, row, slice)
        int8_t c1Index =
          SurfaceNets::GetNonManiFoldPointIndex<9>(snet->GetEdgeCase(triadPtrs[4] + i - 1),
            snet->GetVoxelForTriad(i - 1, row, slice) == backgroundLabel);
        vtkIdType c1 = numPoints4_1 == 1 ? pointIds[4] - 1 : pointIds[4] - numPoints4_1 + c1Index;
        // (i - 1, row - 1, slice)
        int8_t c2Index =
          SurfaceNets::GetNonManiFoldPointIndex<11>(snet->GetEdgeCase(triadPtrs[3] + i - 1),
            snet->GetVoxelForTriad(i - 1, row - 1, slice) == backgroundLabel);
        const vtkIdType c2 =
          numPoints3_1 == 1 ? pointIds[3] - 1 : pointIds[3] - numPoints3_1 + c2Index;
        // (i, row - 1, slice)
        int8_t c3Index =
          SurfaceNets::GetNonManiFoldPointIndex<10>(snet->GetEdgeCase(triadPtrs[3] + i),
            snet->GetVoxelForTriad(i, row - 1, slice) == backgroundLabel);
        vtkIdType c3 = numPoints3 == 1 ? pointIds[3] : pointIds[3] + c3Index;
        if (c0Index == -1)
        {
          vtkGenericWarningMacro("0) Bad non-manifold c0Index index");
        }
        if (c1Index == -1)
        {
          vtkGenericWarningMacro("0) Bad non-manifold c1Index index");
        }
        if (c2Index == -1)
        {
          vtkGenericWarningMacro("0) Bad non-manifold c2Index index");
        }
        if (c3Index == -1)
        {
          vtkGenericWarningMacro("0) Bad non-manifold c3Index index");
        }

        T s0 = s0Origin;
        T s1 = snet->GetVoxelForTriad(i, row, slice + 1);
        if (s0IsBackground || (s1 != backgroundLabel && s0 > s1))
        {
          std::swap(s0, s1);
          std::swap(c1, c3);
        }

        *offsetIter++ = static_cast<ValueType>(4 * quadId);
        *connIter++ = c0;
        *connIter++ = c1;
        *connIter++ = c2;
        *connIter++ = c3;

        snet->WriteScalarTuple(s0, s1, quadId++);
      }

      if (SurfaceNets::GenerateXZQuad(triad))
      {
        const uint8_t numPoints1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[1][i]);
        const uint8_t numPoints1_1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[1][i - 1]);
        const uint8_t numPoints4_1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[4][i - 1]);
        /*
        // (i, row, slice)
        const vtkIdType& c0 = numPoints4 == 1
          ? pointIds[4]
          : pointIds[4] + SurfaceNets::GetNonManiFoldPointIndex<4>(edgeCase, s0IsBackground);
        // (i, row, slice - 1)
        vtkIdType c1 = numPoints1 == 1 ? pointIds[1]
                                       : pointIds[1] +
            SurfaceNets::GetNonManiFoldPointIndex<6>(snet->GetEdgeCase(triadPtrs[1] + i),
              snet->GetVoxelForTriad(i, row, slice - 1) == backgroundLabel);
        // (i - 1, row, slice - 1)
        const vtkIdType c2 = numPoints1_1 == 1 ? pointIds[1] - 1
                                               : pointIds[1] - numPoints1_1 +
            SurfaceNets::GetNonManiFoldPointIndex<7>(snet->GetEdgeCase(triadPtrs[1] + i - 1),
              snet->GetVoxelForTriad(i - 1, row, slice - 1) == backgroundLabel);
        // (i - 1, row, slice)
        vtkIdType c3 = numPoints4_1 == 1 ? pointIds[4] - 1
                                         : pointIds[4] - numPoints4_1 +
            SurfaceNets::GetNonManiFoldPointIndex<5>(snet->GetEdgeCase(triadPtrs[4] + i - 1),
              snet->GetVoxelForTriad(i - 1, row, slice) == backgroundLabel);
        //*/
        // (i, row, slice)
        int8_t c0Index = SurfaceNets::GetNonManiFoldPointIndex<4>(edgeCase, s0IsBackground);
        const vtkIdType& c0 = numPoints4 == 1 ? pointIds[4] : pointIds[4] + c0Index;
        // (i, row, slice - 1)
        int8_t c1Index =
          SurfaceNets::GetNonManiFoldPointIndex<6>(snet->GetEdgeCase(triadPtrs[1] + i),
            snet->GetVoxelForTriad(i, row, slice - 1) == backgroundLabel);
        vtkIdType c1 = numPoints1 == 1 ? pointIds[1] : pointIds[1] + c1Index;
        // (i - 1, row, slice - 1)
        int8_t c2Index =
          SurfaceNets::GetNonManiFoldPointIndex<7>(snet->GetEdgeCase(triadPtrs[1] + i - 1),
            snet->GetVoxelForTriad(i - 1, row, slice - 1) == backgroundLabel);
        const vtkIdType c2 =
          numPoints1_1 == 1 ? pointIds[1] - 1 : pointIds[1] - numPoints1_1 + c2Index;
        // (i - 1, row, slice)
        int8_t c3Index =
          SurfaceNets::GetNonManiFoldPointIndex<5>(snet->GetEdgeCase(triadPtrs[4] + i - 1),
            snet->GetVoxelForTriad(i - 1, row, slice) == backgroundLabel);
        vtkIdType c3 = numPoints4_1 == 1 ? pointIds[4] - 1 : pointIds[4] - numPoints4_1 + c3Index;
        if (c0Index == -1)
        {
          vtkGenericWarningMacro("1) Bad non-manifold c0Index index");
        }
        if (c1Index == -1)
        {
          vtkGenericWarningMacro("1) Bad non-manifold c1Index index");
        }
        if (c2Index == -1)
        {
          vtkGenericWarningMacro("1) Bad non-manifold c2Index index");
        }
        if (c3Index == -1)
        {
          vtkGenericWarningMacro("1) Bad non-manifold c3Index index");
        }

        T s0 = s0Origin;
        T s1 = snet->GetVoxelForTriad(i, row + 1, slice);
        if (s0IsBackground || (s1 != backgroundLabel && s0 > s1))
        {
          std::swap(s0, s1);
          std::swap(c1, c3);
        }

        *offsetIter++ = static_cast<ValueType>(4 * quadId);
        *connIter++ = c0;
        *connIter++ = c1;
        *connIter++ = c2;
        *connIter++ = c3;

        snet->WriteScalarTuple(s0, s1, quadId++);
      }

      if (SurfaceNets::GenerateYZQuad(triad))
      {
        const uint8_t numPoints3 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[3][i]);
        const uint8_t numPoints0 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[0][i]);
        const uint8_t numPoints1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[1][i]);
        /*
        // (i, row, slice)
        const vtkIdType c0 = numPoints4 == 1
          ? pointIds[4]
          : pointIds[4] + SurfaceNets::GetNonManiFoldPointIndex<0>(edgeCase, s0IsBackground);
        // (i, row - 1, slice)
        vtkIdType c1 = numPoints3 == 1 ? pointIds[3]
                                       : pointIds[3] +
            SurfaceNets::GetNonManiFoldPointIndex<1>(snet->GetEdgeCase(triadPtrs[3] + i),
              snet->GetVoxelForTriad(i, row - 1, slice) == backgroundLabel);
        // (i, row - 1, slice - 1)
        const vtkIdType c2 = numPoints0 == 1 ? pointIds[0]
                                             : pointIds[0] +
            SurfaceNets::GetNonManiFoldPointIndex<3>(snet->GetEdgeCase(triadPtrs[0] + i),
              snet->GetVoxelForTriad(i, row - 1, slice - 1) == backgroundLabel);
        // (i, row, slice - 1)
        vtkIdType c3 = numPoints1 == 1 ? pointIds[1]
                                       : pointIds[1] +
            SurfaceNets::GetNonManiFoldPointIndex<2>(snet->GetEdgeCase(triadPtrs[1] + i),
              snet->GetVoxelForTriad(i, row, slice - 1) == backgroundLabel);
        //*/
        // (i, row, slice)
        int8_t c0Index = SurfaceNets::GetNonManiFoldPointIndex<0>(edgeCase, s0IsBackground);
        const vtkIdType c0 = numPoints4 == 1 ? pointIds[4] : pointIds[4] + c0Index;
        // (i, row - 1, slice)
        int8_t c1Index =
          SurfaceNets::GetNonManiFoldPointIndex<1>(snet->GetEdgeCase(triadPtrs[3] + i),
            snet->GetVoxelForTriad(i, row - 1, slice) == backgroundLabel);
        vtkIdType c1 = numPoints3 == 1 ? pointIds[3] : pointIds[3] + c1Index;
        // (i, row - 1, slice - 1)
        int8_t c2Index =
          SurfaceNets::GetNonManiFoldPointIndex<3>(snet->GetEdgeCase(triadPtrs[0] + i),
            snet->GetVoxelForTriad(i, row - 1, slice - 1) == backgroundLabel);
        const vtkIdType c2 = numPoints0 == 1 ? pointIds[0] : pointIds[0] + c2Index;
        // (i, row, slice - 1)
        int8_t c3Index =
          SurfaceNets::GetNonManiFoldPointIndex<2>(snet->GetEdgeCase(triadPtrs[1] + i),
            snet->GetVoxelForTriad(i, row, slice - 1) == backgroundLabel);
        vtkIdType c3 = numPoints1 == 1 ? pointIds[1] : pointIds[1] + c3Index;
        if (c0Index == -1)
        {
          vtkGenericWarningMacro("2) Bad non-manifold c0Index index");
        }
        if (c1Index == -1)
        {
          vtkGenericWarningMacro("2) Bad non-manifold c1Index index");
        }
        if (c2Index == -1)
        {
          vtkGenericWarningMacro("2) Bad non-manifold c2Index index");
        }
        if (c3Index == -1)
        {
          vtkGenericWarningMacro("2) Bad non-manifold c3Index index");
        }

        T s0 = s0Origin;
        T s1 = snet->GetVoxelForTriad(i + 1, row, slice);
        if (s0IsBackground || (s1 != backgroundLabel && s0 > s1))
        {
          std::swap(s0, s1);
          std::swap(c1, c3);
        }

        *offsetIter = static_cast<ValueType>(4 * quadId);
        *connIter++ = c0;
        *connIter++ = c1;
        *connIter++ = c2;
        *connIter = c3;

        snet->WriteScalarTuple(s0, s1, quadId++);
      }

    } // operator()
  }; // GenerateQuadsImpl

  // Finalize the quads array: after all the quads are inserted,
  // the last offset has to be added to complete the offsets array.
  struct FinalizeQuadsOffsetsImpl
  {
    template <typename CellStateT>
    void operator()(CellStateT& state, vtkIdType numQuads)
    {
      using ValueType = typename CellStateT::ValueType;
      auto offsets = state.GetOffsets()->GetPointer(0);
      offsets[numQuads] = static_cast<ValueType>(4 * numQuads);
    }
  };

  // Produce the smoothing stencils for this voxel cell.
  struct GenerateStencilImpl
  {
    template <typename CellStateT>
    void operator()(CellStateT& state, vtkIdType i, vtkIdType row, vtkIdType slice,
      SurfaceNets* snet, EdgeCaseType edgeCase, const std::array<TriadType*, 9>& triadPtrs,
      std::array<vtkIdType, 9>& pointIds, vtkIdType& sOffset)
    {
      // The point on which the stencil operates
      const vtkIdType& pointId = pointIds[4];
      const TriadType& triad = triadPtrs[4][i];

      auto offsetIter = state.GetOffsets()->GetPointer(pointId);
      auto connIter = state.GetConnectivity()->GetPointer(sOffset);

      // Create the stencil. Note that for stencils with just one connection
      // (e.g., on the boundary of the image), the stencil point is "locked"
      // in place to prevent any motion to avoid shrinkage etc.
      const ManifoldPointCaseType manifoldPointCase = SurfaceNets::GetManifoldPointCase(edgeCase);
      const bool isStencilLocked = snet->GetNumberOfStencilEdges(edgeCase, manifoldPointCase) == 1;
      if (isStencilLocked)
      {
        *offsetIter = sOffset++;
        *connIter = pointId;
        return;
      }

      const T backgroundLabel = snet->BackgroundLabel;
      const T s0Origin = snet->GetVoxelForTriad(i, row, slice);
      const bool s0IsBackground = s0Origin == backgroundLabel;

      const uint8_t numManifoldSubEdgeCases =
        SurfaceNets::GetNumberOfManifoldSubEdgeCases(manifoldPointCase);
      auto manifoldEdgeCases = SurfaceNets::GetManifoldSubEdgeCases(edgeCase, s0IsBackground);
      for (int j = 0; j < numManifoldSubEdgeCases; ++j, ++offsetIter)
      {
        const auto& subEdgeCase = manifoldEdgeCases[j];
        const unsigned char numEdges = snet->GetNumberOfStencilEdges(subEdgeCase);
        *offsetIter = sOffset;
        sOffset += numEdges;
        // Create up to six stencil edges connecting the voxel edge face neighbors.
        const unsigned char* stencilEdges = snet->GetStencilEdges(subEdgeCase);

        // -x face
        if (stencilEdges[1])
        {
          // Anchor stencil is always the last point id regardless of the numPoints in the triad.
          *connIter++ = pointIds[4] - 1;
        }
        // +x face
        if (stencilEdges[2])
        {
          const uint8_t numPoints4__1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[4][i + 1]);
          *connIter++ = numPoints4__1 == 1 ? pointIds[4] + 1 : pointIds[4] + numPoints4__1 - 1;
        }
        // -y face
        if (stencilEdges[3])
        {
          const uint8_t numPoints3 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[3][i]);
          *connIter++ = numPoints3 == 1 ? pointIds[3] : pointIds[3] + numPoints3 - 1;
        }
        // +y face
        if (stencilEdges[4])
        {
          const uint8_t numPoints5 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[5][i]);
          *connIter++ = numPoints5 == 1 ? pointIds[5] : pointIds[5] + numPoints5 - 1;
        }
        // -z face
        if (stencilEdges[5])
        {
          const uint8_t numPoints1 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[1][i]);
          *connIter++ = numPoints1 == 1 ? pointIds[1] : pointIds[1] + numPoints1 - 1;
        }
        // +z face
        if (stencilEdges[6])
        {
          const uint8_t numPoints7 = SurfaceNets::ExtractNumberOfPoints(triadPtrs[7][i]);
          *connIter++ = numPoints7 == 1 ? pointIds[7] : pointIds[7] + numPoints7 - 1;
        }
      }
      if (numManifoldSubEdgeCases > 1)
      {
        // Create an anchor stencil edge to the point itself to "lock" it and prevent shrinkage.
        const uint8_t numPoints4 = SurfaceNets::ExtractNumberOfPoints(triad);
        *offsetIter = sOffset++;
        *connIter++ = pointId + numPoints4 - 1;
      }
    } // operator()
  }; // GenerateStencilImpl

  // Finalize the stencils (cell) array: after all the stencils are inserted,
  // the last offset has to be added to complete the internal offsets array.
  struct FinalizeStencilsOffsetsImpl
  {
    template <typename CellStateT>
    void operator()(CellStateT& state, vtkIdType numPts, vtkIdType numStencilEdges)
    {
      using ValueType = typename CellStateT::ValueType;
      auto offsets = state.GetOffsets()->GetPointer(0);
      offsets[numPts] = static_cast<ValueType>(numStencilEdges);
    }
  };

  // Given a triad i,j,k return the voxel value. Note that the
  // triad i,j,k is shifted by 1 due to the padding of the image
  // with boundary triads.
  T GetVoxelForTriad(vtkIdType i, vtkIdType row, vtkIdType slice)
  {
    return this
      ->Scalars[(slice - 1) * this->Inc[Z] + (row - 1) * this->Inc[Y] + (i - 1) * this->Inc[X]];
  }

  // Helper function writes the scalar 2-tuple.
  void WriteScalarTuple(T s0, T s1, vtkIdType quadId)
  {
    T* scalars = this->NewScalars + 2 * quadId;
    scalars[0] = s0;
    scalars[1] = s1;
  } // WriteScalarTuple

  // The following are methods supporting the four passes of the
  // surface nets extraction.

  // The first pass is used to classify the x-edges of the triads.
  // Threading integration via SMPTools; this method processes a
  // single x-edge.
  void ClassifyXEdges(
    T* inPtr, vtkIdType row, vtkIdType slice, vtkLabelMapLookup<T>* lMap); // PASS 1

  // The second pass is used to classify the y- and z-edges of the triads.
  // This method processes an x-row of voxels.
  void ClassifyYZEdges(T* inPtr, vtkIdType row, vtkIdType slice); // PASS 2

  // The third pass is a prefix sum over the edge metadata to determine where
  // the algorithm should write its output, and then allocate output. This is
  // a serial method.
  void ProduceVoxelCases(vtkIdType group, int edgeNum, vtkIdType numRowPairs);
  template <typename ST>
  void ConfigureOutput(vtkPoints* newPts, vtkCellArray* newQuads, ST* newScalars,
    vtkCellArray* stencils, vtkIntArray* edgeCases); // PASS 3

  // The fourth pass produces the output geometry (i.e., points) and topology
  // (quads and smoothing stencils). It processes an x-row of voxels.
  void GenerateOutput(vtkIdType row, vtkIdType slice); // PASS 4
}; // SurfaceNets

// Initialize the smoothing stencil cases. There are 64 possible stencil face
// cases, for each case, the number of active stencil edges, and then 0/1
// flags indicating whether each of the six possible face connected stencil
// edges is enabled. Note that the voxel's faces are numbered as defined by a
// vtkVoxel cell (i.e., so that the ordering of stencil edges is
// -x,+x,-y,+y,-z,+z).
template <class T>
const unsigned char SurfaceNets<T>::StencilFaceCases[64][7] = {
  { 0, 0, 0, 0, 0, 0, 0 }, // case 0
  { 1, 1, 0, 0, 0, 0, 0 }, // case 1
  { 1, 0, 1, 0, 0, 0, 0 }, // case 2
  { 2, 1, 1, 0, 0, 0, 0 }, // case 3
  { 1, 0, 0, 1, 0, 0, 0 }, // case 4
  { 2, 1, 0, 1, 0, 0, 0 }, // case 5
  { 2, 0, 1, 1, 0, 0, 0 }, // case 6
  { 3, 1, 1, 1, 0, 0, 0 }, // case 7
  { 1, 0, 0, 0, 1, 0, 0 }, // case 8
  { 2, 1, 0, 0, 1, 0, 0 }, // case 9
  { 2, 0, 1, 0, 1, 0, 0 }, // case 10
  { 3, 1, 1, 0, 1, 0, 0 }, // case 11
  { 2, 0, 0, 1, 1, 0, 0 }, // case 12
  { 3, 1, 0, 1, 1, 0, 0 }, // case 13
  { 3, 0, 1, 1, 1, 0, 0 }, // case 14
  { 4, 1, 1, 1, 1, 0, 0 }, // case 15
  { 1, 0, 0, 0, 0, 1, 0 }, // case 16
  { 2, 1, 0, 0, 0, 1, 0 }, // case 17
  { 2, 0, 1, 0, 0, 1, 0 }, // case 18
  { 3, 1, 1, 0, 0, 1, 0 }, // case 19
  { 2, 0, 0, 1, 0, 1, 0 }, // case 20
  { 3, 1, 0, 1, 0, 1, 0 }, // case 21
  { 3, 0, 1, 1, 0, 1, 0 }, // case 22
  { 4, 1, 1, 1, 0, 1, 0 }, // case 23
  { 2, 0, 0, 0, 1, 1, 0 }, // case 24
  { 3, 1, 0, 0, 1, 1, 0 }, // case 25
  { 3, 0, 1, 0, 1, 1, 0 }, // case 26
  { 4, 1, 1, 0, 1, 1, 0 }, // case 27
  { 3, 0, 0, 1, 1, 1, 0 }, // case 28
  { 4, 1, 0, 1, 1, 1, 0 }, // case 29
  { 4, 0, 1, 1, 1, 1, 0 }, // case 30
  { 5, 1, 1, 1, 1, 1, 0 }, // case 31
  { 1, 0, 0, 0, 0, 0, 1 }, // case 32
  { 2, 1, 0, 0, 0, 0, 1 }, // case 33
  { 2, 0, 1, 0, 0, 0, 1 }, // case 34
  { 3, 1, 1, 0, 0, 0, 1 }, // case 35
  { 2, 0, 0, 1, 0, 0, 1 }, // case 36
  { 3, 1, 0, 1, 0, 0, 1 }, // case 37
  { 3, 0, 1, 1, 0, 0, 1 }, // case 38
  { 4, 1, 1, 1, 0, 0, 1 }, // case 39
  { 2, 0, 0, 0, 1, 0, 1 }, // case 40
  { 3, 1, 0, 0, 1, 0, 1 }, // case 41
  { 3, 0, 1, 0, 1, 0, 1 }, // case 42
  { 4, 1, 1, 0, 1, 0, 1 }, // case 43
  { 3, 0, 0, 1, 1, 0, 1 }, // case 44
  { 4, 1, 0, 1, 1, 0, 1 }, // case 45
  { 4, 0, 1, 1, 1, 0, 1 }, // case 46
  { 5, 1, 1, 1, 1, 0, 1 }, // case 47
  { 2, 0, 0, 0, 0, 1, 1 }, // case 48
  { 3, 1, 0, 0, 0, 1, 1 }, // case 49
  { 3, 0, 1, 0, 0, 1, 1 }, // case 50
  { 4, 1, 1, 0, 0, 1, 1 }, // case 51
  { 3, 0, 0, 1, 0, 1, 1 }, // case 52
  { 4, 1, 0, 1, 0, 1, 1 }, // case 53
  { 4, 0, 1, 1, 0, 1, 1 }, // case 54
  { 5, 1, 1, 1, 0, 1, 1 }, // case 55
  { 3, 0, 0, 0, 1, 1, 1 }, // case 56
  { 4, 1, 0, 0, 1, 1, 1 }, // case 57
  { 4, 0, 1, 0, 1, 1, 1 }, // case 58
  { 5, 1, 1, 0, 1, 1, 1 }, // case 59
  { 4, 0, 0, 1, 1, 1, 1 }, // case 60
  { 5, 1, 0, 1, 1, 1, 1 }, // case 61
  { 5, 0, 1, 1, 1, 1, 1 }, // case 62
  { 6, 1, 1, 1, 1, 1, 1 }, // case 63
};

// This internal function procedurally generates the face-case-based stencil
// cases StencilFaceCases[64][7]. For each of the 64 possible face cases, seven
// values define the associated smoothing stencil. For each case, the first
// number is the number of active edges in the stencil; the next six numbers
// are 0/1 values indicating whether the ith edge is active. The code is left
// here for instructional purposes (since the stencil cases are statically
// included in the code above).
template <class T>
void SurfaceNets<T>::GenerateFaceStencils(unsigned char stencils[][7])
{
  for (FaceCaseType faceCase = 0; faceCase < 64; ++faceCase)
  {
    stencils[faceCase][0] = 0;
    for (int faceNum = 1; faceNum <= 6; ++faceNum)
    {
      stencils[faceCase][faceNum] = (faceCase & (1 << (faceNum - 1))) > 0;
      stencils[faceCase][0] += stencils[faceCase][faceNum]; // count the faces/stencil edges
    }
  } // for all face cases
} // GenerateFaceStencils

// This method provides a lookup table that indexes from the voxel edge case number
// into the face-case-based stencil array. This avoids having to perform conversion
// of the edge case into the face case. It also enables optimization of the stencils.
template <class T>
void SurfaceNets<T>::GenerateEdgeStencils(int optLevel)
{
  // Create the basic stencils without optimization. Basically, convert from
  // the 2^12 edge cases to the 2^6 stencil face cases.
  static constexpr int numEdgeCases = 4096;
  for (auto edgeCase = 0; edgeCase < numEdgeCases; ++edgeCase)
  {
    this->StencilTable[edgeCase] = this->GetFaceCase(edgeCase);
  }

  if (optLevel <= 0)
  {
    return;
  }

  // If edge optimization is enabled, the mapping of edge to face stencils is
  // modified; i.e., certain edges are disabled to encourage surface edge
  // smoothing.

  // Loop over all edge cases, obtain the associated stencil face case, and
  // evaluate the topology of the voxel cell faces. If a voxel has any face with 3 or
  // more intersections, then a different smoothing stencil should be associated
  // with the edge case (i.e., the stencil enhanced surface edge smoothing).
  unsigned char faceCount[6]; // the number of edge intersections on each of the voxels' six faces.
  for (int edgeCase = 0; edgeCase < numEdgeCases; ++edgeCase)
  {
    unsigned char maxInts = this->CountFaceIntersections(edgeCase, faceCount);
    if (maxInts <= 2)
    {
      continue; // if no complex voxel faces, the stencil remains unchanged
    }

    // Recompute the face stencil lookup
    unsigned char faceStencilCase = 0;
    for (auto i = 0; i < 6; ++i)
    {
      if (faceCount[i] > 2) // JunctionFace, contributes to stencil
      {
        faceStencilCase |= (1 << i);
      }
    }
    this->StencilTable[edgeCase] = faceStencilCase; // reference new stencil
  }

} // GenerateEdgeStencils

// Implementations of the four passes of the surface nets boundary extraction
// process.

//------------------------------------------------------------------------------
// Support PASS 1: Process a single x-volume-row and associated triad's
// x-axis for each voxel on that row.  Determine trim interval [xL,xR) along
// the row. Note that only triads associated with a voxel are processed: the
// padded / partial triads are treated as special cases. A note about these
// trimmed edges: the idea is to limit the amount of work to be performed. In
// Pass1/ClassifyXEdges all voxels have to be visited, but we can begin
// culling out "outside" regions. Then progressively the trim edges ([xL,xR)
// / EdgeMetaData[3],EdgeMetaData[4]) are squeezed down so that when
// generating the output many fewer triads / voxel cells need to be
// processed.
template <typename T>
void SurfaceNets<T>::ClassifyXEdges(
  T* inPtr, vtkIdType row, vtkIdType slice, vtkLabelMapLookup<T>* lMap)
{
  T s0, s1 = (*inPtr); // s1 is the first voxel value in the current row
  bool isLV0, isLV1 = lMap->IsLabelValue(s1);
  const vtkIdType& numTriads = this->TriadDims[X];
  TriadType* rowTriadPtr =
    this->Triads.data() + row * this->TriadDims[X] + slice * this->TriadSliceOffset;
  EdgeMetaDataType& eMD = this->EdgeMetaData[slice * this->TriadDims[Y] + row];
  vtkIdType xMin = numTriads, xMax = 0;
  const vtkIdType numTriadsMinus1 = numTriads - 1, numTriadsMinus2 = numTriads - 2;

  // Run along the entire x-edge classifying the triad x axes. Be careful
  // with the padded triads: the 0th and (n-1) triads will not produce
  // intersections because they are in a padded voxel.  Note that the ith
  // triad corresponds to the (i-1) image voxel.
  for (vtkIdType i = 0; i < numTriadsMinus1; ++i)
  {
    // This handles the left-hand edge of the slice as well as setting up for the next triad.
    s0 = s1;
    isLV0 = isLV1;

    if (i == numTriadsMinus2)
    {
      // Edge of slice, voxel value s1 does not exist due to padding
      s1 = s0;
      isLV1 = isLV0;
    }
    else
    {
      // Processing triads which are associated with voxels.
      s1 = inPtr[i * this->Inc[X]];
      isLV1 = s0 == s1 ? isLV0 : lMap->IsLabelValue(s1);
    }

    // Is the current triad origin vertex a label value?
    TriadType triad = isLV0 ? TriadClassification::Inside : TriadClassification::Outside;

    // Is the current x-edge split (i.e., different labels on each end).
    // Also update edge trim.
    if ((isLV0 || isLV1) && s0 != s1)
    {
      triad |= TriadClassification::XIntersection;
      xMin = std::min(xMin, i);
      xMax = i + 1;
    }

    // If non-initialized (zero) state, update classification.
    if (triad > TriadClassification::Outside)
    {
      rowTriadPtr[i] = triad;
    } // if contour interacts with this triad
  } // for all triad-x-edges along this image x-edge

  // The beginning and ending of intersections [xMin, xMax) along the edge is used
  // for computational trimming.
  eMD.XMin = xMin;
  eMD.XMax = std::min(xMax, numTriads);
} // ClassifyXEdges

//------------------------------------------------------------------------------
// Support PASS 2: Classify the yz-axis portion of the triads along a single
// x-row of triads. Note that only actual rows and slices containing data
// (i.e., not padded voxel cells) are processed by this method.
template <typename T>
void SurfaceNets<T>::ClassifyYZEdges(T* inPtr, vtkIdType row, vtkIdType slice)
{
  // Classify y- and z- triad edges.
  // Triad cases(triadPtr,tCase): this row, the next row (y-classification), and the
  // next slice (z-classification).
  const vtkIdType& numTriads = this->TriadDims[X];
  TriadType* triadPtr = this->Triads.data() + row * numTriads + slice * this->TriadSliceOffset;
  TriadType* triadPtrY = triadPtr + this->TriadDims[X];
  TriadType* triadPtrZ = triadPtr + this->TriadSliceOffset;

  // Edge metadata: this edge eMD, in the y-direction, and the z-direction.
  EdgeMetaDataType& eMD = this->EdgeMetaData[row + slice * this->TriadDims[Y]];
  EdgeMetaDataType& eMDY = (&eMD)[1];
  EdgeMetaDataType& eMDZ = (&eMD)[this->TriadDims[Y]];

  const vtkIdType numTriadsMinus1 = numTriads - 1, numTriadsMinus2 = numTriads - 2;
  // By default, all non-padded voxels on this volume-x-row will be
  // processed. However, based on the edge trim from the first pass, or the
  // particulars of the data surrounding this edge, the edge trim (xMin,xMax) may be modified.
  vtkIdType xMin = 1, xMax = numTriadsMinus1;

  // A quick check to determine whether this row of voxels needs processing
  // (this is a relatively common situation). If no x-edge intersections
  // exist (eMD[3]==numTriads) in this row or the rows to the right and
  // above, and the x-, y-, and z-rows are the same value, then the row can
  // be skipped. Note that triadPtr[1] is the first triad with an associated
  // voxel value (due to padding).
  const bool xInts = !(eMD.XMin >= numTriads && eMDY.XMin >= numTriads && eMDZ.XMin >= numTriads);
  if (!xInts)
  {
    if (triadPtr[1] == TriadClassification::Outside)
    {
      if (triadPtrY[1] == TriadClassification::Outside &&
        triadPtrZ[1] == TriadClassification::Outside)
      {
        return; // This is a fairly common situation
      }
    }
    else // no volume-x-edge intersections, voxel values inside the same labeled region
    {
      TriadClassification yEdgeClass =
        this->ClassifyYEdge(inPtr, 1, triadPtr[1], row, triadPtrY[1]);
      TriadClassification zEdgeClass =
        this->ClassifyZEdge(inPtr, 1, triadPtr[1], slice, triadPtrZ[1]);
      if (yEdgeClass == TriadClassification::Outside && zEdgeClass == TriadClassification::Outside)
      {
        return; // no volume-x-edge ints, and voxel values are in the same material
      }
    }
  } // If no intersections along volume-x-edges

  else // There are intersections along one of the volume-x-edges
  {
    // First check the triad edges x-y,x-z to make sure they are in the
    // same material. If not, leave edge trim to default values. Otherwise,
    // reset the edge trim to the trim values determined in Pass1 / ClassifyXEdges
    // because this is the only place where voxel value changes can occur.
    TriadClassification yEdgeClass = this->ClassifyYEdge(inPtr, 1, triadPtr[1], row, triadPtrY[1]);
    TriadClassification zEdgeClass =
      this->ClassifyZEdge(inPtr, 1, triadPtr[1], slice, triadPtrZ[1]);
    if (yEdgeClass == TriadClassification::Outside && zEdgeClass == TriadClassification::Outside)
    {
      xMin = eMD.XMin;
      xMin = std::min(xMin, eMDY.XMin);
      xMin = std::min(xMin, eMDZ.XMin);
      xMin = std::max(xMin, static_cast<vtkIdType>(1));
    }
    const vtkIdType& lastValue = numTriadsMinus2;
    yEdgeClass =
      this->ClassifyYEdge(inPtr, lastValue, triadPtr[lastValue], row, triadPtrY[lastValue]);
    zEdgeClass =
      this->ClassifyZEdge(inPtr, lastValue, triadPtr[lastValue], slice, triadPtrZ[lastValue]);
    if (yEdgeClass == TriadClassification::Outside && zEdgeClass == TriadClassification::Outside)
    {
      xMax = eMD.XMax;
      xMax = std::max(xMax, eMDY.XMax);
      xMax = std::max(xMax, eMDZ.XMax);
      xMax = std::min(xMax, numTriadsMinus1);
    }
  } // Intersections along one of the volume-x-edges

  // Classify all the triad y- and z-edges, excluding the padded triads.
  for (vtkIdType i = xMin; i < xMax; ++i)
  {
    TriadType tCase = triadPtr[i];
    tCase |= this->ClassifyYEdge(inPtr, i, triadPtr[i], row, triadPtrY[i]);
    tCase |= this->ClassifyZEdge(inPtr, i, triadPtr[i], slice, triadPtrZ[i]);
    if (triadPtr[i] != tCase)
    {
      triadPtr[i] = tCase;
    }
  } // for all voxels in this volume x-row

  // Update the edge trim
  eMD.XMin = xMin;
  eMD.XMax = xMax;
} // ClassifyYZEdges

// Process the voxels in a row, combining triads to determine the voxel
// cases.  If a voxel case is non-zero, then a point will be generated in the
// voxel, as well as a stencil and possibly some quad polygons. To simplify
// the code, a bit is set in the triad corresponding to the voxel
// (ProducePoint).  Because the triads from four rows are combined to produce
// a voxel case, setting this bit could produce a race condition. Thus, the
// processing of voxels is 4-way interleaved in a checkerboard way to avoid race
// conditions i.e., 0<=whichEdge<4 with a group defined as the bundle of four
// neighboring edges with origin (x,y,z) in the +y,+z directions.
template <typename T>
void SurfaceNets<T>::ProduceVoxelCases(vtkIdType group, int whichEdge, vtkIdType numRowPairs)
{
  const vtkIdType& numTriads = this->TriadDims[X];
  const vtkIdType row = 2 * (group % numRowPairs) + (whichEdge % 2);
  const vtkIdType slice = 2 * (group / numRowPairs) + (whichEdge / 2);

  // Make sure we don't process bogus padded triads.
  if (row >= (this->TriadDims[Y] - 1) || slice >= (this->TriadDims[Z] - 1))
  {
    return; // don't process +y,+z padded boundaries
  }

  // Grab the triad data for this row; and the metadata for this row, and the rows
  // that are needed to form a column of voxel cells.
  vtkIdType xMin, xMax; // computational edge trim
  EdgeMetaDataType& eMD = *this->Get2x2EdgeTrim(row, slice, xMin, xMax);
  TriadType* triadPtr = this->Triads.data() + row * numTriads + slice * this->TriadSliceOffset;

  // Loop across voxels in this row. We need to determine the case number of
  // each voxel from the seven triads that contribute to the complete edge
  // case. (The eighth triad contributes nothing to the edge case.) Note,
  // because the smoothing stencils may include +/-x points before and after
  // the current voxel, the left edge trim is started one before the current
  // location along the voxel-x-edge.
  xMin = std::max(xMin - 1, static_cast<vtkIdType>(0));
  for (vtkIdType i = xMin; i < xMax; ++i)
  {
    const EdgeCaseType edgeCase = this->GetEdgeCase(triadPtr + i);
    if (edgeCase > 0) // then a point must be generated in this voxel
    {
      const ManifoldPointCaseType manifoldPointCase = SurfaceNets::GetManifoldPointCase(edgeCase);
      // Set the bit indicating the triad's voxel cell will generate a point, and the manifold case
      triadPtr[i] |= (TriadClassification::ProducePoint | manifoldPointCase << 5);

      // Update metadata for this volume edge
      eMD.NumPoints += SurfaceNets::GetNumberOfPoints(manifoldPointCase);
      eMD.NumQuads += SurfaceNets::GetNumberOfQuads(triadPtr[i]);
      eMD.NumStencilEdges += this->GetNumberOfStencilEdges(edgeCase, manifoldPointCase);
    } // if produces a point
  } // for all triads on this row

  // Update the edge trim
  eMD.XMin = xMin;
  eMD.XMax = xMax;
} // ProduceVoxelCases

//------------------------------------------------------------------------------
// PASS 3: Triad classification is complete. Now combine the triads to produce
// voxel cases, which indicate whether points, quads, and stencils are to
// be generated. A prefix sum is used to sum up and determine beginning point,
// quad, and stencil numbers for each row. The trim edges per row may also be
// updated (to avoid processing voxels during output generation).
template <typename T>
template <typename ST>
void SurfaceNets<T>::ConfigureOutput(vtkPoints* newPts, vtkCellArray* newQuads, ST* newScalars,
  vtkCellArray* stencils, vtkIntArray* edgeCases)
{
  // Traverse all rows, combining triads to determine voxel cases. Using the
  // case, sum up the number of points, quads, and stencils generated for
  // each row. Note that to avoid race conditions, row processing is interleaved
  // (i.e., groups of four rows: +/-y +/-z volume edges).
  const vtkIdType numRows = this->TriadDims[Y];
  const vtkIdType numRowPairs = numRows / 2;
  const vtkIdType numSlices = this->TriadDims[Z];
  const vtkIdType numSlicePairs = numSlices / 2;
  const vtkIdType numGroups = numRowPairs * numSlicePairs;

  // Process the four edges that compose a group in order. The four edges form
  // a 2x2 bundle, in the order (j,k),(j+1,k),(j,k+1),(j+1,k+1).
  for (int edgeNum = 0; edgeNum < 4; ++edgeNum)
  {
    // Edge groups consist of four neighboring volume x-edges (+/-y,+/-z). Process
    // in interleaving fashion (i.e., checkerboard) to avoid races (ProduceVoxelCases()
    // may write to the voxel classifications while they are being processed).
    vtkSMPTools::For(0, numGroups,
      [this, edgeNum, numRowPairs](vtkIdType group, vtkIdType endGroup)
      {
        for (; group < endGroup; ++group)
        {
          this->ProduceVoxelCases(group, edgeNum, numRowPairs);
        }
      });
  }

  // Begin prefix sum to determine the point, quad, and stencil number offsets for each row.
  EdgeMetaDataType tempEMD;
  // Accumulate the total number of points, quads, and stencil edges across all the image x-rows.
  EdgeMetaDataType outputEMD;

  // Prefix sum to build offsets into the output points, quads, and
  // stencils. We process all edge metadata.
  for (vtkIdType slice = 0; slice < numSlices; ++slice)
  {
    const vtkIdType sliceOffset = slice * this->TriadDims[Y];
    for (vtkIdType row = 0; row < numRows; ++row)
    {
      EdgeMetaDataType& eMD = this->EdgeMetaData[sliceOffset + row];
      tempEMD.NumPoints = eMD.NumPoints;
      tempEMD.NumQuads = eMD.NumQuads;
      tempEMD.NumStencilEdges = eMD.NumStencilEdges;

      eMD.NumPoints = outputEMD.NumPoints;
      eMD.NumQuads = outputEMD.NumQuads;
      eMD.NumStencilEdges = outputEMD.NumStencilEdges;

      outputEMD.NumPoints += tempEMD.NumPoints;
      outputEMD.NumQuads += tempEMD.NumQuads;
      outputEMD.NumStencilEdges += tempEMD.NumStencilEdges;
    } // for rows in this slice
  } // for slices

  // Output can now be allocated.
  if (outputEMD.NumPoints > 0)
  {
    // Points, which are floats
    newPts->SetNumberOfPoints(outputEMD.NumPoints);
    vtkFloatArray* fPts = static_cast<vtkFloatArray*>(newPts->GetData());
    this->NewPts = fPts->GetPointer(0);

    edgeCases->SetNumberOfComponents(2);
    edgeCases->SetNumberOfTuples(outputEMD.NumPoints);
    this->EdgeCases = edgeCases;

    // Boundaries, a set of quads contained in vtkCellArray
    newQuads->ResizeExact(outputEMD.NumQuads, 4 * outputEMD.NumQuads);
    newQuads->Visit(FinalizeQuadsOffsetsImpl{}, outputEMD.NumQuads);
    this->NewQuads = newQuads;

    // Scalars, which are of type T and 2-components
    newScalars->SetNumberOfTuples(outputEMD.NumQuads);
    this->NewScalars = newScalars->GetPointer(0);

    // Smoothing stencils, which are represented by a vtkCellArray
    stencils->ResizeExact(outputEMD.NumPoints, outputEMD.NumStencilEdges);
    stencils->Visit(FinalizeStencilsOffsetsImpl{}, outputEMD.NumPoints, outputEMD.NumStencilEdges);
    this->NewStencils = stencils;
  }
} // ConfigureOutput

//------------------------------------------------------------------------------
// PASS 4: Process the x-row triads to generate output primitives, including
// point coordinates, quad primitives, and smoothing stencils. This is the
// fourth pass of the algorithm. Implementation notes: the image origin,
// spacing, and orientation is taken into account later when
// vtkImageTransform::TransformPointSet() is invoked.  When generating the
// points below, computations are performed in canonical image space. Also,
// to generate points, quads, and stencils, the point ids are determined by
// advancing the starting point ids from the current triad row, as well as the
// rows immediately surrounding the current row (i.e., all those rows to
// which stencil edges connect to, as well as generated quads). This forms
// a 3x3 bundle of volume edges / voxel rows centered on the current x-row.
// The edge trim is used to reduce the amount of computation to perform.
template <typename T>
void SurfaceNets<T>::GenerateOutput(vtkIdType row, vtkIdType slice)
{
  // This volume edge's metadata, and the neighboring edge.
  const EdgeMetaDataType& eMD = this->EdgeMetaData[slice * this->TriadDims[Y] + row];
  const EdgeMetaDataType& eMDNei = (&eMD)[1];

  // Return if there is nothing to do (i.e., no points, quads or stencils to
  // generate). After the prefix sum in Pass3, eMD[0] is the starting number
  // of the points generated along this volume x-edge. So if (eMDNei[0]-eMD[0])<=0
  // nothing is produced along the edge (i.e., no points generated) so it can be
  // skipped.
  if (eMDNei.NumPoints <= eMD.NumPoints)
  {
    return;
  }

  // Given a volume x-edge to process (defined by [row,slice]), determine the
  // trim edges and the 3x3 row triad cases centered around the current
  // x-edge.
  vtkIdType xMin, xMax;                     // computational trim edges
  std::array<TriadType*, 9> triadPtrs;      // pointers to the 3x3 bundle of row triad cases
  std::array<EdgeMetaDataType*, 9> eMDPtrs; // pointers to the 3x3 bundle of edge metadata
  TrimmedEdgesCaseType trimmedEdgesCase =
    this->Get3x3EdgeTrim(row, slice, xMin, xMax, eMDPtrs, triadPtrs);
  TriadType* triadPtr = triadPtrs[4]; // triad pointers for current row

  // Initialize the point numbering process using a row iterator. This uses
  // the information gathered from the prefix sum (Pass3) and contained in
  // the edge metadata to obtain point numbers/ids, and the number/size of
  // quads and stencils. The nine pointIds are the current starting point ids for
  // rows surrounding the current edge (in total, a 3x3 stencil, which
  // includes in the center of the stencil, the current edge).  The pointIds
  // are initialized with the edge metadata, and advanced as a function of
  // the nine triadPtrs along the nine edges.
  std::array<vtkIdType, 9> pointIds;
  this->InitRowIterator(eMDPtrs, pointIds);
  vtkIdType quadId = eMD.NumQuads;         // starting quad id for this row
  vtkIdType sOffset = eMD.NumStencilEdges; // starting stencil offset for this row

  // Now traverse all the voxels in this row, generating points, quads,
  // stencils, and optional scalar data. Points are only generated from the
  // current row; quad segments from the triad x-y-z edges; and stencils
  // connecting a voxel's point to six possible face neighbors.
  for (vtkIdType i = xMin; i < xMax; ++i)
  {
    // See if any points or quads are to be generated in this voxel.
    const TriadType& triad = triadPtr[i];
    if (SurfaceNets::ProducesPoint(triad))
    {
      const EdgeCaseType edgeCase = this->GetEdgeCase(triadPtr + i);
      // Output a point in the center of the voxel.
      const uint8_t numberOfPoints = SurfaceNets::ExtractNumberOfPoints(triad);
      for (uint8_t j = 0; j < numberOfPoints; ++j)
      {
        this->GeneratePoint(pointIds[4] + j, i, row, slice);
        if (numberOfPoints == 1 || j == numberOfPoints - 1)
        {
          this->EdgeCases->SetTuple2(pointIds[4] + j, edgeCase, 0);
        }
        else
        {
          this->EdgeCases->SetTuple2(pointIds[4] + j, edgeCase, j + 1);
        }
      }

      // Produce quads if necessary.
      if (SurfaceNets::ProducesQuad(triad))
      {
        this->NewQuads->Visit(
          GenerateQuadsImpl{}, i, row, slice, this, edgeCase, triadPtrs, pointIds, quadId);
      }

      // If a point is generated, then smoothing stencils are required (i.e.,
      // stencils indicate how the generated point is connected to other
      // points). Up to six connections corresponding to six face neighbors
      // may be generated.
      this->NewStencils->Visit(
        GenerateStencilImpl{}, i, row, slice, this, edgeCase, triadPtrs, pointIds, sOffset);
    } // if you need to generate a point

    // Need to increment the point ids.
    this->AdvanceRowIterator(i, triadPtrs, pointIds, trimmedEdgesCase);
  } // for all triads on this row

} // GenerateOutput

// This worker controls the overall algorithm flow, and handles templated
// dispatch based on the input scalar type. It also interfaces the algorithm
// to the vtkSMPTools / threading infrastructure.
struct NetsWorker
{
  // PASS 1: Process all triads on the given x-rows to classify triad
  // x-axis. Interface to vtkSMPTools::For(). Note that triad row "i"
  // corresponds to image row (i-1) (due to padding). Also note that looking
  // up labels can be expensive, so a vtkLabelMapLookup is used to accelerate
  // the lookup process. Note that the parallel for (vtkSMPTools::For()) is
  // over the volume slices. Empirically this tends to provide better load
  // balancing / reduce threading overhead and therefore slightly better
  // performance.
  template <typename T>
  struct Pass1
  {
    SurfaceNets<T>* Algo;
    // The label map lookup caches information, so to avoid race conditions,
    // an instance per thread must be created.
    vtkSMPThreadLocal<vtkLabelMapLookup<T>*> LMap;
    Pass1(SurfaceNets<T>* algo) { this->Algo = algo; }
    void Initialize()
    {
      this->LMap.Local() =
        vtkLabelMapLookup<T>::CreateLabelLookup(Algo->LabelValues, Algo->NumLabels);
    }
    void operator()(vtkIdType slice, vtkIdType endSlice)
    {
      vtkLabelMapLookup<T>* lMap = this->LMap.Local();
      T *rowPtr, *slicePtr = this->Algo->Scalars + (slice - 1) * this->Algo->Inc[Z];

      // Process slice-by-slice. Note that the bottom and top slices are not
      // processed (they have been 0-initialized).
      for (; slice < endSlice; ++slice)
      {
        // Process only triads associated with voxels (i.e., no padded voxels).
        rowPtr = slicePtr;
        for (vtkIdType row = 1, rowEnd = this->Algo->TriadDims[Y] - 1; row < rowEnd; ++row)
        {
          this->Algo->ClassifyXEdges(rowPtr, row, slice, lMap);
          rowPtr += this->Algo->Inc[Y];
        } // for all rows in this slice
        slicePtr += this->Algo->Inc[Z];
      } // for all slices in this batch
    }
    void Reduce()
    {
      // Delete all the label map lookups
      for (auto lmItr = this->LMap.begin(); lmItr != this->LMap.end(); ++lmItr)
      {
        delete *lmItr;
      } // over all threads

      // Note that unlike vtkSurfaceNets2D, the edge metadata has been
      // initialized to a "do not process" state so nothing else needs be
      // done.
    }
  }; // Pass1 dispatch

  // PASS 2: Process all voxels on the given x-rows to classify triad y-z-axes,
  // and classify voxels. Interface to vtkSMPTools::For(). Note that triad row "i"
  // corresponds to image row (i-1) (i.e., the triads pad out the volume).
  template <typename T>
  struct Pass2
  {
    SurfaceNets<T>* Algo;
    Pass2(SurfaceNets<T>* algo) { this->Algo = algo; }
    void operator()(vtkIdType slice, vtkIdType endSlice)
    {
      T *rowPtr, *slicePtr = this->Algo->Scalars + (slice - 1) * this->Algo->Inc[Z];

      // Process slice-by-slice. Note that the bottom and top slices are not
      // processed (they have been 0-initialized).
      for (; slice < endSlice; ++slice)
      {
        // Process only triads associated with voxels (i.e., no padded voxels).
        rowPtr = slicePtr;
        for (vtkIdType row = 1, rowEnd = this->Algo->TriadDims[Y] - 1; row < rowEnd; ++row)
        {
          this->Algo->ClassifyYZEdges(rowPtr, row, slice);
          rowPtr += this->Algo->Inc[Y];
        } // for all rows in this slice
        slicePtr += this->Algo->Inc[Z];
      } // for all slices in this batch
    }
  }; // Pass2 dispatch

  // PASS 3: Configure and allocate output based on classification of
  // the first two passes.
  template <typename T, typename ST>
  void Pass3(SurfaceNets<T>* algo, vtkPoints* newPts, vtkCellArray* newQuads, ST* newScalars,
    vtkCellArray* stencils, vtkIntArray* edgeCases)
  {
    algo->ConfigureOutput(newPts, newQuads, newScalars, stencils, edgeCases);
  } // Pass3

  // PASS 4: Process all voxels on given volume slices to produce
  // output. Interface to vtkSMPTools::For().
  template <typename T>
  struct Pass4
  {
    SurfaceNets<T>* Algo;
    Pass4(SurfaceNets<T>* algo) { this->Algo = algo; }
    void operator()(vtkIdType slice, vtkIdType endSlice)
    {
      // Note that there is no need to process the last (padded) slice.
      SurfaceNets<T>* algo = this->Algo;
      EdgeMetaDataType* eMD0Ptr = algo->EdgeMetaData.data() + (slice * algo->TriadDims[Y]);
      EdgeMetaDataType* eMD1Ptr = eMD0Ptr + algo->TriadDims[Y];

      for (; slice < endSlice; ++slice)
      {
        // Make sure that some data is actually generated on this slice. Skip entire
        // slice if possible.
        if (eMD1Ptr->NumPoints > eMD0Ptr->NumPoints) // Are points generated?
        {
          // Note that there is no need to process the last (padded) triads on this row.
          for (vtkIdType row = 0, rowEnd = this->Algo->TriadDims[Y] - 1; row < rowEnd; ++row)
          {
            this->Algo->GenerateOutput(row, slice);
          } // for all rows in this slice
        } // if points are generated
        eMD0Ptr = eMD1Ptr;
        eMD1Ptr = eMD0Ptr + algo->TriadDims[Y];
      } // for all slices in this batch
    }
  }; // Pass4 dispatch

  // Dispatch to SurfaceNets.
  template <typename ST>
  void operator()(ST* scalarsArray, vtkSurfaceNets3D* self, vtkImageData* input, int* updateExt,
    vtkPoints* newPts, vtkCellArray* newQuads, vtkDataArray* newScalarsDataArray,
    vtkCellArray* stencils, vtkIntArray* edgeCases)
  {
    // The type of data carried by the scalarsArray
    using ValueType = vtk::GetAPIType<ST>;
    auto newScalars = ST::FastDownCast(newScalarsDataArray);

    // The update extent may be different from the extent of the image.
    // The only problem with using the update extent is that one or two
    // sources enlarge the update extent.  This behavior is slated to be
    // eliminated.
    vtkIdType increments[3];
    input->GetIncrements(increments);
    int* ext = input->GetExtent();

    // Capture information for subsequent processing. Make sure that we are
    // processing a 3D image / volume.
    SurfaceNets<ValueType> algo;
    if (updateExt[0] >= updateExt[1] || updateExt[2] >= updateExt[3] ||
      updateExt[4] >= updateExt[5])
    {
      vtkErrorWithObjectMacro(self, "Expecting 3D data (volume).");
    }

    algo.Min[X] = updateExt[0];
    algo.Max[X] = updateExt[1];
    algo.Inc[X] = increments[X];
    algo.Min[Y] = updateExt[2];
    algo.Max[Y] = updateExt[3];
    algo.Inc[Y] = increments[Y];
    algo.Min[Z] = updateExt[4];
    algo.Max[Z] = updateExt[5];
    algo.Inc[Z] = increments[Z];

    // Now allocate the working arrays. The Triads array tracks case# for
    // each voxel triad (and the corresponding voxel).  Note that each input
    // image voxel has an associated triad, and the "grid" of triads is
    // padded out in the +/-x, +/-y, and +/-z directions (i.e., on all sides
    // of the volume).  This simplifies the generation of the surface net,
    // but be aware that the triads on the boundaries of the volume are
    // treated specially.  Note that the allocation of the triads initializes
    // them to zero; we depend on this as the initial triad classification.
    algo.Dims[X] = algo.Max[X] - algo.Min[X] + 1;
    algo.Dims[Y] = algo.Max[Y] - algo.Min[Y] + 1;
    algo.Dims[Z] = algo.Max[Z] - algo.Min[Z] + 1;
    algo.TriadDims[X] = algo.Dims[X] + 2; // padded in the +/-x direction
    algo.TriadDims[Y] = algo.Dims[Y] + 2; // padded in the +/-y direction
    algo.TriadDims[Z] = algo.Dims[Z] + 2; // padded in the +/-z direction
    algo.TriadSliceOffset = algo.TriadDims[X] * algo.TriadDims[Y];
    algo.Triads.resize(static_cast<size_t>(algo.TriadSliceOffset * algo.TriadDims[Z]), 0);

    // Also allocate the characterization (metadata) array for all the x
    // volume edges, including the padded out triads. So the x-edge metadata is
    // defined on the y-z plane. This edge metadata array (often referred to
    // as eMD[5]) tracks 0) the number points added along each x-row; as well
    // as 1) the number of quad primitives; 2) the number of stencil edges;
    // and the 3) xMin_i and 4) xMax_i (minimum index of first intersection,
    // maximum index of intersection for row i, so-called trim edges used for
    // computational trimming). Note that the edge metadata eMD[0-2] is zero
    // initialized, while eMD[3,4] is initialized to a "do not process" state
    // which will likely by updated in pass1, pass2, or pass3.

    // y-z plane of edges
    algo.EdgeMetaData.resize(static_cast<size_t>(algo.TriadDims[Y] * algo.TriadDims[Z]));
    vtkSMPTools::For(0, static_cast<vtkIdType>(algo.EdgeMetaData.size()),
      [&](vtkIdType begin, vtkIdType end)
      {
        for (vtkIdType edgeId = begin; edgeId < end; ++edgeId)
        {
          EdgeMetaDataType& eMD = algo.EdgeMetaData[edgeId];
          eMD.XMin = algo.TriadDims[0];
          eMD.XMax = 0;
        }
      });

    // Compute the starting offset location for scalar data.  We may be operating
    // on a part of the volume.
    ValueType* scalars = static_cast<ValueType*>(scalarsArray->GetPointer(0));
    algo.Scalars = scalars + increments[X] * (updateExt[0] - ext[0]) +
      increments[Y] * (updateExt[2] - ext[2]) + increments[Z] * (updateExt[4] - ext[4]) +
      self->GetArrayComponent();

    // This algorithm executes just once no matter how many contour/label
    // values, requiring a fast lookup whether a data/voxel value is a
    // contour value, or should be considered part of the background. In
    // Pass1, instances of vtkLabelMapLookup<T> are created (per thread)
    // which performs the fast label lookup.
    algo.NumLabels = self->GetNumberOfLabels();
    algo.LabelValues = self->GetValues();
    algo.BackgroundLabel = static_cast<ValueType>(self->GetBackgroundLabel());

    // Now execute the four passes of the surface nets boundary extraction
    // algorithm.

    // Classify the triad x-edges: note that the +/-z boundary-padded triads
    // are not processed. The threads are processing one z-slice of x-edges at
    // a time. Empirically this performs a little better than processing each
    // edge separately.
    Pass1<ValueType> pass1(&algo);
    vtkSMPTools::For(1, algo.TriadDims[Z] - 1, pass1);

    // Classify the triad y-z-edges; finalize the triad classification.
    // Note that the last padded z-slice of triads is not processed.
    Pass2<ValueType> pass2(&algo);
    vtkSMPTools::For(1, algo.TriadDims[Z] - 1, pass2);

    // Prefix sum to determine the size and character of the output, and
    // then allocate it.
    Pass3(&algo, newPts, newQuads, newScalars, stencils, edgeCases);

    // Generate the output points, quads, and scalar data. The threads process
    // data slice-by-slice. Note that the last (padded) slice is not
    // processed.
    Pass4<ValueType> pass4(&algo);
    vtkSMPTools::For(0, algo.TriadDims[Z] - 1, pass4);

    algo.Triads.clear();
    algo.EdgeMetaData.clear();
  }

}; // NetsWorker

// This function is used to compute smoothing constraints from the voxel spacing.
void ComputeSmoothingConstraints(
  vtkConstrainedSmoothingFilter* smoother, double spacing[3], double constraintScale)
{
  smoother->SetConstraintDistance((vtkMath::Norm(spacing) / 2.0) * constraintScale);
  smoother->SetConstraintBox(
    constraintScale * spacing[0], constraintScale * spacing[1], constraintScale * spacing[2]);
}

// This function is used to smooth the output points and quads to produce a
// more pleasing result. Because of smoothing, the quads typically become
// non-planar and are usually decomposed into triangles (although this can
// be controlled by the user.)
void SmoothOutput(vtkPolyData* geomCache, vtkCellArray* stencils, vtkPolyData* output,
  vtkConstrainedSmoothingFilter* smoother)
{
  vtkLog(TRACE, "Smoothing output");

  // Smooth the data and replace the output points.
  smoother->SetInputData(geomCache);
  smoother->SetSmoothingStencils(stencils);
  smoother->Update();

  // Shallow copy / replace points.
  output->CopyStructure(smoother->GetOutput());
  output->GetCellData()->PassData(smoother->GetOutput()->GetCellData());
} // SmoothOutput

// Helper functions to convert the quad output mesh to a different type.
// Transform the input tri strip to two triangles, and write the triangles
// to the output cell array.
struct ConvertToTrisImpl
{
  template <typename CellStateT>
  void operator()(CellStateT& state, vtkIdType cellId, vtkIdType* ptIds)
  {
    using ValueType = typename CellStateT::ValueType;

    vtkIdType beginOff = 2 * cellId, beginCon = 6 * cellId;
    auto offsets = state.GetOffsets()->GetPointer(beginOff);
    auto connectivity = state.GetConnectivity()->GetPointer(beginCon);

    // Add two triangles
    offsets[0] = static_cast<ValueType>(6 * cellId);
    connectivity[0] = ptIds[0];
    connectivity[1] = ptIds[1];
    connectivity[2] = ptIds[2];

    offsets[1] = static_cast<ValueType>(6 * cellId + 3);
    connectivity[3] = ptIds[1];
    connectivity[4] = ptIds[0];
    connectivity[5] = ptIds[3];
  }
};

// Complete the cell array offsets.
struct FinalizeMeshConversionImpl
{
  template <typename CellStateT>
  void operator()(CellStateT& state, vtkIdType numCells, vtkIdType connSize)
  {
    auto offsets = state.GetOffsets()->GetPointer(0);
    offsets[numCells] = connSize;
  }
};

// Copy the cell scalar data: basically it's a doubling of data
// as a result of triangulating the quads.
struct ScalarsWorker
{
  template <typename T>
  struct CopyScalars
  {
    T* InS;
    T* OutS;
    CopyScalars(T* inS, T* outS)
      : InS(inS)
      , OutS(outS)
    {
    }
    void operator()(vtkIdType cellId, vtkIdType endCellId)
    {
      const auto inScalar = vtk::DataArrayTupleRange<2>(this->InS);
      auto outScalar = vtk::DataArrayTupleRange<2>(this->OutS);
      for (; cellId < endCellId; ++cellId)
      {
        const auto inTuple = inScalar[cellId];
        auto outTuple1 = outScalar[2 * cellId];
        auto outTuple2 = outScalar[2 * cellId + 1];
        outTuple1[0] = inTuple[0];
        outTuple1[1] = inTuple[1];
        outTuple2[0] = inTuple[0];
        outTuple2[1] = inTuple[1];
      }
    }
  };

  template <typename ST>
  void operator()(ST* newScalars, vtkIdType numCells, vtkDataArray* updatedScalars)
  {
    CopyScalars<ST> copyScalars(newScalars, (ST*)updatedScalars);
    vtkSMPTools::For(0, numCells, copyScalars);
  }
};

// Functor to drive the threaded conversion of a quad output mesh to
// a different type (i.e., triangles).
struct TransformMeshToTris
{
  vtkFloatArray* Points;
  vtkCellArray* QuadMesh;
  vtkSmartPointer<vtkCellArray> OutputMesh;
  int TriStrategy;
  vtkIdType NumOutputCells;
  vtkIdType OutputConnSize;

  // Each thread has a cell array iterator to avoid constant allocation.
  vtkSMPThreadLocalObject<vtkIdList> TLIdList;

  TransformMeshToTris(vtkFloatArray* pts, vtkCellArray* qMesh, int triStrategy)
    : Points(pts)
    , QuadMesh(qMesh)
    , OutputMesh(vtkSmartPointer<vtkCellArray>::New())
    , TriStrategy(triStrategy)
    , NumOutputCells(2 * qMesh->GetNumberOfCells())
    , OutputConnSize(6 * qMesh->GetNumberOfCells())
  {
    this->OutputMesh->ResizeExact(this->NumOutputCells, this->OutputConnSize);
  }

  void Initialize() {}

  void operator()(vtkIdType cellId, vtkIdType endCellId)
  {
    auto* idList = this->TLIdList.Local();
    vtkIdType npts;
    const vtkIdType* pts;
    double x0[3], x1[3], x2[3], x3[3];
    vtkIdType conn[4];
    int triStrategy = this->TriStrategy;
    bool d02; // diagonal 02

    for (; cellId < endCellId; ++cellId)
    {
      this->QuadMesh->GetCellAtId(cellId, npts, pts, idList);

      this->Points->GetTuple(pts[0], x0);
      this->Points->GetTuple(pts[1], x1);
      this->Points->GetTuple(pts[2], x2);
      this->Points->GetTuple(pts[3], x3);

      if (triStrategy == vtkSurfaceNets3D::TRIANGULATION_MIN_EDGE)
      {
        d02 = vtkMath::Distance2BetweenPoints(x0, x2) < vtkMath::Distance2BetweenPoints(x1, x3);
      }
      else if (triStrategy == vtkSurfaceNets3D::TRIANGULATION_MIN_AREA)
      {
        double a02 = vtkTriangle::TriangleArea(x0, x2, x1) + vtkTriangle::TriangleArea(x0, x2, x3);
        double a13 = vtkTriangle::TriangleArea(x1, x3, x0) + vtkTriangle::TriangleArea(x1, x3, x2);
        d02 = a02 < a13;
      }
      else // if ( triStrategy == vtkSurfaceNets3D::TRIANGULATION_GREEDY )
      {
        d02 = true;
      }

      // The "connectivity" is defined by bisecting edge, and then
      // converted to triangles.
      if (d02)
      {
        conn[0] = pts[0];
        conn[1] = pts[2];
        conn[2] = pts[3];
        conn[3] = pts[1];
      }
      else
      {
        conn[0] = pts[1];
        conn[1] = pts[3];
        conn[2] = pts[0];
        conn[3] = pts[2];
      }

      this->OutputMesh->Visit(ConvertToTrisImpl{}, cellId, conn);
    } // over this batch of cells
  }

  void Reduce()
  {
    this->OutputMesh->Visit(
      FinalizeMeshConversionImpl{}, this->NumOutputCells, this->OutputConnSize);
  }
}; // TransformMeshToTris

// This function is used to triangulate the output quads produced by the
// Surface Nets boundary extraction, and after subsequent smoothing (if
// any). It basically replaces the output cells with new cells of the
// appropriate type. The input to this method is a quad mesh. The conversion
// process is threaded.
void TransformMeshType(
  int outputMeshType, vtkPolyData* output, vtkDataArray* newScalars, int triStrategy)
{
  // Ensure that we have a specific type, and that we are not requesting
  // quads which are already available.
  outputMeshType =
    (outputMeshType == vtkSurfaceNets3D::MESH_TYPE_DEFAULT ? vtkSurfaceNets3D::MESH_TYPE_TRIANGLES
                                                           : outputMeshType);
  vtkLog(TRACE, "Transforming output mesh type to: " << outputMeshType);

  if (outputMeshType == vtkSurfaceNets3D::MESH_TYPE_QUADS)
  {
    return; // nothing needs to be done
  }

  // Grab the current quad mesh, and convert it to triangles. The points are
  // hardwired to float. Note that the conversion also requires modifying
  // the cell data "BoundaryLabels".
  vtkFloatArray* pts = vtkFloatArray::FastDownCast(output->GetPoints()->GetData());
  vtkCellArray* qMesh = output->GetPolys();
  vtkIdType numCells = qMesh->GetNumberOfCells();

  // Triangulate
  TransformMeshToTris tMesh(pts, qMesh, triStrategy);
  vtkSMPTools::For(0, numCells, tMesh);
  output->SetPolys(tMesh.OutputMesh);

  // Update the scalars
  vtkSmartPointer<vtkDataArray> updatedScalars;
  updatedScalars.TakeReference(newScalars->NewInstance());
  updatedScalars->SetNumberOfComponents(2);
  updatedScalars->SetName("BoundaryLabels");
  updatedScalars->SetNumberOfTuples(2 * numCells);
  output->GetCellData()->AddArray(updatedScalars);

  // The dispatch does not need error checking on type, since a previous dispatch
  // will have caught a type error.
  using ScalarsDispatch = vtkArrayDispatch::DispatchByValueType<vtkArrayDispatch::AllTypes>;
  ScalarsWorker sWorker;
  ScalarsDispatch::Execute(newScalars, sWorker, numCells, updatedScalars);
}

// Copy a cell into the output cell array.
struct CopyCellsImpl
{
  template <typename CellStateT>
  void operator()(CellStateT& state, vtkIdType cellId, int cellSize, const vtkIdType* pts)
  {
    using ValueType = typename CellStateT::ValueType;

    auto offsets = state.GetOffsets()->GetPointer(cellId);
    auto connectivity = state.GetConnectivity()->GetPointer(cellId * cellSize);

    offsets[0] = static_cast<ValueType>(cellSize * cellId);
    std::copy_n(pts, cellSize, connectivity);
  } // operator()
}; // CopyCellsImpl

// Finalize the copying of cells. The last offset has to be added to complete
// the offsets array.
struct FinalizeCopyCellsImpl
{
  template <typename CellStateT>
  void operator()(CellStateT& state, vtkIdType numCells, int cellSize)
  {
    using ValueType = typename CellStateT::ValueType;
    auto offsets = state.GetOffsets()->GetPointer(0);
    offsets[numCells] = static_cast<ValueType>(cellSize * numCells);
  }
};

// Select polys for output: either on the boundary, or specified labels.
// Boundary faces are those used by just one region. Faces surrounding (a)
// specified region(s)/label(s) may also be extracted.
struct SelectWorker
{
  template <typename ST>
  void operator()(
    ST* newScalars, vtkPolyData* output, int outputStyle, vtkSurfaceNets3D* self, int cellSize)
  {
    // Extract information from the current output. The current output cells
    // may either be triangles or quads, so the cell size is either 3 or 4,
    // respectively.
    using ValueType = vtk::GetAPIType<ST>;
    vtkIdType numCells = output->GetNumberOfCells();

    // Define a map: current cell ids to output cell ids. If map value<0,
    // then the input cell is not copied to the output.
    std::vector<vtkIdType> selectedCells(numCells);

    // If extracting the boundary of selected regions, then need to
    // set up a fast lookup with vtkLabelMapLookup.
    vtkLabelMapLookup<ValueType>* lMap = nullptr;
    if (outputStyle == vtkSurfaceNets3D::OUTPUT_STYLE_SELECTED)
    {
      std::vector<double> labels;
      labels.reserve(static_cast<size_t>(self->GetNumberOfSelectedLabels()));
      for (auto i = 0; i < self->GetNumberOfSelectedLabels(); ++i)
      {
        labels.push_back(self->GetSelectedLabel(i));
      }
      lMap = vtkLabelMapLookup<ValueType>::CreateLabelLookup(
        labels.data(), self->GetNumberOfSelectedLabels());
    }

    // Traverse all existing cells and mark those satisfying outputStyle
    // criterion for extraction.
    vtkSMPTools::For(0, numCells,
      [&newScalars, outputStyle, &selectedCells, self, lMap](vtkIdType cellId, vtkIdType endCellId)
      {
        const auto inTuples = vtk::DataArrayTupleRange<2>(newScalars);
        ValueType backgroundLabel = static_cast<ValueType>(self->GetBackgroundLabel());
        for (; cellId < endCellId; ++cellId)
        {
          const auto inTuple = inTuples[cellId];
          if ((outputStyle == vtkSurfaceNets3D::OUTPUT_STYLE_BOUNDARY &&
                inTuple[1] == backgroundLabel) ||
            (outputStyle == vtkSurfaceNets3D::OUTPUT_STYLE_SELECTED &&
              (lMap->IsLabelValue(inTuple[0]) || lMap->IsLabelValue(inTuple[1]))))
          {
            selectedCells[cellId] = 1;
          }
          else
          {
            selectedCells[cellId] = (-1);
          }
        }
      }); // end lambda
    delete lMap;

    // (Sequential) prefix sum to determine the output cell id.
    vtkIdType numOutCells = 0;
    for (vtkIdType cellId = 0; cellId < numCells; ++cellId)
    {
      if (selectedCells[cellId] >= 0)
      {
        selectedCells[cellId] = numOutCells++;
      }
    }

    // Now create and populate a new cell array to replace the input cells.
    // Threaded operation operates across all input cells.
    vtkCellArray* newCells = output->GetPolys();
    vtkNew<vtkCellArray> outCells;
    outCells->ResizeExact(numOutCells, cellSize * numOutCells);
    outCells->Visit(FinalizeCopyCellsImpl{}, numOutCells, cellSize);
    vtkSMPThreadLocalObject<vtkIdList> tlIdList;
    vtkSMPTools::For(0, numCells,
      [newCells, &selectedCells, &outCells, cellSize, &tlIdList](
        vtkIdType cellId, vtkIdType endCellId)
      {
        auto& idList = tlIdList.Local();
        vtkIdType npts;
        const vtkIdType* pts;
        for (; cellId < endCellId; ++cellId)
        {
          vtkIdType newCellId = selectedCells[cellId];
          if (newCellId >= 0)
          {
            newCells->GetCellAtId(cellId, npts, pts, idList);
            outCells->Visit(CopyCellsImpl{}, newCellId, cellSize, pts);
          }
        }
      }); // end lambda

    // Almost done: Copy cell data to newly created cells.
    vtkSmartPointer<vtkDataArray> outScalars;
    outScalars.TakeReference(newScalars->NewInstance());
    outScalars->SetName("BoundaryLabels");
    outScalars->SetNumberOfComponents(2);
    outScalars->SetNumberOfTuples(numOutCells);
    vtkSMPTools::For(0, numCells,
      [&selectedCells, &newScalars, &outScalars](vtkIdType cellId, vtkIdType endCellId)
      {
        const auto inTuples = vtk::DataArrayTupleRange<2>(newScalars);
        auto outTuples = vtk::DataArrayTupleRange<2>(outScalars);
        for (; cellId < endCellId; ++cellId)
        {
          vtkIdType newCellId = selectedCells[cellId];
          if (newCellId >= 0)
          {
            const auto inTuple = inTuples[cellId];
            auto outTuple = outTuples[newCellId];
            outTuple[0] = inTuple[0];
            outTuple[1] = inTuple[1];
          }
        }
      }); // end lambda

    // Now update the filter output with the new cells, and new cell data.
    output->SetPolys(outCells);
    output->GetCellData()->AddArray(outScalars);

  } // operator()
}; // SelectWorker

} // anonymous namespace

//============================================================================
//------------------------------------------------------------------------------
// Here is the VTK class proper.
vtkSurfaceNets3D::vtkSurfaceNets3D()
{
  this->Labels = vtkSmartPointer<vtkContourValues>::New();
  this->BackgroundLabel = 0;
  this->ArrayComponent = 0;
  this->OutputMeshType = MESH_TYPE_DEFAULT;

  this->Smoothing = true;
  this->OptimizedSmoothingStencils = true;
  this->Smoother = vtkSmartPointer<vtkConstrainedSmoothingFilter>::New();
  this->Smoother->SetNumberOfIterations(16);
  this->Smoother->SetRelaxationFactor(0.5);
  this->AutomaticSmoothingConstraints = true;
  this->ConstraintScale = 2.0;

  this->OutputStyle = OUTPUT_STYLE_DEFAULT;

  this->TriangulationStrategy = TRIANGULATION_MIN_EDGE;

  this->DataCaching = true;
  this->GeometryCache = vtkSmartPointer<vtkPolyData>::New();
  this->StencilsCache = vtkSmartPointer<vtkCellArray>::New();

  // by default process active point scalars
  this->SetInputArrayToProcess(
    0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, vtkDataSetAttributes::SCALARS);
}

//------------------------------------------------------------------------------
// Overload standard modified time function. If label values or the smoothing
// filter are modified, then this object is modified as well.
vtkMTimeType vtkSurfaceNets3D::GetMTime()
{
  vtkMTimeType mTime = this->Superclass::GetMTime();
  vtkMTimeType mTime2 = this->Labels->GetMTime();
  mTime = (mTime > mTime2 ? mTime : mTime2);
  mTime2 = this->SelectedLabelsTime.GetMTime();
  mTime = (mTime > mTime2 ? mTime : mTime2);

  mTime2 = this->Smoother->GetMTime();

  return (mTime2 > mTime ? mTime2 : mTime);
}

//------------------------------------------------------------------------------
// Selected labels are used to output regions/labels if the OutputStyle is
// set to OUTPUT_STYLE_SELECTED.
void vtkSurfaceNets3D::InitializeSelectedLabelsList()
{
  this->SelectedLabels.clear();
  this->SelectedLabelsTime.Modified();
}

//------------------------------------------------------------------------------
// Add a selected label.
void vtkSurfaceNets3D::AddSelectedLabel(double label)
{
  this->SelectedLabels.push_back(label);
  this->SelectedLabelsTime.Modified();
}

//------------------------------------------------------------------------------
// Remove a selected label.
void vtkSurfaceNets3D::DeleteSelectedLabel(double label)
{
  std::vector<double>& v = this->SelectedLabels;
  v.erase(std::remove(v.begin(), v.end(), label), v.end());
  this->SelectedLabelsTime.Modified();
}

//------------------------------------------------------------------------------
// Return the number of selected labels.
vtkIdType vtkSurfaceNets3D::GetNumberOfSelectedLabels()
{
  return this->SelectedLabels.size();
}

//------------------------------------------------------------------------------
// Return the ith selected label.
double vtkSurfaceNets3D::GetSelectedLabel(vtkIdType ithLabel)
{
  return this->SelectedLabels[ithLabel];
}

//------------------------------------------------------------------------------
// Surface nets filter specialized to 3D images (i.e., volumes).
//
int vtkSurfaceNets3D::RequestData(vtkInformation* vtkNotUsed(request),
  vtkInformationVector** inputVector, vtkInformationVector* outputVector)
{
  vtkSMPTools::SetBackend("SEQUENTIAL");
  vtkLog(TRACE, "Executing Surface Nets 3D");

  // Get the information objects
  vtkInformation* inInfo = inputVector[0]->GetInformationObject(0);
  vtkInformation* outInfo = outputVector->GetInformationObject(0);

  // Get the input and output
  vtkImageData* input = vtkImageData::SafeDownCast(inInfo->Get(vtkDataObject::DATA_OBJECT()));
  vtkPolyData* output = vtkPolyData::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));

  // We'll be creating boundary labels cell data
  vtkSmartPointer<vtkDataArray> newScalars;

  // Determine whether boundary extraction is necessary, or whether we can jump
  // directly to smoothing (and reuse the geometry cache).
  if (!this->DataCaching || this->IsCacheEmpty() ||
    this->Superclass::GetMTime() > this->SmoothingTime)
  {
    // Make sure there is data to output.
    vtkIdType numLabels = this->GetNumberOfLabels();
    if (numLabels < 1)
    {
      return 1;
    }

    int* ext = inInfo->Get(vtkStreamingDemandDrivenPipeline::UPDATE_EXTENT());
    vtkDataArray* inScalars = this->GetInputArrayToProcess(0, inputVector);
    if (inScalars == nullptr)
    {
      vtkErrorMacro("Scalars must be defined for surface nets");
      return 1;
    }

    int numComps = inScalars->GetNumberOfComponents();
    if (this->ArrayComponent >= numComps)
    {
      vtkErrorMacro("Scalars have " << numComps << " components. "
                                    << "ArrayComponent must be smaller than " << numComps);
      return 1;
    }

    // Create necessary objects to hold the output. We will defer the
    // actual allocation once the output size is determined.
    vtkNew<vtkCellArray> newQuads;
    vtkNew<vtkPoints> newPts;
    newPts->SetDataTypeToFloat(); // hardwired to float

    // Note that the output scalars are the same type T as the input
    // scalars due to the use of NewInstance().
    newScalars.TakeReference(inScalars->NewInstance());
    newScalars->SetNumberOfComponents(2);
    newScalars->SetName("BoundaryLabels");

    // SurfaceNets requires a smoothing stencil to smooth the output
    // edges. Later the stencil will be allocated and populated as the output
    // is generated.
    vtkNew<vtkCellArray> stencils;
    vtkNew<vtkIntArray> edgeCase;
    edgeCase->SetName("EdgeCase");

    // The templated algorithm goes here. Dispatch on input scalar type. Note
    // that since all VTK types are processed, we don't need dispatch
    // fallback to vtkDataArray. Note that there is a fastpath when
    // generating output scalars when only a single segmented region is being
    // extracted.
    NetsWorker netsWorker;
    if (!vtkArrayDispatch::Dispatch::Execute(inScalars, netsWorker, this, input, ext, newPts,
          newQuads, newScalars, stencils, edgeCase))
    {
      // shouldn't happen because all types are supported; return if error
      vtkErrorMacro(<< "Unsupported data type");
      return 1;
    }

    vtkLog(TRACE,
      "Extracted: " << newPts->GetNumberOfPoints() << " points, " << newQuads->GetNumberOfCells()
                    << " quads");

    // Update ourselves.
    output->SetPoints(newPts);
    output->SetPolys(newQuads);

    // Add the label cell data, this 2-tuple indicates what regions/labels are
    // on either side of the surface polygons.
    output->GetPointData()->AddArray(edgeCase);
    output->GetCellData()->SetScalars(newScalars);

    // Transform results into physical space. It's necessary to do this
    // before smoothing.
    vtkImageTransform::TransformPointSet(input, output);

    // For now let's stash the data. If caching is disabled, we'll flush it
    // at the end.
    this->CacheData(output, stencils);

  } // Extract boundary geometry

  // If smoothing is to occur, then do it now. It has to be done after image
  // transformation. The smoothing process will replace the current output
  // points. Make sure there is something to smooth.
  vtkCellArray* stencils = this->StencilsCache;
  bool smoothing = false;
  if (stencils && stencils->GetNumberOfCells() > 0 && this->Smoothing &&
    this->Smoother->GetNumberOfIterations() > 0)
  {
    smoothing = true;
    if (this->AutomaticSmoothingConstraints)
    {
      ComputeSmoothingConstraints(this->Smoother, input->GetSpacing(), this->ConstraintScale);
    }
    SmoothOutput(this->GeometryCache, this->StencilsCache, output, this->Smoother);
  }
  else
  {
    output->CopyStructure(this->GeometryCache);
    output->GetCellData()->PassData(this->GeometryCache->GetCellData());
  }
  this->SmoothingTime.Modified();

  // Modify the type of output mesh if necessary. This changes the type
  // of polygons composing the output mesh. By default, the type is
  // quadrilaterals.
  int cellSize = 4; // the number of points per cell (i.e., quads or triangles)
  if ((smoothing && this->OutputMeshType != MESH_TYPE_QUADS) ||
    (!smoothing && this->OutputMeshType == MESH_TYPE_TRIANGLES))
  {
    TransformMeshType(this->OutputMeshType, output, newScalars, this->TriangulationStrategy);
    cellSize = 3;
    vtkLog(TRACE, "Triangulated to produce: " << output->GetNumberOfCells() << " triangles");
  }

  // If the output style is other than default, then extra works needs
  // to be done to extract a portion of the output (e.g., boundary faces,
  // or faces associated with a specified region). This modifies the number
  // of output cells, and the associated cell data.
  if (this->OutputStyle != OUTPUT_STYLE_DEFAULT)
  {
    using SelectDispatch = vtkArrayDispatch::DispatchByValueType<vtkArrayDispatch::AllTypes>;
    SelectWorker selectWorker;
    SelectDispatch::Execute(output->GetCellData()->GetArray("BoundaryLabels"), selectWorker, output,
      this->OutputStyle, this, cellSize);
    vtkLog(TRACE, "Selected: " << output->GetNumberOfCells() << " cells");
  }

  // Flush the cache if caching is disabled.
  if (!this->DataCaching)
  {
    this->GeometryCache = nullptr;
    this->StencilsCache = nullptr;
  }

  return 1;
}

//------------------------------------------------------------------------------
bool vtkSurfaceNets3D::IsCacheEmpty()
{
  return (!this->StencilsCache || this->GeometryCache->GetNumberOfPoints() < 1);
}

//------------------------------------------------------------------------------
void vtkSurfaceNets3D::CacheData(vtkPolyData* pd, vtkCellArray* stencils)
{
  if (this->DataCaching)
  {
    this->GeometryCache->CopyStructure(pd);
    this->GeometryCache->GetCellData()->PassData(pd->GetCellData());

    this->StencilsCache = stencils;
  }
}

//------------------------------------------------------------------------------
int vtkSurfaceNets3D::FillInputPortInformation(int, vtkInformation* info)
{
  info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkImageData");
  return 1;
}

//------------------------------------------------------------------------------
void vtkSurfaceNets3D::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  this->Labels->PrintSelf(os, indent.GetNextIndent());

  os << indent << "Background Label: " << this->BackgroundLabel << endl;
  os << indent << "Array Component: " << this->ArrayComponent << endl;
  os << indent << "Output Mesh Type: " << this->OutputMeshType << endl;

  os << indent << "Smoothing: " << (this->Smoothing ? "On\n" : "Off\n");
  os << indent
     << "Optimized Smoothing Stencils: " << (this->OptimizedSmoothingStencils ? "On\n" : "Off\n");
  os << indent << "Smoother: " << this->Smoother.Get() << endl;
  os << indent << "Automatic Smoothing Constraints: "
     << (this->AutomaticSmoothingConstraints ? "On\n" : "Off\n");
  os << indent << "ConstraintScale: " << this->ConstraintScale << endl;

  os << indent << "Output Style: " << this->OutputStyle << endl;
  os << indent << "Number of Selected Labels: " << this->SelectedLabels.size() << endl;

  os << indent << "Triangulation Strategy: " << this->TriangulationStrategy << endl;

  os << indent << "Data Caching: " << (this->DataCaching ? "On\n" : "Off\n");
}
VTK_ABI_NAMESPACE_END
