// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkIntArray.h"
#include "vtkPoints.h"
#include "vtkPolyData.h"
#include "vtkSMPThreadLocalObject.h"
#include "vtkSMPTools.h"
#include "vtkStaticPointLocator.h"
#include "vtkTimerLog.h"
#include "vtkVoronoiCore3D.h"

#include <random> // For random number generation

/**
 * This simple test program exercise the Voronoi generation and compositing
 * process.
 */
namespace //begin anonymous namespace
{
  /**
   * Support Voronoi data compositing. This compositor class is responsible
   * for gathering data from each generated hull, which is later combined to
   * form a global output. The empty compositor illustrates the methods that
   * a Voronoi compositor must support, and does not actually gather any
   * information.
   */
  struct vtkEmptyCompositor
  {
    /**
     * Prepare to accumulate compositing information: specify the total number
     * of generating points to be processed.
     */
    void Initialize(vtkIdType numPts) {}
    void Finalize() {}

    /**
     * Thread local data may be needed.
     */
    struct LocalData
    {
      void Initialize(vtkEmptyCompositor& c) {}
      void AddData(vtkVoronoiHull& hull, int numSpokes, const vtkVoronoiSpoke* spokes) {}
    };
  }; // vtkEmptyCompositor

  /**
   * Gather hull points, including topological coordinates, for
   * later compositing.
   */
  struct vtkPointCompositor
  {
    vtkIdType NPts; // The number of point generators
    vtkIdType TotalNumPts; // The total points produced across all hulls.

    // Metadata needed for compositing
    struct CompositeInfo
    {
      // Initially these are "number of.." that are transformed to offsets
      // via a subsequent prefix sum operation.
      vtkIdType NumPts;       // number of points produced
      CompositeInfo() : NumPts(0) {}

      // Operator += provides support for prefix sum. Converts counts
      // to offsets.
      CompositeInfo& operator+=(const CompositeInfo& info)
      {
        this->NumPts += info.NumPts;
        return *this;
      }
    };

    /**
     * This singleton array captures global information necessary for
     * performing the compositing operation. vtkPointCompositeInfo is
     * a required type for performing point merging.
     */
    using vtkCompositeInfo = std::vector<CompositeInfo>;
    vtkCompositeInfo Information;
    /**
     * Prepare to accumulate compositing information: specify the total
     * number of points to be processed. Also configure any singletons such
     * as compositing information.
     */
    void Initialize(vtkIdType numPts)
    {
      this->NPts = numPts;
      this->Information.resize(numPts+1);
    }
    /**
     * After threaded execution, perform final processing from the
     * compositing information. In this case, perform a prefix sum
     * to determine the total number of points.
     */
    void Finalize()
    {
      CompositeInfo info, totalInfo;
      for (vtkIdType id = 0; id < this->NPts; ++id)
      {
        info = this->Information[id];
        this->Information[id] = totalInfo;
        totalInfo += info;
      }
      this->Information[this->NPts] = totalInfo;
      this->TotalNumPts = totalInfo.NumPts;
    }

    /**
     * This is the data extracted from tiles/hulls and accumulated by the thread
     * local data.
     */
    struct LocalData
    {
      vtkCompositeInfo* Info; // singleton enables prefix sum compositing
      vtkVoronoiHullVertexType Points; // coordinates defining the hull vertices
      vtkVoronoiTopoCoords3DType Tuples;  // points represented in topological tuple space
      LocalData()
      {
        this->Points.reserve(1024);
        this->Tuples.reserve(1024);
      }
      void Initialize(vtkPointCompositor& c)
      {
        this->Info = &(c.Information);
      }
      /**
       * This method is called after the Voronoi tile/hull is constructed, so that
       * compositing information can be extracted and recorded.
       */
      void AddData(vtkVoronoiHull& hull, int numSpokes, const vtkVoronoiSpoke* spokes)
      {
        // Generate output only if hull points exist
        if (hull.NumPts <= 0)
        {
          return;
        }

        // Gather information about the points
        (*this->Info)[hull.PtId].NumPts = hull.NumPts;

        // Gather the hull points and associated topological coordinates
        for (const auto& pt : hull.Points)
        {
          if ( pt.Status == Valid )
          {
            this->Points.emplace_back(pt.X);
            this->Tuples.emplace_back(hull.GetFace(pt.Faces[0])->NeiId,
                                      hull.GetFace(pt.Faces[1])->NeiId,
                                      hull.GetFace(pt.Faces[2])->NeiId, hull.PtId);
          } // if valid hull point
        } // for all hull points
      } // AddData()
    };
  }; // vtkPointCompositor

  // Minimal classifier - just records the hull's number of points and faces.
  struct vtkEmptyClassifier
  {
    // Constructor
    vtkEmptyClassifier() {}

    // Initialize
    void Initialize(vtkEmptyClassifier& c) {}

    // Method required by vtkVoronoiCore3D. This vtkEmptyClassifier provides
    // the minimum information needed.
    const vtkVoronoiSpoke* AddAdjacencyInformation(vtkVoronoiHull& hull,
      vtkVoronoiWheelsType& wheels, vtkVoronoiSpokesType& spokes,
      int& numSpokes, int& maxPoints, int& maxFaces)
    {
      wheels[hull.PtId] = hull.NumFaces; // numFaces == numSpokes
      maxPoints = (hull.NumPts > maxPoints ? hull.NumPts : maxPoints);
      maxFaces = (hull.NumFaces > maxFaces ? hull.NumFaces : maxFaces);
      numSpokes = 0;
      return nullptr;
    }

    // All processed points are inside the region.
    bool IsInsideRegion(vtkIdType ptId) {return true;}
  }; // vtkEmptyClassifier

  // Use system <random> - create a simple convenience class. This generates
  // random double values in the range [0,1).
  struct vtkRandom01Range
  {
    std::mt19937 RNG;
    std::uniform_real_distribution<double> Dist;
    vtkRandom01Range()
    {
      this->Dist.param(typename decltype(this->Dist)::param_type(0.0,1.0));
    }
    void Seed(vtkIdType s)
    {
      this->RNG.seed(s);
    }
    double Next()
    {
      return this->Dist(RNG);
    }
  };

  // Generate a set of random points
  // Some default values
  void GenerateRandomPoints(vtkPoints *points)
  {
    vtkIdType npts = points->GetNumberOfPoints();

    // Create random points
    vtkSMPThreadLocal<vtkRandom01Range> LocalGenerator;
    vtkSMPTools::For(0,npts, [&](vtkIdType ptId, vtkIdType endPtId)
    {
      for (; ptId < endPtId; ++ptId)
      {
        auto& localGen = LocalGenerator.Local();
        localGen.Seed(ptId);
        double x = 2.0 * localGen.Next();
        double y = 2.0 * localGen.Next();
        double z = 2.0 * localGen.Next();
        points->SetPoint(ptId,x,y,z);
      }
    }); // end lambda
  }

  // Assign a region id
  void AssignRegion(vtkIntArray *regions, int rid)
  {
    vtkIdType npts = regions->GetNumberOfTuples();
    vtkSMPTools::
      Fill(regions->GetPointer(0), regions->GetPointer(0) + npts, rid);
  }

} // anonymous namespace



int TestVoronoiCore3D(int, char*[])
{
  // Create a set of random points
  int NPts = 1000000;
  int PointsPerBucket = 1;
  unsigned int batchSize = 1000;

  vtkNew<vtkPoints> points;
  points->SetDataTypeToDouble();
  points->SetNumberOfPoints(NPts);
  GenerateRandomPoints(points);

  // Assign all points to a specified region
  vtkNew<vtkIntArray> regions;
  regions->SetName("Point Regions");
  regions->SetNumberOfTuples(NPts);
  AssignRegion(regions,0);

  // Instantiate and execute parallel Voronoi
  vtkIdType maxClips=VTK_INT_MAX;
  double pruneTol=0.00001;
  int maxPoints=0, maxFaces=0;
  int numPrunes=0, numThreads=0;
  vtkIntArray* regionIds=nullptr;
  vtkAlgorithm* filter=nullptr;

  // Build a point locator
  vtkNew<vtkPolyData> polyData;
  polyData->SetPoints(points);

  double time=0;
  vtkNew<vtkTimerLog> timer;

  vtkNew<vtkStaticPointLocator> loc;
  loc->SetDataSet(polyData);
  loc->BuildLocator();
  loc->StaticOn();

  // Computational bounds and the padded bounding box
  double length = polyData->GetLength();
  double padding = 0.001 * length;

  // All this does is process the input points to generate hulls. It is
  // effectively a speed test for Voronoi generation. Spokes are not
  // generated nor classified.
  loc->Modified();
  timer->StartTimer();
  loc->BuildLocator();

  std::unique_ptr<vtkVoronoiCore3D<vtkEmptyCompositor,vtkEmptyClassifier>> voro =
    vtkVoronoiCore3D<vtkEmptyCompositor,vtkEmptyClassifier>::
    Execute(batchSize, loc, points, regions, padding, maxClips,
            filter, false, pruneTol);

  timer->StopTimer();
  time = timer->GetElapsedTime();
  cout << "Elapsed Time (Speed Test): " << time << endl;

  // Some output
  cout << "Num Threads: " << voro->GetNumberOfThreads() << endl;
  cout << "Max Hull Points: " << voro->GetMaxNumberOfHullPoints() << endl;
  cout << "Max Hull Faces: " << voro->GetMaxNumberOfHullFaces() << endl;
  cout << "Num Prunes: " << voro->GetNumberOfHullPrunes() << endl;
  cout << "Num Wheels: " << voro->GetAdjacencyGraph().GetNumberOfWheels() << endl;
  cout << "Num Spokes: " << voro->GetAdjacencyGraph().GetNumberOfSpokes() << endl;
  cout << endl;

  // Check destructor tear down.
  voro.reset();

  // This builds the adjacency graph.
  loc->Modified();
  timer->StartTimer();
  loc->BuildLocator();

  std::unique_ptr<vtkVoronoiCore3D<vtkEmptyCompositor,vtkVoronoiClassifier3D>> voro1 =
    vtkVoronoiCore3D<vtkEmptyCompositor,vtkVoronoiClassifier3D>::
    Execute(batchSize, loc, points, regions, padding, maxClips,
            filter, false, pruneTol);

  // Threaded computation of adjacency graph.
  voro1->Graph.Validate(false);

  timer->StopTimer();
  time = timer->GetElapsedTime();
  cout << "Elapsed Time (Adjacency Graph): " << time << endl;

  // Some output
  cout << "Num Threads: " << voro1->GetNumberOfThreads() << endl;
  cout << "Max Hull Points: " << voro1->GetMaxNumberOfHullPoints() << endl;
  cout << "Max Hull Faces: " << voro1->GetMaxNumberOfHullFaces() << endl;
  cout << "Num Prunes: " << voro1->GetNumberOfHullPrunes() << endl;
  cout << "Num Wheels: " << voro1->GetAdjacencyGraph().GetNumberOfWheels() << endl;
  cout << "Num Spokes: " << voro1->GetAdjacencyGraph().GetNumberOfSpokes() << endl;
  cout << endl;

  // Check destructor tear down.
  voro1.reset();

  // This builds the adjacency graph, and composites hull points, including
  // topologically merging the hull points.
  loc->Modified();
  timer->StartTimer();
  loc->BuildLocator();

  auto voro2 = vtkVoronoiCore3D<vtkPointCompositor,vtkVoronoiClassifier3D>::
    Execute(batchSize, loc, points, regions, padding, maxClips,
            filter, false, pruneTol);

  // Topologically merge the hull points to create a map to transform local point ids
  // into global point ids.
  vtkIdType numMergedPts;
  auto mergeMap = vtkVoronoiCore3D<vtkPointCompositor,vtkVoronoiClassifier3D>::
    TopologicalMerge::Execute(voro2.get(),numMergedPts);

  timer->StopTimer();
  time = timer->GetElapsedTime();
  cout << "Elapsed Time (Merged Hull Points): " << time << endl;

  // Some output
  cout << "Num Threads: " << voro2->GetNumberOfThreads() << endl;
  cout << "Max Hull Points: " << voro2->GetMaxNumberOfHullPoints() << endl;
  cout << "Total hull points: " << voro2->Compositor.TotalNumPts << endl;
  cout << "Total merged points: " << numMergedPts << endl;
  cout << "Max Hull Faces: " << voro2->GetMaxNumberOfHullFaces() << endl;
  cout << "Num Prunes: " << voro2->GetNumberOfHullPrunes() << endl;
  cout << "Num Wheels: " << voro2->GetAdjacencyGraph().GetNumberOfWheels() << endl;
  cout << "Num Spokes: " << voro2->GetAdjacencyGraph().GetNumberOfSpokes() << endl;

  // Check destructor tear down.
  voro2.reset();

  return EXIT_SUCCESS;
}
