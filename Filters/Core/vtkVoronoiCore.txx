// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkVoronoiCore.h"

#ifndef vtkVoronoiCore_txx
#define vtkVoronoiCore_txx

VTK_ABI_NAMESPACE_BEGIN

//----------------------------------------------------------------------------
void vtkVoronoiAdjacencyGraph::
Initialize(vtkIdType numWheels, vtkIdType numSpokes)
{
  // Cap off the wheels offsets array.
  this->Wheels[numWheels] = numSpokes;

  // Now copy the spokes from local thread data to the global
  // spokes array.
  this->Spokes.resize(numSpokes);
}

//----------------------------------------------------------------------------
const bool vtkVoronoiAdjacencyGraph::
IsValidSpoke(vtkIdType ptId0, vtkIdType ptId1)
{
  vtkIdType numSpokes = this->GetNumberOfSpokes(ptId0);
  vtkVoronoiSpoke* spokes = &(this->Spokes[this->Wheels[ptId0]]);

  for (vtkIdType i = 0; i < numSpokes; ++i, ++spokes)
  {
    if (spokes->NeiId == ptId1)
    {
      return true;
    }
  } // for all spokes in this wheel
  return false;
}

//----------------------------------------------------------------------------
const vtkIdType vtkVoronoiAdjacencyGraph::
GetNumberOfSpokes(vtkIdType ptId)
{
  return (this->Wheels[ptId + 1] - this->Wheels[ptId]);
}

//----------------------------------------------------------------------------
vtkVoronoiSpoke* vtkVoronoiAdjacencyGraph::
GetSpokes(vtkIdType ptId, vtkIdType& numSpokes)
{
  numSpokes = (this->Wheels[ptId + 1] - this->Wheels[ptId]);
  return (this->Spokes.data() + this->Wheels[ptId]);
}

//----------------------------------------------------------------------------
void vtkVoronoiAdjacencyGraph::
CountFaces(const vtkVoronoiSpoke* spokes, int numSpokes,
           int& numDomainBoundaryFaces, int& numRegionBoundaryFaces,
           int& numForwardFaces)
{
  numDomainBoundaryFaces = 0;
  numRegionBoundaryFaces = 0;
  numForwardFaces = 0;
  for (int i = 0; i < numSpokes; ++i)
  {
    if ((spokes[i].Classification & vtkSpokeClassification::DOMAIN_BOUNDARY))
    {
      numDomainBoundaryFaces++;
    }
    else if ((spokes[i].Classification & vtkSpokeClassification::FORWARD_SPOKE))
    {
      if ((spokes[i].Classification & vtkSpokeClassification::REGION_BOUNDARY))
      {
        numRegionBoundaryFaces++;
      }
      else
      {
        numForwardFaces++;
      }
    } // if forward spoke
  }   // for all spokes. Note backward spokes and invalid spokes ommitted
} // CountFaces

//----------------------------------------------------------------------------
bool vtkVoronoiAdjacencyGraph::
IsValid()
{
  return true;

// struct ValidateAdjacencyGraph
// {
//   const vtkVoronoiWheelsType& Wheels;

//   vtkIdType NumNonBidirectional;
//   vtkIdType NumSingletons;
//   bool AllValid;

//   ValidateAdjacencyGraph(vtkVoronoiWheelsType& wheels, vtkIntArray *regionIds)
//     : Wheels(wheels)
//     , NumNonBidirectional(0)
//     , NumSingletons(0)
//     , AllValid(false)
//   {
//   }

//   // Keep track whether threads are non-degenerate.
//   vtkSMPThreadLocal<vtkIdType> NonBidirectional;
//   vtkSMPThreadLocal<vtkIdType> Singletons;
//   vtkSMPThreadLocal<unsigned char> ThreadAllValid;

//   // Determine whether a spoke is used by both wheels. Proper edges must
//   // be bidirectional and not extend into the boundary. Singleton edges are
//   // problematic as well (when building loops later).
//   bool IsBiDirectional(vtkIdType wheelId, vtkVoronoiWheel& neighborWheel)
//   {
//     Spoke* spoke = neighborWheel.Spokes;
//     for (int i = 0; i < neighborWheel.NumSpokes; ++i, ++spoke)
//     {
//       if (spoke->NeiId == wheelId)
//       {
//         return true;
//       }
//     }
//     return false;
//   }

//   void Initialize()
//   {
//     this->NonBidirectional.Local() = 0;
//     this->Singletons.Local() = 0;
//     this->ThreadAllValid.Local() = 1;
//   }

//   void operator()(vtkIdType wheelId, vtkIdType endWheelId)
//   {
//     int spokeNum;
//     Wheel wheel(this->Wheels), neighborWheel(this->Wheels);
//     Spoke* spoke;
//     vtkIntArray *regionIds = this->VC->RegionIds;

//     for (; wheelId < endWheelId; ++wheelId)
//     {
//       wheel.Initialize(wheelId);
//       spoke = wheel.Spokes;
//       for (spokeNum = 0; spokeNum < wheel.NumSpokes; ++spokeNum, ++spoke)
//       {
//         // Make sure to visit this spoke only once when (v0<v1). Also take
//         // into account region ids: those marked background are not
//         // evaluated since they do produce a hull (and hence spokes).
//         if (wheelId < spoke->NeiId &&
//             (!regionIds || regionIds->GetValue(spoke->NeiId) >= 0))
//         {
//           neighborWheel.Initialize(this->VC, spoke->NeiId);
//           // Check for unidirectional degeneracy or singleton edge.
//           if (!this->IsBiDirectional(wheelId, neighborWheel))
//           { // Bidirectional connected if (v0->v1) and (v1->v0)
//             this->NonBidirectional.Local()++;
//             this->ThreadAllValid.Local() = 0;
//           }
//           else if (wheel.NumSpokes == 1 || neighborWheel.NumSpokes == 1)
//           {
//             this->Singletons.Local()++;
//             this->ThreadAllValid.Local() = 0;
//           }
//         } // process valid edge only once
//       }   // over all spokes for this wheel
//     }     // for all wheels
//   }

//   // Roll up validation
//   void Reduce()
//   {
//     this->AllValid = 1;
//     for (auto& localValid : this->ThreadAllValid)
//     {
//       if (localValid == 0)
//       {
//         this->AllValid = 0;
//         break;
//       }
//     }

//     this->NumNonBidirectional = 0;
//     for (auto& localNonBi : this->NonBidirectional)
//     {
//       this->NumNonBidirectional += localNonBi;
//     }

//     this->NumSingletons = 0;
//     for (auto& localSingletons : this->Singletons)
//     {
//       this->NumSingletons += localSingletons;
//     }
//   }

//   static void Execute(VCore* vc)
//   {
//     ValidateAdjacencyGraph validate(vc);
//     vtkSMPTools::For(0, vc->NPts, validate);
//     cout << "All Valid: " << (validate.AllValid ? "True\n" : "False\n");
//     if ( !validate.AllValid )
//     {
//       cout << "Not Bidirectional: " << validate.NumNonBidirectional << "\n";
//       cout << "Num Prunes: " << vc->NumPrunes << "\n";
//     }
//   }

}

//----------------------------------------------------------------------------
// Composite the topological coordinates in preparation for sorting them.
template <class TCompositor, class TMergeTuples>
void TopologicalMerge<TCompositor,TMergeTuples>::
operator()(vtkIdType threadId, vtkIdType endThreadId)
{
  const vtkVoronoiBatchManager& batcher = this->Batcher;
  const TCompositor& compositor = this->Compositor;
  TMergeTuples& mergeTuples = this->MergeTuples;

    /* for (; threadId < endThreadId; ++threadId) */
    /* { */
    /*   // Get the current local thread data. Also get indices into */
    /*   // the local data */
    /*   LocalDataType& localData = *(this->VC->ThreadMap[threadId]); */
    /*   HullVertexType::iterator pItr = localData.LocalPoints.begin(); */
    /*   TopoCoordType::iterator tItr = localData.LocalTuples.begin(); */
    /*   CellConnType::iterator cItr = localData.LocalCellConn.begin(); */

    /*   // Loop over the batches that the current thread processed earlier. The batches */
    /*   // are ordered and consistent with the local data. */
    /*   for (auto& batchInfo : localData.LocalBatches) */
    /*   { */
    /*     vtkIdType ptId, endPtId; */
    /*     vtkIdType numBatchPts = batcher.GetBatchItemRange(batchInfo.Id, ptId, endPtId); */
    /*     for (; ptId < endPtId; ++ptId) // produce tuples for this batch */
    /*     { */
    /*       vtkIdType numPts = (info[ptId + 1].NumPts - info[ptId].NumPts); */
    /*       if (numPts > 0) // process if tuples were produced by this point generator */
    /*       { */
    /*         vtkIdType startPtId = info[ptId].NumPts; */
    /*         vtkIdType pId = startPtId; */
    /*         for (int i = 0; i < numPts; ++i, ++pId, ++tItr) */
    /*         { */
    /*           mergeTuples[pId].Ids = tItr->Ids; // composite 4-tuple */
    /*           mergeTuples[pId].HullVId = pId;   // assign a global, unmerged point id */
    /*         } */
    /*       } */
    /*     } // for all points in this batch */
    /*   }   // for all batches */
    /* }     // for all threads */
  }

//----------------------------------------------------------------------------
// Now create the point renumbering map. It maps from the hull vertices
// (which are disconnected and coincident) to the topologically merged
// output points.
template <class TCompositor, class TMergeTuples>
void TopologicalMerge<TCompositor,TMergeTuples>::
Reduce()
{
    /* // Make sure there is data */
    /* MergeTupleType& mergeTuples = this->VC->MergeTuples; */
    /* if (mergeTuples.size() <= 0) */
    /* { */
    /*   return; */
    /* } */

    /* // First we sort the tuples. This will create groups of 4-tuples with */
    /* // the same tuple values. Each group is assigned an id (using a prefix */
    /* // sum) to create the final point map. */
    /* vtkSMPTools::Sort(mergeTuples.begin(), mergeTuples.end()); */

    /* // Count the number of merged points. Merged points have the same */
    /* // hull vertex tuple ids. */
    /* vtkIdType numMergedPts = 1; */
    /* MergeTuple currentMT = mergeTuples[0]; */
    /* for (vtkIdType i = 1; i < mergeTuples.size(); ++i) */
    /* { */
    /*   if (currentMT != mergeTuples[i]) */
    /*   { */
    /*     numMergedPts++; */
    /*     currentMT = mergeTuples[i]; */
    /*   } */
    /* } // for all hull vertex merge tuples */

    /* // Update the total number of points in the output. */
    /* this->VC->NumMergedPts = numMergedPts; */

    /* // Allocate merge map, and populate it with the merged point ids. */
    /* MergeMapType& mergeMap = this->VC->MergeMap; */
    /* mergeMap.resize(mergeTuples.size()); */

    /* // Traverse the hull vertex tuples again and record the merged point */
    /* // id of each tuple. */
    /* vtkIdType currentMergeId = 0; */
    /* currentMT = mergeTuples[0]; */
    /* for (vtkIdType i = 0; i < mergeTuples.size(); ++i) */
    /* { */
    /*   if (currentMT != mergeTuples[i]) */
    /*   { */
    /*     ++currentMergeId; */
    /*     currentMT = mergeTuples[i]; */
    /*   } */
    /*   mergeMap[mergeTuples[i].HullVId] = currentMergeId; */
    /* } // for all hull vertex merge tuples */
}   // Reduce


VTK_ABI_NAMESPACE_END
#endif
