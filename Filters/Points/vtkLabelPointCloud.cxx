// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkLabelPointCloud.h"

#include "vtkArrayDispatch.h"
#include "vtkInformation.h"
#include "vtkInformationVector.h"
#include "vtkIntArray.h"
#include "vtkObjectFactory.h"
#include "vtkPointData.h"
#include "vtkPointSet.h"
#include "vtkPoints.h"
#include "vtkSMPTools.h"
#include "vtkStreamingDemandDrivenPipeline.h"

VTK_ABI_NAMESPACE_BEGIN
vtkStandardNewMacro(vtkLabelPointCloud);

namespace // anonymous
{
// Dispatch some methods: use a fast path on real (float,double) data.
using vtkArrayDispatch::Reals;

struct LabelWorker
{
  template <typename InScalars>
  void operator()(InScalars* scalars, vtkIdType numLabels, int* labels, int outsideLabel,
                  MapRangeTuples& rangeTuples)
  {
    const auto iscalars = vtk::DataArrayTupleRange(scalars);

    // Fill the data array.
    vtkSMPTools::For(0,numLabels, [&](vtkIdType id, vtkIdType endId)
    {
      for (; id < endId; ++id)
      {
        const auto val = iscalars[id];

        bool isInRange = false;
        for ( const auto& r : rangeTuples )
        {
          if ( r.InRange(val[0]) )
          {
            labels[id] = r.Label;
            isInRange = true;
            break;
          }
        }
        if ( ! isInRange )
        {
          labels[id] = outsideLabel;
        }
      } // for all points in this batch
    }); // end lambda
  }
};

// This is used to map non-integral labels into int label (scalar) values.
// Note for now that while it is threaded, is does not use a more efficient
// dispatch mechanism - this map scalar feature is not used heavily and at
// this time not worth the template bloat.
struct ScalarMap
{
  static vtkSmartPointer<vtkIntArray>
  Execute(vtkDataArray* rids, int outsideLabel, MapRangeTuples& rangeTuples)
  {
    // Instantiate a new labels array
    vtkNew<vtkIntArray> labels;
    vtkIdType numLabels =  rids->GetNumberOfTuples();
    labels->SetNumberOfTuples(numLabels);
    labels->SetName("Labeled Points");
    int* l = labels->GetPointer(0);

    using LabelDispatch = vtkArrayDispatch::DispatchByValueType<Reals>;
    LabelWorker labelWorker;

    if (!LabelDispatch::Execute(rids, labelWorker, numLabels, l, outsideLabel, rangeTuples))
    { // fallback to slowpath
      labelWorker(rids, numLabels, l, outsideLabel, rangeTuples);
    }

    return labels;
  }
};

} // anonymous namespace

//------------------------------------------------------------------------------
vtkLabelPointCloud::vtkLabelPointCloud()
{
  this->OutsideLabel = (-100);

  // by default process active point scalars
  this->SetInputArrayToProcess(
    0, 0, 0, vtkDataObject::FIELD_ASSOCIATION_POINTS, vtkDataSetAttributes::SCALARS);
}

//------------------------------------------------------------------------------
vtkLabelPointCloud::~vtkLabelPointCloud() = default;

//------------------------------------------------------------------------------
void vtkLabelPointCloud::
AddInsideLabel(double minRange, double maxRange, unsigned int labelValue)
{
  if ( minRange > maxRange )
  {
    std::swap(minRange,maxRange);
  }
  this->RangeTuples.emplace_back(minRange,maxRange,labelValue);
}

//------------------------------------------------------------------------------
int vtkLabelPointCloud::RequestData(vtkInformation* vtkNotUsed(request),
  vtkInformationVector** inputVector, vtkInformationVector* outputVector)
{
  // get the info objects
  vtkInformation* inInfo = inputVector[0]->GetInformationObject(0);
  vtkInformation* outInfo = outputVector->GetInformationObject(0);

  // get the input and output
  vtkPointSet* input = vtkPointSet::SafeDownCast(inInfo->Get(vtkDataObject::DATA_OBJECT()));
  vtkPointSet* output = vtkPointSet::SafeDownCast(outInfo->Get(vtkDataObject::DATA_OBJECT()));

  // Pass all the attribute data through
  output->ShallowCopy(input);

  // Obtain information from the input
  vtkDataArray* scalars = this->GetInputArrayToProcess(0, inputVector);
  vtkIdType numPts;
  if ( !scalars || (numPts=scalars->GetNumberOfTuples()) < 1 )
  {
    vtkErrorMacro("Scalars are required for labeling");
    return 1;
  }

  // Create a label / region array
  vtkSmartPointer<vtkIntArray> labels;
  labels = ScalarMap::Execute(scalars,this->OutsideLabel,this->RangeTuples);

  // add it to the output
  output->GetPointData()->SetScalars(labels);

  return 1;
}

//------------------------------------------------------------------------------
int vtkLabelPointCloud::FillInputPortInformation(int, vtkInformation* info)
{
  info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkPointSet");
  return 1;
}

//------------------------------------------------------------------------------
void vtkLabelPointCloud::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  os << indent << "Outside label: " << this->OutsideLabel << "\n";
  os << indent << "Number of Inside Labels: " << this->RangeTuples.size() << "\n";

}
VTK_ABI_NAMESPACE_END
