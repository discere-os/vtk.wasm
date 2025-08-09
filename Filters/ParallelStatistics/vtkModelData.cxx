// SPDX-FileCopyrightText: Copyright (c) Kitware Inc.
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkModelData.h"

#include "vtkAlgorithm.h"
#include "vtkCellData.h"
#include "vtkCellGrid.h"
#include "vtkCompositeDataSet.h"
#include "vtkDataArray.h"
#include "vtkDataAssembly.h"
#include "vtkDataAssemblyVisitor.h"
#include "vtkDataObject.h"
#include "vtkDataObjectCollection.h"
// #include "vtkDataObjectTreeIterator.h"
#include "vtkDataSetAttributes.h"
#include "vtkDemandDrivenPipeline.h"
#include "vtkInformation.h"
#include "vtkInformationIntegerKey.h"
#include "vtkInformationVector.h"
#include "vtkMinimalStandardRandomSequence.h"
#include "vtkMultiBlockDataSet.h"
#include "vtkMultiProcessController.h"
#include "vtkNew.h"
#include "vtkObjectFactory.h"
#include "vtkPartitionedDataSet.h"
#include "vtkPartitionedDataSetCollection.h"
#include "vtkPointData.h"
#include "vtkStatisticsAlgorithm.h"
#include "vtkStatisticsAlgorithmPrivate.h"
#include "vtkStringArray.h"
#include "vtkTable.h"
#include "vtkUniformGridAMR.h"
#include "vtkUnsignedCharArray.h"
#include "vtkVariantArray.h"

#include <set>
#include <sstream>

VTK_ABI_NAMESPACE_BEGIN

class vtkStatisticsAccumulator : public vtkDataAssemblyVisitor
{
public:
  static vtkStatisticsAccumulator* New();
  vtkTypeMacro(vtkStatisticsAccumulator, vtkDataAssemblyVisitor);

  vtkModelData* Self{ nullptr };
  vtkPartitionedDataSetCollection* Data{ nullptr };
  vtkPartitionedDataSetCollection* Model{ nullptr };
  vtkNew<vtkPartitionedDataSetCollection> LocalModel;

  void Visit(int nodeId) override
  {
    if (!this->Self || !this->Model)
    {
      return;
    }
    auto partitionIndices = this->GetAssembly()->GetDataSetIndices(nodeId, /* traverse_subtree */false);
    vtkNew<vtkDataObjectCollection> models;
    for (const auto& partitionIndex : partitionIndices)
    {
      auto* pds = this->Data->GetPartitionedDataSet(partitionIndex);
      if (!pds) { continue; }
      for (unsigned int ii = 0; ii < pds->GetNumberOfPartitions(); ++ii)
      {
        this->LocalModel->Initialize();
        if (this->Self->RequestDataDispatch(pds->GetPartitionAsDataObject(ii), this->LocalModel) == 1)
        {
          // Aggregate into the global model (or, when we support it (TODO), copy into
          // a subtree of the global model that matches the visitor's current location in the input).
          models->RemoveAllItems();
          models->AddItem(this->LocalModel);
          this->Self->GetStatisticsAlgorithm()->Aggregate(models, this->Model);
        }
      }
    }
  }
};

vtkStandardNewMacro(vtkStatisticsAccumulator);
vtkStandardNewMacro(vtkModelData);
vtkCxxSetObjectMacro(vtkModelData, Controller, vtkMultiProcessController);
vtkCxxSetObjectMacro(vtkModelData, StatisticsAlgorithm, vtkStatisticsAlgorithm);

vtkModelData::vtkModelData()
{
  this->P = new vtkStatisticsAlgorithmPrivate;
  this->AttributeMode = vtkDataObject::POINT;
  this->TrainingFraction = 0.1;
  this->SetNumberOfInputPorts(1);  // data to model
  this->SetNumberOfOutputPorts(1); // model of data
  this->Controller = nullptr;
  this->SetController(vtkMultiProcessController::GetGlobalController());
  this->StatisticsAlgorithm = nullptr;
}

vtkModelData::~vtkModelData()
{
  this->SetController(nullptr);
  this->SetStatisticsAlgorithm(nullptr);
  delete this->P;
}

void vtkModelData::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "AttributeMode: " << this->AttributeMode << "\n";
  os << indent << "TrainingFraction: " << this->TrainingFraction << "\n";
  os << indent << "Controller:" << (this->Controller ? "\n" : " none\n");
  if (this->Controller)
  {
    vtkIndent i2 = indent.GetNextIndent();
    this->Controller->PrintSelf(os, i2);
  }
}

int vtkModelData::GetNumberOfAttributeArrays()
{
  vtkDataObject* dobj = this->GetInputDataObject(0, 0); // First input is always the leader
  if (!dobj)
  {
    return 0;
  }

  if (auto* cellGrid = vtkCellGrid::SafeDownCast(dobj))
  {
    return static_cast<int>(cellGrid->GetUnorderedCellAttributeIds().size());
  }

  vtkFieldData* fdata = dobj->GetAttributesAsFieldData(this->AttributeMode);
  if (!fdata)
  {
    return 0;
  }

  return fdata->GetNumberOfArrays();
}

const char* vtkModelData::GetAttributeArrayName(int n)
{
  vtkDataObject* dobj = this->GetInputDataObject(0, 0); // First input is always the leader
  if (!dobj)
  {
    return nullptr;
  }

  if (auto* cellGrid = vtkCellGrid::SafeDownCast(dobj))
  {
    auto ids = cellGrid->GetUnorderedCellAttributeIds();
    if (n < 0 || n >= ids.size())
    {
      return nullptr;
    }
    auto* cellAtt = cellGrid->GetCellAttributeById(ids[n]);
    return cellAtt ? cellAtt->GetName().Data().c_str() : nullptr;
  }

  vtkFieldData* fdata = dobj->GetAttributesAsFieldData(this->AttributeMode);
  if (!fdata)
  {
    return nullptr;
  }

  int numArrays = fdata->GetNumberOfArrays();
  if (n < 0 || n > numArrays)
  {
    return nullptr;
  }

  vtkAbstractArray* arr = fdata->GetAbstractArray(n);
  if (!arr)
  {
    return nullptr;
  }

  return arr->GetName();
}

int vtkModelData::GetAttributeArrayStatus(const char* arrName)
{
  return this->P->Has(arrName) ? 1 : 0;
}

void vtkModelData::EnableAttributeArray(const char* arrName)
{
  if (arrName)
  {
    if (this->P->SetBufferColumnStatus(arrName, 1))
    {
      this->Modified();
    }
  }
}

void vtkModelData::ClearAttributeArrays()
{
  if (this->P->ResetBuffer())
  {
    this->Modified();
  }
}

int vtkModelData::FillInputPortInformation(int port, vtkInformation* info)
{
  info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkDataObject");
  if (port == 0)
  {
    return 1;
  }
  return 0;
}

#if 0
int vtkModelData::FillOutputPortInformation(int port, vtkInformation* info)
{
  if (port == 0)
  {
    info->Set(vtkDataObject::DATA_TYPE_NAME(), "vtkPartitionedDataSetCollection");
    return 1;
  }
  return 0;
}
#endif // 0

#if 0
int vtkModelData::ProcessRequest(
  vtkInformation* request, vtkInformationVector** input, vtkInformationVector* output)
{
  if (request && request->Has(vtkDemandDrivenPipeline::REQUEST_DATA_OBJECT()))
  {
    return this->RequestDataObject(request, input, output);
  }
  return this->Superclass::ProcessRequest(request, input, output);
}

int vtkModelData::RequestDataObject(
  vtkInformation* vtkNotUsed(request), vtkInformationVector** input, vtkInformationVector* output)
{
  // Input 0: Data for learning/assessment.
  // If this is composite data, both outputs must be composite datasets with the same structure.
  vtkInformation* iinfo = input[0]->GetInformationObject(0);
  vtkDataObject* inData = iinfo->Get(vtkDataObject::DATA_OBJECT());
  vtkCompositeDataSet* inDataComp = vtkCompositeDataSet::SafeDownCast(inData);

  // Output 0: Model
  // The output model type must be a multiblock dataset
  vtkInformation* oinfom = output->GetInformationObject(0);
  vtkDataObject* ouModel = oinfom->Get(vtkDataObject::DATA_OBJECT());

  if (inDataComp)
  {
    vtkMultiBlockDataSet* mbModel = vtkMultiBlockDataSet::SafeDownCast(ouModel);
    if (!mbModel)
    {
      mbModel = vtkMultiBlockDataSet::New();
      oinfom->Set(vtkDataObject::DATA_OBJECT(), mbModel);
      oinfom->Set(vtkDataObject::DATA_EXTENT_TYPE(), mbModel->GetExtentType());
      mbModel->FastDelete();
    }
  }
  else
  {
    if (!ouModel || !ouModel->IsA("vtkMultiBlockDataSet"))
    {
      vtkMultiBlockDataSet* modelObj = vtkMultiBlockDataSet::New();
      oinfom->Set(vtkDataObject::DATA_OBJECT(), modelObj);
      oinfom->Set(vtkDataObject::DATA_EXTENT_TYPE(), modelObj->GetExtentType());
      modelObj->FastDelete();
    }
  }

  // Output 1: Assessed data
  // The assessed data output will always be a shallow copy of the input data.
  vtkInformation* oinfod = output->GetInformationObject(1);
  vtkDataObject* ouData = oinfod->Get(vtkDataObject::DATA_OBJECT());

  if (!ouData || !ouData->IsA(inData->GetClassName()))
  {
    ouData = inData->NewInstance();
    oinfod->Set(vtkDataObject::DATA_OBJECT(), ouData);
    // oinfod->Set( vtkDataObject::DATA_EXTENT_TYPE(), ouData->GetExtentType() );
    ouData->FastDelete();
    this->GetOutputPortInformation(1)->Set(
      vtkDataObject::DATA_EXTENT_TYPE(), ouData->GetExtentType());
  }
  return 1;
}
#endif // 0

int vtkModelData::RequestData(
  vtkInformation* vtkNotUsed(request), vtkInformationVector** input, vtkInformationVector* output)
{
  vtkDataObject* dataObjIn = vtkDataObject::GetData(input[0], 0);
  if (!dataObjIn)
  {
    // Silently ignore missing data.
    return 1;
  }

  if (this->P->Buffer.empty())
  {
    // Silently ignore empty requests.
    return 1;
  }

  // Get output model data and sci-viz data.
  auto* modelObjOu = vtkPartitionedDataSetCollection::GetData(output, 0);
  if (!modelObjOu)
  {
    // Silently ignore missing data.
    return 1;
  }

  // Copy requests for variables into the child statistics algorithm.
  this->StatisticsAlgorithm->CopyRequests(this->P);

  // TODO: Perform a "pre-run" stage to compute total number of samples across
  //       all blocks in all partitions on all ranks? If so, We should then
  //       have a target sample size on a per-leaf basis. This stage is only
  //       needed if users are allowed to specify a fixed sample size rather
  //       than a training fraction.

  int stat = this->RequestDataDispatch(dataObjIn, modelObjOu);

  // TODO: The RequestDataDispatch() above should require no communication and do
  //       all the local model aggregation possible. The remaining global model(s)
  //       then need to be collectively aggregated (in pairs with at most one rank
  //       not participating). The final model(s) should then be broadcast from
  //       rank 0 to all ranks so model assessment can occur in parallel for
  //       downstream filters.
  return stat;
}

int vtkModelData::RequestDataDispatch(vtkDataObject* dataObject, vtkPartitionedDataSetCollection* model)
{
  // Either we have a composite input dataset or a single data object of interest.
  vtkCompositeDataSet* compDataObjIn = vtkCompositeDataSet::SafeDownCast(dataObject);
  if (compDataObjIn)
  {
    // We handle two cases for now: vtkPartitionedDataSetCollection and vtkPartitionedData.
    // For the case of vtkPartitionedDataSetCollection, we require either a
    // vtkDataAssembly or (for vtkUniformGridAMR) vtkAMRMetaData.
    // In either case, we construct either a single model from all matching leaf data
    // or a model per entry of the vtkDataAssembly/vtkAMRMetaData tree.
    if (auto* amr = vtkUniformGridAMR::SafeDownCast(compDataObjIn))
    {
      return this->RequestDataAMR(amr, model);
    }
    else if (auto* pd = vtkPartitionedDataSet::SafeDownCast(compDataObjIn))
    {
      return this->RequestDataPD(pd, model);
    }
    // If given a multi-block dataset, this will error out:
    return this->RequestDataPDC(vtkPartitionedDataSetCollection::SafeDownCast(compDataObjIn), model);
  }
  else
  {
    // We handle several cases: vtkDataSet, vtkCellGrid, vtkGraph, and vtkTable.
    // However, these are all handled with two code paths: one for vtkCellGrid and
    // one for the remaining (as each can just fetch vtkDataSetAttributes via
    // vtkDataObject::GetAttributes()).
    if (auto* cg = vtkCellGrid::SafeDownCast(dataObject))
    {
      return this->RequestDataCellGrid(cg, model);
    }
  }
  return this->RequestDataPlain(dataObject, model);
}

int vtkModelData::RequestDataAMR(vtkUniformGridAMR* amr, vtkPartitionedDataSetCollection* model)
{
  std::cerr << "TODO: Model uniform-grid AMR data.\n";
  return 1;
}

int vtkModelData::RequestDataPD(vtkPartitionedDataSet* pd, vtkPartitionedDataSetCollection* model)
{
  std::cerr << "TODO: Model a partitioned dataset.\n";
  return 1;
}

int vtkModelData::RequestDataPDC(vtkPartitionedDataSetCollection* pdc, vtkPartitionedDataSetCollection* model)
{
  // Note: because a PDC may never contain another PDC, we know the
  // accumulator – which calls RequestDataDispatch() on its assembly
  // nodes – will never recurse.
  vtkNew<vtkStatisticsAccumulator> accumulator;
  accumulator->Model = model;
  accumulator->Data = pdc;
  accumulator->Self = this;
  if (auto* assy = pdc->GetDataAssembly())
  {
    // The visitor will invoke this->StatisticsAlgorithm on data
    // from each node, placing its result into a local model.
    // Then it aggregates/inserts the local model into the \a model
    // this method was passed.
    assy->Visit(accumulator);
  }

  return 1;
}

int vtkModelData::RequestDataCellGrid(vtkCellGrid* cellGrid, vtkPartitionedDataSetCollection* model)
{
  std::cerr << "TODO: Model a cell grid.\n";
  return 1;
}

int vtkModelData::RequestDataPlain(vtkDataObject* dataObject, vtkPartitionedDataSetCollection* model)
{
  auto* fieldArrays = dataObject->GetAttributes(this->AttributeMode);
  auto dataTable = vtkSmartPointer<vtkTable>::New();
  vtkSmartPointer<vtkTable> trainingTable = dataTable;
  this->PrepareFullDataTable(dataTable, fieldArrays);
  if (this->TrainingFraction < 1.0)
  {
    trainingTable = vtkSmartPointer<vtkTable>::New();
    this->PrepareTrainingTable(trainingTable, dataTable,
      this->GetNumberOfObservationsForTraining(fieldArrays->GetNumberOfTuples()));
  }
  this->StatisticsAlgorithm->SetInputDataObject(vtkStatisticsAlgorithm::INPUT_DATA, trainingTable);
  this->StatisticsAlgorithm->LearnOptionOn();
  this->StatisticsAlgorithm->DeriveOptionOn();
  this->StatisticsAlgorithm->AssessOptionOff();
  this->StatisticsAlgorithm->TestOptionOff();
  this->StatisticsAlgorithm->Update();

  // Copy the model to our output.
  model->ShallowCopy(
    this->StatisticsAlgorithm->GetOutputDataObject(vtkStatisticsAlgorithm::OUTPUT_MODEL));

  return 1;
}

int vtkModelData::PrepareFullDataTable(vtkTable* inTable, vtkFieldData* dataAttrIn)
{
  for (auto colIt = this->P->Buffer.begin(); colIt != this->P->Buffer.end(); ++colIt)
  {
    vtkAbstractArray* arr = dataAttrIn->GetAbstractArray(colIt->c_str());
    if (arr)
    {
      vtkIdType ntup = arr->GetNumberOfTuples();
      int ncomp = arr->GetNumberOfComponents();
      if (ncomp > 1)
      {
        // Create a column in the table for each component of non-scalar arrays requested.
        // FIXME: Should we add a "norm" column when arr is a vtkDataArray? It would make sense.
        std::vector<vtkAbstractArray*> comps;
        const char* compName;

        // Check component names can be used
        std::set<std::string> compCheckSet;
        bool useCompNames = true;
        for (int i = 0; i < ncomp; ++i)
        {
          compName = arr->GetComponentName(i);
          if (!compName || compCheckSet.count(compName) > 0)
          {
            useCompNames = false;
            break;
          }
          compCheckSet.emplace(compName);
        }

        for (int i = 0; i < ncomp; ++i)
        {
          std::ostringstream os;
          compName = arr->GetComponentName(i);
          os << arr->GetName() << "_";
          useCompNames ? os << compName : os << i;

          vtkAbstractArray* arrCol = vtkAbstractArray::CreateArray(arr->GetDataType());
          arrCol->SetName(os.str().c_str());
          arrCol->SetNumberOfComponents(1);
          arrCol->SetNumberOfTuples(ntup);
          comps.push_back(arrCol);
          inTable->AddColumn(arrCol);
          arrCol->FastDelete();
        }
        vtkIdType vidx = 0;
        vtkDataArray* darr = vtkDataArray::SafeDownCast(arr);
        vtkStringArray* sarr = vtkStringArray::SafeDownCast(arr);
        if (darr)
        {
          for (int i = 0; i < ncomp; ++i)
          {
            vtkDataArray::SafeDownCast(comps[i])->CopyComponent(0, darr, i);
          }
        }
        else if (sarr)
        {
          std::vector<vtkStringArray*> scomps;
          for (int i = 0; i < ncomp; ++i, ++vidx)
          {
            scomps[i] = vtkStringArray::SafeDownCast(comps[i]);
          }
          for (vtkIdType j = 0; j < ntup; ++j)
          {
            for (int i = 0; i < ncomp; ++i, ++vidx)
            {
              scomps[i]->SetValue(j, sarr->GetValue(vidx));
            }
          }
        }
        else
        {
          // Inefficient, but works for any array type.
          for (vtkIdType j = 0; j < ntup; ++j)
          {
            for (int i = 0; i < ncomp; ++i, ++vidx)
            {
              comps[i]->InsertVariantValue(j, arr->GetVariantValue(vidx));
            }
          }
        }
      }
      else
      {
        inTable->AddColumn(arr);
      }
    }
  }

  // If there's a ghost array in the input, we want it in the table.
  if (vtkUnsignedCharArray* ghosts = dataAttrIn->GetGhostArray())
  {
    inTable->AddColumn(ghosts);
  }

  vtkIdType ncols = inTable->GetNumberOfColumns();
  if (ncols < 1)
  {
    vtkWarningMacro("Every requested array wasn't a scalar or wasn't present.");
    return -1;
  }

  return 1;
}

int vtkModelData::PrepareTrainingTable(
  vtkTable* trainingTable, vtkTable* fullDataTable, vtkIdType M)
{
  // FIXME: this should eventually eliminate duplicate points as well as subsample...
  //        but will require the original ugrid/polydata/graph.

  vtkUnsignedCharArray* ghosts = fullDataTable->GetRowData()->GetGhostArray();

  std::set<vtkIdType> trainRows;
  vtkIdType N = fullDataTable->GetNumberOfRows();
  double frac = static_cast<double>(M) / static_cast<double>(N);
  vtkNew<vtkMinimalStandardRandomSequence> rand;
  for (vtkIdType i = 0; i < N; ++i)
  {
    if (ghosts && ghosts->GetValue(i))
    {
      continue;
    }
    rand->Next();
    if (rand->GetValue() < frac)
    {
      trainRows.insert(i);
    }
  }
  // Now add or subtract entries as required.
  N = N - 1;
  while (static_cast<vtkIdType>(trainRows.size()) > M)
  {
    rand->Next();
    vtkIdType rec = static_cast<vtkIdType>(rand->GetRangeValue(0, N));
    trainRows.erase(rec);
  }
  while (static_cast<vtkIdType>(trainRows.size()) < M)
  {
    rand->Next();
    vtkIdType rec = static_cast<vtkIdType>(rand->GetRangeValue(0, N));
    if (!ghosts || !ghosts->GetValue(rec))
    {
      trainRows.insert(rec);
    }
  }
  // Finally, copy the subset into the training table
  trainingTable->Initialize();
  for (int i = 0; i < fullDataTable->GetNumberOfColumns(); ++i)
  {
    vtkAbstractArray* srcCol = fullDataTable->GetColumn(i);
    vtkAbstractArray* dstCol = vtkAbstractArray::CreateArray(srcCol->GetDataType());
    dstCol->SetName(srcCol->GetName());
    trainingTable->AddColumn(dstCol);
    dstCol->FastDelete();
  }
  trainingTable->SetNumberOfRows(M);
  vtkNew<vtkVariantArray> row;
  vtkIdType dstRow = 0;
  for (std::set<vtkIdType>::iterator it = trainRows.begin(); it != trainRows.end(); ++it, ++dstRow)
  {
    fullDataTable->GetRow(*it, row);
    trainingTable->SetRow(dstRow, row);
  }
  return 1;
}

vtkIdType vtkModelData::GetNumberOfObservationsForTraining(vtkIdType N)
{
  vtkIdType M = static_cast<vtkIdType>(N * this->TrainingFraction);
  return M < 100 ? (N < 100 ? N : 100) : M;
}

void vtkModelData::ShallowCopy(vtkDataObject* out, vtkDataObject* in)
{
  out->ShallowCopy(in);
  vtkCompositeDataSet* cdIn = vtkCompositeDataSet::SafeDownCast(in);
  vtkCompositeDataSet* cdOut = vtkCompositeDataSet::SafeDownCast(out);
  if (cdIn == nullptr || cdOut == nullptr)
  {
    return;
  }

  // this is needed since vtkCompositeDataSet::ShallowCopy() doesn't clone
  // leaf nodes, but simply passes them through.
  vtkSmartPointer<vtkCompositeDataIterator> iterOut;
  iterOut.TakeReference(cdOut->NewIterator());
  for (iterOut->InitTraversal(); !iterOut->IsDoneWithTraversal(); iterOut->GoToNextItem())
  {
    vtkSmartPointer<vtkDataObject> curDO = iterOut->GetCurrentDataObject();
    if (vtkCompositeDataSet::SafeDownCast(curDO) == nullptr && curDO != nullptr)
    {
      vtkDataObject* clone = curDO->NewInstance();
      clone->ShallowCopy(curDO);
      cdOut->SetDataSet(iterOut, clone);
      clone->FastDelete();
    }
  }
}

VTK_ABI_NAMESPACE_END
