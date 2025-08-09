// SPDX-FileCopyrightText: Copyright (c) Kitware Inc.
// SPDX-FileCopyrightText: Copyright 2025 Sandia Corporation
/**
 * @class   vtkModelData
 * @brief   Statistical modeling of non-tabular data adapted from VTK geometric datasets.
 *
 * This filter computes a statistical model of a dataset.
 * One of its member variables is the statistics algorithm
 * to use when creating the model; this class itself only
 * adapts/subsamples the input data into tables for processing.
 *
 * This class serves as a base class that handles table conversion,
 * interfacing with the array selection in the ParaView user interface,
 * and provides a simplified interface to vtkStatisticsAlgorithm for
 * only the Learn and Derive stages.
 *
 * The output of this filter is always a partitioned dataset collection
 * holding one or more tables representing a statistical model of the
 * input data. In the case that the input is itself a partitioned dataset
 * collection, it may hold a tree of statistcal models in its vtkDataAssembly.
 *
 * This filter should accept any type of vtkDataObject as input, but
 * is especially geared to handle:
 * + vtkDataSet subclasses, both structured and unstructured;
 * + vtkCompositeDataSet subclasses, both structural- (partitioned dataset
 *   collections) and refinement-hierarchies (AMR grids); and
 * + vtkTable (which it will subsample if \a TrainingFraction < 1, but otherwise
 *   just passes the data through).
 * + vtkCellGrid, which – if a responder is registered for the relevant
 *   cell types – are responsible for providing a sample table themselves.
 *
 * This filter does not yet provide an option to weight samples by the
 * measure (volume, area, length) of the cell or point-neighborhood.
 * If you need statistics computed on a weighted basis, you must use other
 * filters to prepare new fields as inputs to this filter.
 *
 * If you run this filter on distributed data, you are responsible for ensuring
 * that the relevant vtkFieldData::GetGhostArray() returns an array with bit 0
 * set for any sample that should be omitted (presumably because it is owned by
 * a remote process or even another partition in the same vtkPartitionedDataSet
 * instance).
 */

#ifndef vtkModelData_h
#define vtkModelData_h

#include "vtkFiltersStatisticsModule.h" //needed for exports
#include "vtkPartitionedDataSetCollectionAlgorithm.h"

VTK_ABI_NAMESPACE_BEGIN

class vtkCompositeDataSet;
class vtkDataObjectToTable;
class vtkFieldData;
class vtkInformationIntegerKey;
class vtkUniformGridAMR;
class vtkPartitionedDataSet;
class vtkCellGrid;
class vtkTable;
class vtkMultiProcessController;
class vtkStatisticsAccumulator;
class vtkStatisticsAlgorithm;
class vtkStatisticsAlgorithmPrivate;

class VTKFILTERSSTATISTICS_EXPORT vtkModelData : public vtkPartitionedDataSetCollectionAlgorithm
{
public:
  static vtkModelData* New();
  vtkTypeMacro(vtkModelData, vtkPartitionedDataSetCollectionAlgorithm);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  ///@{
  /**
   * Set/get the type of field attribute (cell, point, row, …, field)
   *
   * Values for this ivar should be taken from vtkDataObject::AttributeTypes.
   * When processing vtkCellGrid data, this should be set to vtkDataObject::CELL.
   */
  vtkGetMacro(AttributeMode, int);
  vtkSetMacro(AttributeMode, int);
  ///@}

  /**
   * Return the number of columns available for the current value of \a AttributeMode.
   */
  int GetNumberOfAttributeArrays();

  /**
   * Get the name of the \a n-th array ffor the current value of \a AttributeMode.
   */
  const char* GetAttributeArrayName(int n);

  /**
   * Get the status of the specified array (i.e., whether or not it is a column of interest).
   */
  int GetAttributeArrayStatus(const char* arrName);

  ///@{
  /**
   * An alternate interface for preparing a selection of arrays in ParaView.
   */
  void EnableAttributeArray(const char* arrName);
  void ClearAttributeArrays();
  ///@}

  ///@{
  /**
   * Set/get the amount of data to be used for training.
   *
   * When 0.0 < \a TrainingFraction < 1.0, a randomly-sampled
   * subset of the data is used for training.
   * When an assessment is requested, all data (including the training data) is assessed,
   * regardless of the value of TrainingFraction.
   * The default value is 0.1.
   *
   * The random sample of the original dataset (say, of size N) is
   * obtained by choosing N random numbers in [0,1).
   * Any sample where the random number is less than \a TrainingFraction
   * is included in the training data.
   * Samples are then randomly added or removed from the training data
   * until it is the desired size.
   */
  vtkSetClampMacro(TrainingFraction, double, 0.0, 1.0);
  vtkGetMacro(TrainingFraction, double);
  ///@}

  ///@{
  /**
   * Get/Set the multiprocess controller. If no controller is set, single process is assumed.
   */
  virtual void SetController(vtkMultiProcessController*);
  vtkGetObjectMacro(Controller, vtkMultiProcessController);
  ///@}

  ///@{
  /**
   * Get/set the statistics filter used to create a model of the data.
   */
  virtual void SetStatisticsAlgorithm(vtkStatisticsAlgorithm*);
  vtkGetObjectMacro(StatisticsAlgorithm, vtkStatisticsAlgorithm);
  ///@}

  ///@{
  /// Set/get whether to aggregate all the models in a composite dataset or report
  /// a model per tree entry.
  vtkSetMacro(SingleModel, vtkTypeBool);
  vtkGetMacro(SingleModel, vtkTypeBool);
  vtkBooleanMacro(SingleModel, vtkTypeBool);
  ///@}

protected:
  vtkModelData();
  ~vtkModelData() override;

  int FillInputPortInformation(int port, vtkInformation* info) override;
  // int FillOutputPortInformation(int port, vtkInformation* info) override;

#if 0
  int ProcessRequest(
    vtkInformation* request, vtkInformationVector** input, vtkInformationVector* output) override;
  virtual int RequestDataObject(
    vtkInformation* request, vtkInformationVector** input, vtkInformationVector* output);
#endif
  int RequestData(
    vtkInformation* request, vtkInformationVector** input, vtkInformationVector* output) override;

  /// Translate requests from field names to "field_component" names for vector/tensor fields.
  ///
  /// For example, if a field named "velocity" has 3 components, this->P will
  /// contain "velocity" as a request but columnRequests should contain "velocity_0",
  /// "velocity_1", and "velocity_2".
  ///
  /// The user requests are held in this->P; this method updates this->StatisticsAlgorithm
  /// to hold the table-column requests.
  void TranslateRequests(vtkDataObject* data);

  /// Determine the type of \a dataObject and call the matching variant below.
  int RequestDataDispatch(vtkDataObject* dataObject, vtkPartitionedDataSetCollection* model);

  /// Populate \a model with the statistics of a uniform-grid AMR dataset, \a amr.
  int RequestDataAMR(vtkUniformGridAMR* amr, vtkPartitionedDataSetCollection* model);
  /// Populate \a model with the statistics of a partitioned dataset, \ a pd.
  int RequestDataPD(vtkPartitionedDataSet* pd, vtkPartitionedDataSetCollection* model);
  /// Populate \a model with the statistics of a partitioned dataset collection, \ a pdc.
  int RequestDataPDC(vtkPartitionedDataSetCollection* pdc, vtkPartitionedDataSetCollection* model);
  /// Populate \a model with the statistics of a cell-grid, \a cellGrid.
  int RequestDataCellGrid(vtkCellGrid* cellGrid, vtkPartitionedDataSetCollection* model);
  /// Populate \a model with the statistics of a "plain" data object, \a dataObject.
  /// This handles vtkDataSet, vtkGraph, vtkTable, and other data held only in vtkDataSetAttributes.
  int RequestDataPlain(vtkDataObject* dataObject, vtkPartitionedDataSetCollection* model);

  virtual int PrepareFullDataTable(vtkTable* table, vtkFieldData* dataAttrIn);
  virtual int PrepareTrainingTable(
    vtkTable* trainingTable, vtkTable* fullDataTable, vtkIdType numObservations);

  /**
   * Subclasses <b>may</b> (but need not) override this function to guarantee that
   * some minimum number of observations are included in the training data.
   * By default, it returns the maximum of:
   * observations->GetNumberOfRows() * this->TrainingFraction and
   * min( observations->GetNumberOfRows(), 100 ).
   * Thus, it will require the entire set of observations unless there are more than 100.
   * Parameter N is the number of non-ghost observations.
   */
  virtual vtkIdType GetNumberOfObservationsForTraining(vtkIdType N);

  /**
   * A variant of shallow copy that calls vtkDataObject::ShallowCopy() and then
   * for composite datasets, creates clones for each leaf node that then shallow
   * copies the fields and geometry.
   */
  void ShallowCopy(vtkDataObject* out, vtkDataObject* in);

  int AttributeMode;
  double TrainingFraction;
  vtkTypeBool SingleModel;
  vtkStatisticsAlgorithmPrivate* P;
  vtkMultiProcessController* Controller;
  vtkStatisticsAlgorithm* StatisticsAlgorithm;

  friend class vtkStatisticsAccumulator;
private:
  vtkModelData(const vtkModelData&) = delete;
  void operator=(const vtkModelData&) = delete;
};

VTK_ABI_NAMESPACE_END

#endif // vtkModelData_h
