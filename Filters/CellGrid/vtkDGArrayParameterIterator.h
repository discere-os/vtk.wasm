// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkDGArrayParameterIterator_h
#define vtkDGArrayParameterIterator_h

#include "vtkSmartPointer.h" // For ivars.
#include "vtkFiltersCellGridModule.h" // For export macro.
#include "vtkDataArray.h"
#include "vtkTypeTraits.h"
#include "vtkDGFixedParameters.h"

VTK_ABI_NAMESPACE_BEGIN

class vtkDGFixedParameters;

/**\brief Iterate over locations to evaluate a cell-grid for one cell-attribute.
  *
  * If \a Attribute requires normalization by a shape-attribute, then you
  * must provide both \a FixedParameters and \a FixedShapeParameters to the
  * constructor (though they may be nullptr).
  */
template<typename CellIdType = vtkTypeUInt64, typename ParameterType = double>
class VTK_ALWAYS_EXPORT vtkDGArrayParameterIterator
{
public:
  /// Construct an iterator with raw pointers to cellIds and parameter values.
  ///
  /// If \a end > \a numTuples, iteration will stop at \a numTuples.
  /// This allows the default (~0) to extend past the end of any possible
  /// number of tuples.
  ///
  /// You can use \a begin and \a end to divide processing among threads
  /// in vtkSMPTools workers.
  vtkDGArrayParameterIterator(
    vtkDGCell* cellType, vtkCellAttribute* attribute,
    vtkTypeUInt64 numTuples, CellIdType* cellIds, ParameterType* params, vtkDGFixedParameters* fp,
    vtkTypeUInt64 begin = 0, vtkTypeUInt64 end = ~0);

  /// Construct an iterator with vtkDataArrays holding cellIds and parameter values.
  ///
  /// If \a end > \a numTuples, iteration will stop at \a numTuples.
  /// This allows the default (~0) to extend past the end of any possible
  /// number of tuples.
  ///
  /// You can use \a begin and \a end to divide processing among threads
  /// in vtkSMPTools workers.
  vtkDGArrayParameterIterator(
    vtkDGCell* cellType, vtkCellAttribute* attribute,
    vtkDataArray* cellIds, vtkDataArray* params, vtkDGFixedParameters* fp,
    vtkTypeUInt64 start = 0, vtkTypeUInt64 numTuples = ~0);

  /// Return true when done traversing the input.
  bool IsDone() const;

  /// Return the index of the current tuple (relative to the the start
  /// of storage (not necessarily relative to \a begin)).
  vtkTypeUInt64 GetIndex() const;

  /// Advance the current index by one if IsDone() is false.
  void Next();

  /// Return the cell ID at the current index.
  vtkTypeUInt64 GetCellId();

  /// Return a pointer to the parameter vector at the current index.
  double* GetParameter();
  std::vector<double>& GetParameterVector();

  vtkDGFixedParameters* GetFixedParameters();

  vtkDGFixedParameters* GetFixedShapeParameters();

protected:
  vtkSmartPointer<vtkDGCell> CellType;
  vtkSmartPointer<vtkCellAttribute> Attribute;
  vtkSmartPointer<vtkDataArray> CellIds;
  vtkSmartPointer<vtkDataArray> Parameters;
  vtkTypeUInt64 NumberOfTuples;
  vtkTypeUInt64 Begin;
  vtkTypeUInt64 End;
  vtkTypeUInt64 Index;
  vtkDGFixedParameters* FixedParameters;
  vtkDGFixedParameters* FixedShapeParameters;
  // Temporary storage for iteration.
  std::vector<double> ParameterTuple;
};

template<typename CellIdType, typename ParameterType>
vtkDGArrayParameterIterator<CellIdType, ParameterType>::vtkDGArrayParameterIterator(
  vtkDGCell* cellType, vtkCellAttribute* attribute,
  vtkTypeUInt64 numTuples, CellIdType* cellIds, ParameterType* params, vtkDGFixedParameters* fp,
  vtkTypeUInt64 begin, vtkTypeUInt64 end)
  : CellType(cellType)
  , Attribute(attribute)
  , NumberOfTuples(numTuples)
  , Begin(begin)
  , End(end)
  , FixedParameters(fp)
  , FixedShapeParameters(nullptr)
{
  int tupleDim = cellType->GetDimension();
  this->CellIds.TakeReference(vtkDataArray::CreateDataArray(vtkTypeTraits<CellIdType>::VTKTypeID()));
  this->Parameters.TakeReference(vtkDataArray::CreateDataArray(vtkTypeTraits<ParameterType>::VTKTypeID()));
  auto numberOfTuples = static_cast<vtkIdType>(numTuples);
  this->CellIds->SetVoidArray(cellIds, numberOfTuples, /*save*/1);
  this->Parameters->SetVoidArray(params, numberOfTuples * tupleDim, /*save*/1);
  this->ParameterTuple.resize(tupleDim);
  this->Index = this->Begin;
  if (this->End > this->NumberOfTuples)
  {
    this->End = this->NumberOfTuples;
  }
}

template<typename CellIdType, typename ParameterType>
vtkDGArrayParameterIterator<CellIdType, ParameterType>::vtkDGArrayParameterIterator(
  vtkDGCell* cellType, vtkCellAttribute* attribute,
  vtkDataArray* cellIds, vtkDataArray* params, vtkDGFixedParameters* fp,
  vtkTypeUInt64 begin, vtkTypeUInt64 end)
  : CellType(cellType)
  , Attribute(attribute)
  , NumberOfTuples(cellIds->GetNumberOfTuples())
  , Begin(begin)
  , End(end)
  , FixedParameters(fp)
  , FixedShapeParameters(nullptr)
{
  int tupleDim = cellType->GetDimension();
  this->CellIds = cellIds;
  this->Parameters = params;
  this->ParameterTuple.resize(tupleDim);
  this->Index = this->Begin;
  if (this->End > this->NumberOfTuples)
  {
    this->End = this->NumberOfTuples;
  }
}

template<typename CellIdType, typename ParameterType>
bool vtkDGArrayParameterIterator<CellIdType, ParameterType>::IsDone() const
{
  return this->Index >= this->End;
}

template<typename CellIdType, typename ParameterType>
vtkTypeUInt64 vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetIndex() const
{
  return this->Index;
}

template<typename CellIdType, typename ParameterType>
void vtkDGArrayParameterIterator<CellIdType, ParameterType>::Next()
{
  if (this->Index < this->End)
  {
    ++this->Index;
  }
}

template<typename CellIdType, typename ParameterType>
vtkTypeUInt64 vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetCellId()
{
  if (this->IsDone())
  {
    vtkErrorWithObjectMacro(this->CellIds, "Cannot fetch cell ID past iteration range.");
    return 0;
  }
  vtkTypeUInt64 cellId;
  this->CellIds->GetUnsignedTuple(this->Index, &cellId);
  return cellId;
}

template<typename CellIdType, typename ParameterType>
double* vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetParameter()
{
  if (this->IsDone())
  {
    vtkErrorWithObjectMacro(this->CellIds, "Cannot fetch parameters past iteration range.");
    return 0;
  }
  this->Parameters->GetTuple(this->Index, this->ParameterTuple.data());
  return this->ParameterTuple.data();
}

template<typename CellIdType, typename ParameterType>
std::vector<double>& vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetParameterVector()
{
  if (this->IsDone())
  {
    static std::vector<double> dummy;
    vtkErrorWithObjectMacro(this->CellIds, "Cannot fetch parameters past iteration range.");
    return dummy;
  }
  this->Parameters->GetTuple(this->Index, this->ParameterTuple.data());
  return this->ParameterTuple;
}

template<typename CellIdType, typename ParameterType>
vtkDGFixedParameters* vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetFixedParameters()
{
  return this->FixedParameters;
}

template<typename CellIdType, typename ParameterType>
vtkDGFixedParameters* vtkDGArrayParameterIterator<CellIdType, ParameterType>::GetFixedShapeParameters()
{
  return this->FixedShapeParameters;
}

VTK_ABI_NAMESPACE_END

#endif // vtkDGArrayParameterIterator_h
