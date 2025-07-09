// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#ifndef vtkStridedDataArrayTemplate_txx
#define vtkStridedDataArrayTemplate_txx

#ifdef VTK_STRIDED_SOA_DATA_ARRAY_TEMPLATE_INSTANTIATING
#define VTK_GDA_VALUERANGE_INSTANTIATING
#include "vtkDataArrayPrivate.txx"
#undef VTK_GDA_VALUERANGE_INSTANTIATING
#endif

#include "vtkStridedDataArrayTemplate.h"

#include "vtkArrayIteratorTemplate.h"

//-----------------------------------------------------------------------------
VTK_ABI_NAMESPACE_BEGIN
template <class ValueType>
vtkStridedDataArrayTemplate<ValueType>* vtkStridedDataArrayTemplate<ValueType>::New()
{
  VTK_STANDARD_NEW_BODY(vtkStridedDataArrayTemplate<ValueType>);
}

//-----------------------------------------------------------------------------
template <class ValueType>
vtkStridedDataArrayTemplate<ValueType>::vtkStridedDataArrayTemplate()
  : UnstridedCopy(nullptr)
  , Stride(1)
{
  this->Buffer = vtkBuffer<ValueType>::New();
}

//-----------------------------------------------------------------------------
template <class ValueType>
vtkStridedDataArrayTemplate<ValueType>::~vtkStridedDataArrayTemplate()
{
  this->Buffer->Delete();
  if (this->UnstridedCopy)
  {
    this->UnstridedCopy->Delete();
    this->UnstridedCopy = nullptr;
  }
}

//-----------------------------------------------------------------------------
template <class ValueType>
vtkArrayIterator* vtkStridedDataArrayTemplate<ValueType>::NewIterator()
{
  vtkArrayIterator* iter = vtkArrayIteratorTemplate<ValueType>::New();
  iter->Initialize(this);
  return iter;
}

//-----------------------------------------------------------------------------
template <class ValueType>
void vtkStridedDataArrayTemplate<ValueType>::ShallowCopy(vtkDataArray* other)
{
  SelfType* o = SelfType::FastDownCast(other);
  if (o)
  {
    this->Size = o->Size;
    this->MaxId = o->MaxId;
    this->SetName(o->Name);
    this->SetNumberOfComponents(o->NumberOfComponents);
    this->CopyComponentNames(o);
    this->Stride = o->Stride;
    if (this->Buffer != o->Buffer)
    {
      this->Buffer->Delete();
      this->Buffer = o->Buffer;
      this->Buffer->Register(nullptr);
    }
    this->DataChanged();
  }
  else
  {
    this->Superclass::ShallowCopy(other);
  }
}

//-----------------------------------------------------------------------------
template <class ValueType>
  void vtkStridedDataArrayTemplate<ValueType>::SetArray(VTK_ZEROCOPY ValueType* array, vtkIdType numberOfTuples, int stride)
{
  this->Buffer->SetBuffer(array, numberOfTuples * stride);
  // we do not own the memory
  this->Buffer->SetFreeFunction(true);
  this->Size = numberOfTuples * stride;
  this->MaxId = numberOfTuples - 1;
  this->Stride = stride;
  this->DataChanged();
}

//-----------------------------------------------------------------------------
template <class ValueType>
void* vtkStridedDataArrayTemplate<ValueType>::GetVoidPointer(vtkIdType valueIdx)
{
  // Allow warnings to be silenced:
  const char* silence = getenv("VTK_SILENCE_GET_VOID_POINTER_WARNINGS");
  if (!silence)
  {
    vtkWarningMacro(<< "GetVoidPointer called. This is very expensive for "
                       "non-array-of-structs subclasses, as the scalar array "
                       "must be generated for each call. Using the "
                       "vtkGenericDataArray API with vtkArrayDispatch are "
                       "preferred. Define the environment variable "
                       "VTK_SILENCE_GET_VOID_POINTER_WARNINGS to silence "
                       "this warning. ");
  }

  size_t numValues = this->GetNumberOfValues();

  if (!this->UnstridedCopy)
  {
    this->UnstridedCopy = vtkBuffer<ValueType>::New();
  }

  if (!this->UnstridedCopy->Allocate(static_cast<vtkIdType>(numValues)))
  {
    vtkErrorMacro(<< "Error allocating a buffer of " << numValues << " '"
                  << this->GetDataTypeAsString() << "' elements.");
    return nullptr;
  }

  this->ExportToVoidPointer(static_cast<void*>(this->UnstridedCopy->GetBuffer()));

  return static_cast<void*>(this->UnstridedCopy->GetBuffer() + valueIdx);
}

//-----------------------------------------------------------------------------
template <class ValueType>
void vtkStridedDataArrayTemplate<ValueType>::ExportToVoidPointer(void* voidPtr)
{
  vtkIdType numTuples = this->GetNumberOfTuples();
  if (this->NumberOfComponents * numTuples == 0)
  {
    // Nothing to do.
    return;
  }

  if (!voidPtr)
  {
    vtkErrorMacro(<< "Buffer is nullptr.");
    return;
  }

  ValueType* ptr = static_cast<ValueType*>(voidPtr);
  for (vtkIdType t = 0; t < numTuples; ++t)
  {
    *ptr++ = this->Buffer->GetBuffer()[t * this->Stride];
  }
}

VTK_ABI_NAMESPACE_END
#endif
