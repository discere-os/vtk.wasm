// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkComponentImplicitBackend.h"

#include "vtkArrayDispatch.h"
#include "vtkImplicitArray.h"
#include "vtkTypeList.h"

#include <memory>

namespace vtkComponentImplicitBackendDetail
{

VTK_ABI_NAMESPACE_BEGIN

template <typename ValueType>
struct TypedArrayCache
{
  virtual ValueType GetValue(vtkIdType idx) const = 0;
  virtual unsigned long getMemorySize() const = 0;
  virtual ~TypedArrayCache() = default;
};

template <typename ValueType, typename ArrayT>
struct SpecializedCache : public TypedArrayCache<ValueType>
{
public:
  SpecializedCache(ArrayT* arr)
    : Array(arr)
  {
  }

  ValueType GetValue(vtkIdType idx) const override
  {
    return static_cast<ValueType>(this->Array->GetValue(idx));
  }

  unsigned long getMemorySize() const override { return this->Array->GetActualMemorySize(); };

private:
  vtkSmartPointer<ArrayT> Array;
};

template <typename ValueType>
struct SpecializedCache<ValueType, vtkDataArray> : public TypedArrayCache<ValueType>
{
public:
  SpecializedCache(vtkDataArray* arr)
    : Array(arr)
  {
  }

  ValueType GetValue(vtkIdType idx) const override
  {
    const int nComps = this->Array->GetNumberOfComponents();
    const vtkIdType iTup = idx / nComps;
    const int iComp = idx - iTup * nComps;
    return static_cast<ValueType>(this->Array->GetComponent(iTup, iComp));
  }

  unsigned long getMemorySize() const override { return this->Array->GetActualMemorySize(); };

private:
  vtkSmartPointer<vtkDataArray> Array;
};

template <typename ValueType>
struct CacheDispatchWorker
{
  template <typename ArrayT>
  void operator()(ArrayT* arr, std::shared_ptr<TypedArrayCache<ValueType>>& cache)
  {
    cache = std::make_shared<SpecializedCache<ValueType, ArrayT>>(arr);
  }
};

template <typename ArrayList, typename ValueType>
struct TypedCacheWrapper
{
  TypedCacheWrapper(vtkDataArray* arr)
  {
    CacheDispatchWorker<ValueType> worker;
    if (!Dispatcher::Execute(arr, worker, this->Cache))
    {
      worker(arr, this->Cache);
    }
  }

  ValueType operator()(vtkIdType idx) const { return this->Cache->GetValue(idx); }

  unsigned long getMemorySize() const { return this->Cache->getMemorySize(); }

private:
  using Dispatcher = vtkArrayDispatch::DispatchByArray<ArrayList>;
  std::shared_ptr<TypedArrayCache<ValueType>> Cache = nullptr;
};

VTK_ABI_NAMESPACE_END

} // namespace vtkComponentImplicitBackendDetail

VTK_ABI_NAMESPACE_BEGIN

template <typename ValueType>
struct vtkComponentImplicitBackend<ValueType>::Internals
{
  using InternalArrayList = vtkArrayDispatch::AllArrays;

  Internals(vtkDataArray* array, int component)
  {
    if (!array || array->GetNumberOfComponents() <= 0)
    {
      vtkErrorWithObjectMacro(nullptr, "Array is null or has 0 components.");
      return;
    }
    if (component < 0 || component >= array->GetNumberOfComponents())
    {
      vtkWarningWithObjectMacro(
        nullptr, "Component (" << component << ") is out of range; using 0.");
      component = 0;
    }
    this->Source = this->TypeCacheArray<ValueType>(array);
    this->SourceComponent = component;
    this->NumberOfSourceComponents = array->GetNumberOfComponents();
  }

  template <typename VT>
  static vtkSmartPointer<
    vtkImplicitArray<vtkComponentImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT>>>
  TypeCacheArray(vtkDataArray* da)
  {
    vtkNew<
      vtkImplicitArray<vtkComponentImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT>>>
      wrapped;
    wrapped->SetBackend(
      std::make_shared<vtkComponentImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT>>(
        da));
    wrapped->SetNumberOfComponents(1);
    wrapped->SetNumberOfTuples(da->GetNumberOfTuples() * da->GetNumberOfComponents());
    return wrapped;
  }

  vtkSmartPointer<vtkImplicitArray<
    vtkComponentImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, ValueType>>>
    Source;
  int SourceComponent;
  int NumberOfSourceComponents;
};

template <typename ValueType>
vtkComponentImplicitBackend<ValueType>::vtkComponentImplicitBackend(
  vtkDataArray* source, int component)
  : Internal(std::make_unique<Internals>(source, component))
{
}

template <typename ValueType>
vtkComponentImplicitBackend<ValueType>::~vtkComponentImplicitBackend() = default;

template <typename ValueType>
ValueType vtkComponentImplicitBackend<ValueType>::operator()(vtkIdType idx) const
{
  return this->Internal->Source->GetValue(
    idx * this->Internal->NumberOfSourceComponents + this->Internal->SourceComponent);
}

template <typename ValueType>
unsigned long vtkComponentImplicitBackend<ValueType>::getMemorySize() const
{
  return this->Internal->Source->GetActualMemorySize() + 1;
}

VTK_ABI_NAMESPACE_END
