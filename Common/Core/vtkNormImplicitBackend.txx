// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkNormImplicitBackend.h"

#include "vtkArrayDispatch.h"
#include "vtkImplicitArray.h"
#include "vtkTypeList.h"

#include <memory>

namespace vtkNormImplicitBackendDetail
{

VTK_ABI_NAMESPACE_BEGIN

template <typename ValueType, vtkArrayComponents NormType>
struct TypedArrayCache
{
  virtual ValueType GetValue(vtkIdType idx) const = 0;
  virtual unsigned long getMemorySize() const = 0;
  virtual ~TypedArrayCache() = default;
};

template <typename ValueType, typename ArrayT, vtkArrayComponents NormType>
struct SpecializedCache : public TypedArrayCache<ValueType, NormType>
{
public:
  SpecializedCache(ArrayT* arr)
    : Array(arr)
  {
  }

  template <typename NormValueType = ValueType,
    bool IsSigned = std::is_signed<NormValueType>::value>
  struct ComputeNorm;

  template <typename NormValueType>
  struct ComputeNorm<NormValueType, true>
  {
    NormValueType operator()(
      const SpecializedCache<NormValueType, ArrayT, NormType>* self, vtkIdType tuple) const
    {
      if (tuple < 0 || tuple >= self->Array->GetNumberOfTuples())
      {
        return 0;
      }
      const int nComps = self->Array->GetNumberOfComponents();
      switch (NormType)
      {
        case vtkArrayComponents::L1Norm:
        {
          NormValueType value = 0;
          for (int ii = 0; ii < nComps; ++ii)
          {
            auto tmp =
              std::abs(static_cast<NormValueType>(self->Array->GetTypedComponent(tuple, ii)));
            value += tmp;
          }
          return value;
        }
        break;
        case vtkArrayComponents::L2Norm:
        {
          double value = 0;
          for (int ii = 0; ii < nComps; ++ii)
          {
            auto tmp = std::abs(self->Array->GetComponent(tuple, ii));
            value += tmp * tmp;
          }
          return static_cast<NormValueType>(std::sqrt(value));
        }
        break;
        case vtkArrayComponents::LInfNorm:
        {
          NormValueType value =
            std::abs(static_cast<NormValueType>(self->Array->GetTypedComponent(tuple, 0)));
          for (int ii = 1; ii < nComps; ++ii)
          {
            auto tmp =
              std::abs(static_cast<NormValueType>(self->Array->GetTypedComponent(tuple, ii)));
            if (tmp > value)
            {
              value = tmp;
            }
          }
          return value;
        }
        break;
        default:
          break;
      }
      return 0;
    }
  };

  template <typename NormValueType>
  struct ComputeNorm<NormValueType, false>
  {
    NormValueType operator()(
      const SpecializedCache<NormValueType, ArrayT, NormType>* self, vtkIdType tuple) const
    {
      if (tuple < 0 || tuple >= self->Array->GetNumberOfTuples())
      {
        return 0;
      }
      const int nComps = self->Array->GetNumberOfComponents();
      switch (NormType)
      {
        case vtkArrayComponents::L1Norm:
        {
          NormValueType value = 0;
          for (int ii = 0; ii < nComps; ++ii)
          {
            auto tmp = self->Array->GetTypedComponent(tuple, ii);
            value += tmp;
          }
          return value;
        }
        break;
        case vtkArrayComponents::L2Norm:
        {
          double value = 0;
          for (int ii = 0; ii < nComps; ++ii)
          {
            auto tmp = self->Array->GetComponent(tuple, ii);
            value += tmp * tmp;
          }
          return static_cast<NormValueType>(std::sqrt(value));
        }
        break;
        case vtkArrayComponents::LInfNorm:
        {
          NormValueType value =
            static_cast<NormValueType>(self->Array->GetTypedComponent(tuple, 0));
          for (int ii = 1; ii < nComps; ++ii)
          {
            auto tmp = static_cast<NormValueType>(self->Array->GetTypedComponent(tuple, ii));
            if (tmp > value)
            {
              value = tmp;
            }
          }
          return value;
        }
        break;
        default:
          break;
      }
      return 0;
    }
  };

  ValueType GetValue(vtkIdType idx) const override
  {
    ComputeNorm<ValueType> tupleNorm;
    return tupleNorm(this, idx);
  }

  unsigned long getMemorySize() const override { return this->Array->GetActualMemorySize(); };

private:
  vtkSmartPointer<ArrayT> Array;
};

template <typename ValueType, vtkArrayComponents NormType>
struct SpecializedCache<ValueType, vtkDataArray, NormType>
  : public TypedArrayCache<ValueType, NormType>
{
public:
  SpecializedCache(vtkDataArray* arr)
    : Array(arr)
  {
  }

  ValueType GetValue(vtkIdType idx) const override
  {
    if (idx < 0 || idx >= this->Array->GetNumberOfTuples())
    {
      return 0;
    }
    const int nComps = this->Array->GetNumberOfComponents();
    switch (NormType)
    {
      case vtkArrayComponents::L1Norm:
      {
        ValueType value = 0;
        for (int ii = 0; ii < nComps; ++ii)
        {
          auto tmp = std::abs(this->Array->GetComponent(idx, ii));
          value += tmp;
        }
        return value;
      }
      break;
      case vtkArrayComponents::L2Norm:
      {
        double value = 0;
        for (int ii = 0; ii < nComps; ++ii)
        {
          auto tmp = std::abs(this->Array->GetComponent(idx, ii));
          value += tmp * tmp;
        }
        return static_cast<ValueType>(std::sqrt(value));
      }
      break;
      case vtkArrayComponents::LInfNorm:
      {
        ValueType value = static_cast<ValueType>(std::abs(this->Array->GetComponent(idx, 0)));
        for (int ii = 1; ii < nComps; ++ii)
        {
          auto tmp = static_cast<ValueType>(std::abs(this->Array->GetComponent(idx, ii)));
          if (tmp > value)
          {
            value = tmp;
          }
        }
        return value;
      }
      break;
      default:
        break;
    }
    return 0;
  }

  unsigned long getMemorySize() const override { return this->Array->GetActualMemorySize(); };

private:
  vtkSmartPointer<vtkDataArray> Array;
};

template <typename ValueType, vtkArrayComponents NormType>
struct CacheDispatchWorker
{
  template <typename ArrayT>
  void operator()(ArrayT* arr, std::shared_ptr<TypedArrayCache<ValueType, NormType>>& cache)
  {
    cache = std::make_shared<SpecializedCache<ValueType, ArrayT, NormType>>(arr);
  }
};

template <typename ArrayList, typename ValueType, vtkArrayComponents NormType>
struct TypedCacheWrapper
{
  TypedCacheWrapper(vtkDataArray* arr)
  {
    CacheDispatchWorker<ValueType, NormType> worker;
    if (!Dispatcher::Execute(arr, worker, this->Cache))
    {
      worker(arr, this->Cache);
    }
  }

  ValueType operator()(vtkIdType idx) const { return this->Cache->GetValue(idx); }

  unsigned long getMemorySize() const { return this->Cache->getMemorySize(); }

private:
  using Dispatcher = vtkArrayDispatch::DispatchByArray<ArrayList>;
  std::shared_ptr<TypedArrayCache<ValueType, NormType>> Cache = nullptr;
};

VTK_ABI_NAMESPACE_END

} // namespace vtkNormImplicitBackendDetail

VTK_ABI_NAMESPACE_BEGIN

template <typename ValueType, vtkArrayComponents NormType>
struct vtkNormImplicitBackend<ValueType, NormType>::Internals
{
  using InternalArrayList = vtkArrayDispatch::AllArrays;

  Internals(vtkDataArray* array)
  {
    if (!array)
    {
      vtkErrorWithObjectMacro(nullptr, "Array is null.");
      return;
    }
    this->Source = this->TypeCacheArray<ValueType>(array);
  }

  template <typename VT>
  static vtkSmartPointer<vtkImplicitArray<
    vtkNormImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT, NormType>>>
  TypeCacheArray(vtkDataArray* da)
  {
    vtkNew<vtkImplicitArray<
      vtkNormImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT, NormType>>>
      wrapped;
    wrapped->SetBackend(std::make_shared<
      vtkNormImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, VT, NormType>>(da));
    wrapped->SetNumberOfComponents(1);
    wrapped->SetNumberOfTuples(da->GetNumberOfTuples());
    return wrapped;
  }

  vtkSmartPointer<vtkImplicitArray<
    vtkNormImplicitBackendDetail::TypedCacheWrapper<InternalArrayList, ValueType, NormType>>>
    Source;
};

template <typename ValueType, vtkArrayComponents NormType>
vtkNormImplicitBackend<ValueType, NormType>::vtkNormImplicitBackend(vtkDataArray* source)
  : Internal(std::make_unique<Internals>(source))
{
}

template <typename ValueType, vtkArrayComponents NormType>
vtkNormImplicitBackend<ValueType, NormType>::~vtkNormImplicitBackend() = default;

template <typename ValueType, vtkArrayComponents NormType>
ValueType vtkNormImplicitBackend<ValueType, NormType>::operator()(vtkIdType idx) const
{
  return this->Internal->Source->GetValue(idx);
}

template <typename ValueType, vtkArrayComponents NormType>
unsigned long vtkNormImplicitBackend<ValueType, NormType>::getMemorySize() const
{
  return this->Internal->Source->GetActualMemorySize() + 1;
}

VTK_ABI_NAMESPACE_END
