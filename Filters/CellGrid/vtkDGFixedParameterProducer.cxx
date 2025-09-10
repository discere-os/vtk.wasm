// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGFixedParameterProducer.h"

#include "vtkObjectFactory.h"
#include "vtkDGCell.h"

VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

vtkStandardNewMacro(vtkDGFixedParameterProducer);

void vtkDGFixedParameterProducer::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "Order: [";
  for (const auto& val : this->Order)
  {
    os << " " << val;
  }
  os << "]\n";
}

vtkSmartPointer<vtkCellAttributeCalculator> vtkDGFixedParameterProducer::PrepareForGrid(
  vtkCellMetadata* cell, vtkCellAttribute* field)
{
  auto* dgCell = vtkDGCell::SafeDownCast(cell);
  if (!dgCell || !field)
  {
    return nullptr;
  }

  auto result = vtkSmartPointer<vtkDGFixedParameterProducer>::New();
  auto cellTypeInfo = field->GetCellTypeInfo(dgCell->GetClassName());
  auto* orderArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("order"_token);
  if (cellTypeInfo.Order < 0 || !!orderArray)
  {
    result->Order.resize(dgCell->GetDimension() + 1); // The "+ 1" holds the number of basis functions.
    int numFunctions = 1;
    if (orderArray && orderArray->GetNumberOfTuples() == dgCell->GetDimension())
    {
      for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(dgCell->GetDimension()); ++ii)
      {
        auto oo = static_cast<int>(orderArray->GetTuple1(ii));
        this->Order[ii] = oo;
        numFunctions *= oo;
      }
    }
    else
    {
      for (int ii = 0; ii < dgCell->GetDimension(); ++ii)
      {
        this->Order[ii] = cellTypeInfo.Order;
        numFunctions *= cellTypeInfo.Order;
      }
    }
    // Store the number of functions as the last entry of the order.
    // TODO: Make this work for simplicial cells and anisotropic orders.
    this->Order[this->Order.size() - 1] = numFunctions;
  }
  else
  {
    result->Order.clear();
  }
  
  return result;
}

std::shared_ptr<vtkDGOperatorEntry::FixedParameters>
vtkDGFixedParameterProducer::GetFixedParameters() const
{
  if (this->Order.empty())
  {
    return nullptr;
  }
  auto result = std::make_shared<vtkDGOperatorEntry::OrderParameters>();
  result->Order = this->Order;
  return result;
}

VTK_ABI_NAMESPACE_END
