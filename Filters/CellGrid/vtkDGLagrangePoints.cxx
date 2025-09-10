// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGLagrangePoints.h"

#include "vtkDGHGradOperators.h"
#include "vtkFixedParameterProducer.h"
#include "vtkObjectFactory.h"

using namespace vtk::literals;

VTK_ABI_NAMESPACE_BEGIN

vtkStandardNewMacro(vtkDGLagrangePoints);

void vtkDGLagrangePoints::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "Shape: " << vtkDGCell::GetShapeName(this->Shape).Data() << "\n";
  os << indent << "Basis: " << this->Basis.Data() << "\n";
}

vtkSmartPointer<vtkCellAttributeCalculator> vtkDGLagrangePoints::PrepareForGrid(
  vtkCellMetadata* cell, vtkCellAttribute* attribute)
{
  auto* dgCell = vtkDGCell::SafeDownCast(cell);
  if (!dgCell || !attribute)
  {
    vtkErrorMacro("Null cell or attribute.");
    return nullptr;
  }

  auto result = vtkSmartPointer<vtkDGLagrangePoints>::New();
  result->Shape = dgCell->GetShape();
  auto cellTypeInfo = attribute->GetCellTypeInfo(dgCell->GetClassName());
  result->Basis = cellTypeInfo.Basis;
  auto responders = dgCell->GetResponders();
  auto producer = responders->AttributeCalculator<vtkFixedParameterProducer>(dgCell, attribute);
  result->FixedParams = producer ? producer->GetFixedParameters() : nullptr;
  return result;
}

bool vtkDGLagrangePoints::GetParameters(std::vector<std::vector<double>>& params) const
{
  if (this->Shape == vtkDGCell::Shape::None || !this->Basis.IsValid())
  {
    return false;
  }

  // Handle fixed-order basis functions:
  if (vtk::basis::hgrad::fixedLagrangePoints(this->Shape, this->Basis, this->Order, params))
  {
    return true;
  }

  // We only handle the "C" basis for arbitrary orders.
  if (this->Basis != "C"_token)
  {
    vtkErrorMacro("Expecting \"C\" basis, found \"" << this->Basis.Data() << "\".");
    return false;
  }

  // Handle arbitrary-order basis functions:
  // First, cast the fixed parameters to see if they are order-parameters;
  // if not, then create an instance with the proper dimensionality:
  auto orderPtr = std::dynamic_pointer_cast<vtkDGOperatorEntry::OrderParameters>(this->FixedParams);
  if (!orderPtr)
  {
    orderPtr = std::make_shared<vtkDGOperatorEntry::OrderParameters>();
    int dim = vtkDGCell::GetShapeDimension(this->Shape);
    for (int ii = 0; ii < dim; ++ii)
    {
      orderPtr->Order[ii] = this->Order;
    }
  }
  auto& order(*orderPtr);
  // Now build the set of Lagrange points for the given polynomial order
  // assuming uniform spacing.
  params.clear();
  switch (this->Shape)
  {
  case vtkDGCell::Shape::Vertex:
    params.push_back({}); // Vertices have a single "point" with 0 coordinates.
    break;

  case vtkDGCell::Shape::Edge:
    for (int ii = 0; ii <= order[0]; ++ii)
    {
      double rr = -1. + 2. * static_cast<double>(ii) / order[0];
      params.push_back({ rr });
    }
    break;

  case vtkDGCell::Shape::Triangle:
    for (int jj = 0; jj <= order[1]; ++jj)
    {
      double ss = static_cast<double>(jj) / order[1];
      for (int ii = 0; ii <= order[0]; ++ii)
      {
        double rr = static_cast<double>(ii) / order[0];
        if (rr > ss) { break; } // Skip points outside triangle.
        params.push_back({ rr, ss });
      }
    }
    break;

  case vtkDGCell::Shape::Quadrilateral:
    for (int jj = 0; jj <= order[1]; ++jj)
    {
      double ss = -1. + 2. * static_cast<double>(jj) / order[1];
      for (int ii = 0; ii <= order[0]; ++ii)
      {
        double rr = -1. + 2. * static_cast<double>(ii) / order[0];
        params.push_back({ rr, ss });
      }
    }
    break;

  case vtkDGCell::Shape::Tetrahedron:
    for (int kk = 0; kk <= order[2]; ++kk)
    {
      double tt = static_cast<double>(kk) / order[2];
      for (int jj = 0; jj <= order[1]; ++jj)
      {
        double ss = static_cast<double>(jj) / order[1];
        if (ss > tt) { break; } // Skip points outside tetrahedron.
        for (int ii = 0; ii <= order[0]; ++ii)
        {
          double rr = static_cast<double>(ii) / order[0];
          if (rr + ss + tt > 1.) { break; } // Skip points outside tetrahedron.
          params.push_back({ rr, ss, tt });
        }
      }
    }
    break;

  case vtkDGCell::Shape::Wedge:
    for (int kk = 0; kk <= order[2]; ++kk)
    {
      double tt = -1. + 2. * static_cast<double>(kk) / order[2];
      for (int jj = 0; jj <= order[1]; ++jj)
      {
        double ss = static_cast<double>(jj) / order[1];
        if (ss > tt) { break; } // Skip points outside wedge.
        for (int ii = 0; ii <= order[0]; ++ii)
        {
          double rr = static_cast<double>(ii) / order[0];
          if (rr > ss) { break; } // Skip points outside wedge.
          params.push_back({ rr, ss, tt });
        }
      }
    }
    break;

  case vtkDGCell::Shape::Pyramid:
    // We do not support arbitrary-order pyramids.
    break;

  default:
  case vtkDGCell::Shape::None:
    break;
  }

  if (params.empty())
  {
    vtkErrorMacro("Unsupported shape/order combination.");
    return false;
  }
  return true;
}

VTK_ABI_NAMESPACE_END
