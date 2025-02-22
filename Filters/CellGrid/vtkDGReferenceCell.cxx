// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGReferenceCell.h"

#include "vtkDGCell.h"
#include "vtkDGReferenceVert.h"
#include "vtkDGReferenceHex.h"

#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

void vtkDGReferenceCell::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}

vtkSmartPointer<vtkCellAttributeCalculator> vtkDGReferenceCell::PrepareForGrid(
  vtkCellMetadata* cell, vtkCellAttribute* field)
{
  vtkSmartPointer<vtkDGReferenceCell> result;
  auto* dgCell = vtkDGCell::SafeDownCast(cell);
  if (!dgCell)
  {
    return result;
  }
  switch (dgCell->GetShape())
  {
  case vtkDGCell::Shape::Vertex:
    result = vtkSmartPointer<vtkDGReferenceVert>::New();
    break;
#if 0
  case vtkDGCell::Shape::Edge:
    result = vtkSmartPointer<vtkDGReferenceEdge>::New();
    break;
  case vtkDGCell::Shape::Triangle:
    result = vtkSmartPointer<vtkDGReferenceTri>::New();
    break;
  case vtkDGCell::Shape::Quadrilateral:
    result = vtkSmartPointer<vtkDGReferenceQuad>::New();
    break;
  case vtkDGCell::Shape::Tetrahedron:
    result = vtkSmartPointer<vtkDGReferenceTet>::New();
    break;
#endif
  case vtkDGCell::Shape::Hexahedron:
    result = vtkSmartPointer<vtkDGReferenceHex>::New();
    break;
#if 0
  case vtkDGCell::Shape::Wedge:
    result = vtkSmartPointer<vtkDGReferenceWdg>::New();
    break;
  case vtkDGCell::Shape::Pyramid:
    result = vtkSmartPointer<vtkDGReferencePyr>::New();
    break;
#endif
  default:
  case vtkDGCell::Shape::None:
    break;
  }
  return result;
}

vtkDGReferenceCell::Classification vtkDGReferenceCell::ClassifyPoint(
  const std::vector<double>& coord) const
{
  std::vector<double> closest;
  auto classification = this->ClosestPoint(coord, closest);
  return classification;
}

vtkDGReferenceCell::Classification vtkDGReferenceCell::ClosestPoint(
  const std::vector<double>& input,
  std::vector<double>& closest,
  double* distance) const
{
  int closestSideId;
  auto classification = this->ClosestSide(input, closest, closestSideId);
  return classification;
}

VTK_ABI_NAMESPACE_END
