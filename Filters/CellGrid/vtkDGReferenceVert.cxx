// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGReferenceVert.h"

#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

vtkStandardNewMacro(vtkDGReferenceVert);

void vtkDGReferenceVert::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}

vtkDGReferenceVert::Classification vtkDGReferenceVert::ClassifyPoint(
  const std::vector<double>& coord) const
{
  return coord.empty() ?
    vtkDGReferenceVert::Classification::Inside :
    vtkDGReferenceVert::Classification::Outside;
}

vtkDGReferenceVert::Classification vtkDGReferenceVert::ClosestPoint(
  const std::vector<double>& input,
  std::vector<double>& closest,
  double* distance) const
{
  closest.resize(0);
  auto classification = this->ClassifyPoint(input);
  if (distance)
  {
    *distance = (classification == Classification::Inside ?
      0. : std::numeric_limits<double>::quiet_NaN());
  }
  return classification;
}

vtkDGReferenceVert::Classification vtkDGReferenceVert::ClosestSide(
  const std::vector<double>& input,
  std::vector<double>& closest,
  int& closestSideId,
  int sideOfDimension,
  double* distance) const
{
  (void)sideOfDimension;
  auto classification = this->ClosestPoint(input, closest, distance);
  closestSideId = -1;
  return classification;
}

VTK_ABI_NAMESPACE_END
