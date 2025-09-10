// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkReferenceCell.h"

VTK_ABI_NAMESPACE_BEGIN

void vtkReferenceCell::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}

vtkReferenceCell::Classification vtkReferenceCell::ClassifyPoint(
  const std::vector<double>& coord) const
{
  std::vector<double> closest;
  auto classification = this->ClosestPoint(coord, closest);
  return classification;
}

vtkReferenceCell::Classification vtkReferenceCell::ClosestPoint(
  const std::vector<double>& input,
  std::vector<double>& closest,
  double* distance) const
{
  int closestSideId;
  auto classification = this->ClosestSide(input, closest, closestSideId, -1, distance);
  // ClosestSide's \a distanceToSide is different than ClosestPoint's \a distance:
  // ClosestPoint should always return a distance of 0 when \a input lies inside
  // the cell while ClosestSide returns a negative distance to the closest selected side.
  if (distance && *distance < 0.)
  {
    *distance = 0.;
  }
  return classification;
}

VTK_ABI_NAMESPACE_END
