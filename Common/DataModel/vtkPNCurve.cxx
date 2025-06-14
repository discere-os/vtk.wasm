// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkPNCurve.h"

#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

vtkStandardNewMacro(vtkPNCurve);

vtkPNCurve::vtkPNCurve()
{
  double dd = std::numeric_limits<double>::quiet_NaN();
  for (int ii = 0; ii < 4; ++ii)
  {
    this->BB[ii] = vtkVector3d(dd, dd, dd);
  }
}

void vtkPNCurve::PrintSelf(std::ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  vtkIndent i2 = indent.GetNextIndent();
  os << indent << "BB:\n";
  os << i2 << this->BB[0] << " " << this->BB[1] << " " << this->BB[2] << " " << this->BB[3] << "\n";
}

// clang-format off
void vtkPNCurve::Initialize(
  const vtkVector3d& p0, const vtkVector3d& p1,
  const vtkVector3d& n0, const vtkVector3d& n1)
// clang-format on
{
  // Corners
  this->BB[0] = p0; // 0,3
  this->BB[3] = p1; // 3,0

  // Edges
  {
    double w01 = (p1 - p0).Dot(n0);
    double w10 = (p0 - p1).Dot(n1);
    this->BB[1] = (2. * p0 + p1 - w01 * n0) * (1./ 3.); // 1,2
    this->BB[2] = (2. * p1 + p0 - w10 * n1) * (1./ 3.); // 2,1
  }
}

vtkVector3d vtkPNCurve::GetBezierCoefficient(int ii)
{
  if (ii < 0 || ii >= 4)
  {
    double dd = std::numeric_limits<double>::quiet_NaN();
    vtkVector3d dummy(dd, dd, dd);
    return dummy;
  }
  return this->BB[ii];
}

vtkVector3d vtkPNCurve::Interpolate(double rr)
{
  // clang-format off
  double tt = 1. - rr;
  vtkVector3d xx =
    this->BB[0] * tt * tt * tt +
    this->BB[1] * tt * tt * rr * 3. +
    this->BB[2] * tt * rr * rr * 3. +
    this->BB[3] * rr * rr * rr;
  // clang-format on
  return xx;
}

VTK_ABI_NAMESPACE_END
