// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkPNTriangle.h"

#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

vtkStandardNewMacro(vtkPNTriangle);

vtkPNTriangle::vtkPNTriangle()
{
  double dd = std::numeric_limits<double>::quiet_NaN();
  for (int ii = 0; ii < 10; ++ii)
  {
    this->BB[ii] = vtkVector3d(dd, dd, dd);
  }
}

void vtkPNTriangle::PrintSelf(std::ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  vtkIndent i2 = indent.GetNextIndent();
  os << indent << "BB:\n";
  os << i2 << this->BB[9] << "\n";
  os << i2 << this->BB[7] << " " << this->BB[8] << "\n";
  os << i2 << this->BB[4] << " " << this->BB[5] << " " << this->BB[6] << "\n";
  os << i2 << this->BB[0] << " " << this->BB[1] << " " << this->BB[2] << " " << this->BB[3] << "\n";
}

void vtkPNTriangle::Initialize(
  const vtkVector3d& p0, const vtkVector3d& p1, const vtkVector3d& p2,
  const vtkVector3d& n0, const vtkVector3d& n1, const vtkVector3d& n2)
{
  // Corners
  this->BB[0] = p0; // 0,0,3
  this->BB[3] = p1; // 3,0,0
  this->BB[9] = p2; // 0,3,0

  // Edges
  {
    double w01 = (p1 - p0).Dot(n0);
    double w10 = (p0 - p1).Dot(n1);
    this->BB[1] = (2. * p0 + p1 - w01 * n0) * (1./ 3.); // 1,0,2
    this->BB[2] = (2. * p1 + p0 - w10 * n1) * (1./ 3.); // 2,0,1
  }
  {
    double w12 = (p2 - p1).Dot(n1);
    double w21 = (p1 - p2).Dot(n2);
    this->BB[6] = (2. * p1 + p2 - w12 * n1) * (1./ 3.); // 2,1,0
    this->BB[8] = (2. * p2 + p1 - w21 * n2) * (1./ 3.); // 1,2,0
  }
  {
    double w20 = (p0 - p2).Dot(n2);
    double w02 = (p2 - p0).Dot(n0);
    this->BB[7] = (2. * p2 + p0 - w20 * n2) * (1./ 3.); // 0,2,1
    this->BB[4] = (2. * p0 + p2 - w02 * n0) * (1./ 3.); // 0,1,2
  }
  // Center
  vtkVector3d vertAverage = (this->BB[0] + this->BB[1] + this->BB[9]) * (1./ 3.);
  vtkVector3d edgeAverage =
    (this->BB[1] + this->BB[2] + this->BB[4] + this->BB[6] + this->BB[7] + this->BB[8]) * (1./ 6.);
  this->BB[5] = edgeAverage + 0.5 * (edgeAverage - vertAverage); // 1,1,1
}

vtkVector3d vtkPNTriangle::GetBezierCoefficient(int ii, int jj)
{
  int ff = vtkPNTriangle::GetFlatIndex(ii, jj);
  if (ff < 0)
  {
    double dd = std::numeric_limits<double>::quiet_NaN();
    vtkVector3d dummy(dd, dd, dd);
    return dummy;
  }
  return this->BB[ff];
}

vtkVector3d vtkPNTriangle::GetBezierCoefficient(int ii)
{
  if (ii < 0 || ii >= 10)
  {
    double dd = std::numeric_limits<double>::quiet_NaN();
    vtkVector3d dummy(dd, dd, dd);
    return dummy;
  }
  return this->BB[ii];
}

vtkVector3d vtkPNTriangle::Interpolate(const vtkVector2d& rs)
{
  // clang-format off
  double rr = rs[0];
  double ss = rs[1];
  double tt = 1. - rs[0] - rs[1];
  vtkVector3d xx =
    this->BB[0] * tt * tt * tt +
    this->BB[1] * tt * tt * rr * 3. +
    this->BB[2] * tt * rr * rr * 3. +
    this->BB[3] * rr * rr * rr +

    this->BB[4] * tt * tt * ss * 3. +
    this->BB[5] * tt * rr * ss * 6. +
    this->BB[6] * rr * rr * ss * 3. +

    this->BB[7] * tt * ss * ss * 3. +
    this->BB[8] * rr * ss * ss * 3. +

    this->BB[9] * ss * ss * ss;
  // clang-format on
  return xx;
}

int vtkPNTriangle::GetFlatIndex(int ii, int jj)
{
  if (ii < 0 || jj < 0 || ii > 3 || jj > 3 || (ii + jj) > 3)
  {
    return -1;
  }
  switch (jj)
  {
  case 0: return ii;
  case 1: return ii + 4;
  case 2: return ii + 7;
  case 3: return 9;
  default: break;
  }
  return -1;
}

vtkVector2i vtkPNTriangle::GetBarycentricIndex(int ii)
{
  if (ii < 0 || ii >= 10)
  {
    return vtkVector2i(-1, -1);
  }
  else if (ii < 4)
  {
    return vtkVector2i(ii, 0);
  }
  else if (ii < 7)
  {
    return vtkVector2i(1, ii - 4);
  }
  else if (ii < 9)
  {
    return vtkVector2i(2, ii - 7);
  }
  return vtkVector2i(3, 0);
}

VTK_ABI_NAMESPACE_END
