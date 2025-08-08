// SPDX-FileCopyrightText: Copyright (c) Kitware Inc.
// SPDX-FileCopyrightText: Copyright (c) 2017, NVIDIA CORPORATION
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkIndependentViewerCollection.h"
#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

class vtkIndependentViewerCollection::vtkInternals
{
public:
  vtkInternals() { this->NumberOfIndependentViews = 0; }

  int NumberOfIndependentViews;
  std::vector<double> EyeTransformMatrices;
};

//----------------------------------------------------------------------------
vtkObjectFactoryNewMacro(vtkIndependentViewerCollection);

//----------------------------------------------------------------------------
vtkIndependentViewerCollection::vtkIndependentViewerCollection()
  : Internals(new vtkIndependentViewerCollection::vtkInternals())
{
}

//----------------------------------------------------------------------------
vtkIndependentViewerCollection::~vtkIndependentViewerCollection() = default;

//----------------------------------------------------------------------------
void vtkIndependentViewerCollection::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "NumberOfIndependentViews: " << this->Internals->NumberOfIndependentViews << endl;
}

//----------------------------------------------------------------------------
int vtkIndependentViewerCollection::GetNumberOfIndependentViews()
{
  return this->Internals->NumberOfIndependentViews;
}

//----------------------------------------------------------------------------
void vtkIndependentViewerCollection::SetNumberOfIndependentViews(int n)
{
  this->Internals->NumberOfIndependentViews = n;
  this->Internals->EyeTransformMatrices.resize(n * 16);
}

//----------------------------------------------------------------------------
void vtkIndependentViewerCollection::SetIndependentView(int i, double v0, double v1, double v2,
  double v3, double v4, double v5, double v6, double v7, double v8, double v9, double v10,
  double v11, double v12, double v13, double v14, double v15)
{
  size_t insertIndex = static_cast<size_t>(i) * 16;
  this->Internals->EyeTransformMatrices[insertIndex++] = v0;
  this->Internals->EyeTransformMatrices[insertIndex++] = v1;
  this->Internals->EyeTransformMatrices[insertIndex++] = v2;
  this->Internals->EyeTransformMatrices[insertIndex++] = v3;
  this->Internals->EyeTransformMatrices[insertIndex++] = v4;
  this->Internals->EyeTransformMatrices[insertIndex++] = v5;
  this->Internals->EyeTransformMatrices[insertIndex++] = v6;
  this->Internals->EyeTransformMatrices[insertIndex++] = v7;
  this->Internals->EyeTransformMatrices[insertIndex++] = v8;
  this->Internals->EyeTransformMatrices[insertIndex++] = v9;
  this->Internals->EyeTransformMatrices[insertIndex++] = v10;
  this->Internals->EyeTransformMatrices[insertIndex++] = v11;
  this->Internals->EyeTransformMatrices[insertIndex++] = v12;
  this->Internals->EyeTransformMatrices[insertIndex++] = v13;
  this->Internals->EyeTransformMatrices[insertIndex++] = v14;
  this->Internals->EyeTransformMatrices[insertIndex++] = v15;
}

//----------------------------------------------------------------------------
void vtkIndependentViewerCollection::SetIndependentView(int i, const std::vector<double>& vals)
{
  size_t insertIndex = static_cast<size_t>(i) * 16;
  for (size_t i = 0; i < 16; ++i)
  {
    this->Internals->EyeTransformMatrices[insertIndex++] = vals[i];
  }
}

//----------------------------------------------------------------------------
bool vtkIndependentViewerCollection::GetIndependentView(int i, std::vector<double>& vals)
{
  if (i >= this->Internals->NumberOfIndependentViews)
  {
    return false;
  }

  vals.resize(16);
  size_t retrieveIndex = static_cast<size_t>(i) * 16;

  for (size_t idx = 0; idx < 16; ++idx)
  {
    vals[idx] = this->Internals->EyeTransformMatrices[retrieveIndex++];
  }

  return true;
}

VTK_ABI_NAMESPACE_END
