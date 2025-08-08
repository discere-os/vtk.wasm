// SPDX-FileCopyrightText: Copyright (c) Kitware Inc.
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkIndependentViewerCollection
 * @brief   Store data for independent viewers
 *
 * This class holds information about independent viewers, only useful in
 * CAVE mode.  Information stored for each viewer includes EyeTransformMatrix.
 */

#ifndef vtkIndependentViewerCollection_h
#define vtkIndependentViewerCollection_h

#include "vtkObject.h"
#include "vtkRenderingParallelModule.h" //needed for exports

#include <memory> // needed for std::unique_ptr

VTK_ABI_NAMESPACE_BEGIN
class VTKRENDERINGPARALLEL_EXPORT vtkIndependentViewerCollection : public vtkObject
{
public:
  static vtkIndependentViewerCollection* New();
  vtkTypeMacro(vtkIndependentViewerCollection, vtkObject);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  int GetNumberOfIndependentViews();
  void SetNumberOfIndependentViews(int n);

  void SetIndependentView(int i, double v0, double v1, double v2, double v3, double v4, double v5,
    double v6, double v7, double v8, double v9, double v10, double v11, double v12, double v13,
    double v14, double v15);
  void SetIndependentView(int i, const std::vector<double>& vals);
  bool GetIndependentView(int i, std::vector<double>& values);

protected:
  vtkIndependentViewerCollection();
  ~vtkIndependentViewerCollection() override;

private:
  vtkIndependentViewerCollection(const vtkIndependentViewerCollection&) = delete;
  void operator=(const vtkIndependentViewerCollection&) = delete;

  class vtkInternals;
  std::unique_ptr<vtkInternals> Internals;
};

VTK_ABI_NAMESPACE_END
#endif
