// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkCWBoundsResponder
 * @brief   Determine the geometric bounds of a vtkCWCell mesh.
 */

#ifndef vtkCWBoundsResponder_h
#define vtkCWBoundsResponder_h

#include "vtkFiltersCellGridModule.h" // for export macro

#include "vtkCellGridBoundsQuery.h" // for inheritance
#include "vtkCellGridResponder.h"

VTK_ABI_NAMESPACE_BEGIN
class vtkCellMetadata;

class VTKFILTERSCELLGRID_EXPORT vtkCWBoundsResponder
  : public vtkCellGridResponder<vtkCellGridBoundsQuery>
{
public:
  static vtkCWBoundsResponder* New();
  vtkTypeMacro(vtkCWBoundsResponder, vtkCellGridResponder<vtkCellGridBoundsQuery>);

  bool Query(vtkCellGridBoundsQuery* query, vtkCellMetadata* cellType,
    vtkCellGridResponders* caches) override;

protected:
  vtkCWBoundsResponder() = default;
  ~vtkCWBoundsResponder() override = default;

private:
  vtkCWBoundsResponder(const vtkCWBoundsResponder&) = delete;
  void operator=(const vtkCWBoundsResponder&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkCWBoundsResponder_h
// VTK-HeaderTest-Exclude: vtkCWBoundsResponder.h
