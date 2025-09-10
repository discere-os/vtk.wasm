// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef Filters_CellGrid_vtkDGBezierOperators_h
#define Filters_CellGrid_vtkDGBezierOperators_h

#include "vtkCellAttribute.h" // For CellTypeInfo.
#include "vtkDGOperatorEntry.h"
#include "vtkFiltersCellGridModule.h" // For export macro.

namespace vtk
{
namespace basis
{
/// A function space for basis functions defined on corner vertices of cells.
///
/// This function space is analagous to the traditional Lagrange shape functions.
namespace bezier
{
VTK_ABI_NAMESPACE_BEGIN

/// Register basis-function operators for the "Bezier" function space with vtkDGCell.
bool VTKFILTERSCELLGRID_EXPORT RegisterOperators();

VTK_ABI_NAMESPACE_END
} // namespace bezier
} // namespace basis
} // namespace vtk

#endif // Filters_CellGrid_vtkDGBezierOperators_h
