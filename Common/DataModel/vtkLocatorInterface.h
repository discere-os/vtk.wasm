// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkLocatorInterface
 * @brief   A variety of classes used for high-performance interface
 *          to spatial locator classes.
 *
 * vtkLocatorInterface provides a set of light-weight classes and structs for
 * interface to various spatial locator classes. These are used so that
 * information can be efficiently transferred between the locator and calling
 * methods.
 *
 * @sa
 * vtkSpatialPointLocator
 */

#ifndef vtkLocatorInterface_h
#define vtkLocatorInterface_h

#include "vtkABINamespace.h"

VTK_ABI_NAMESPACE_BEGIN

/**
 * @class   vtkDist2Tuple
 * @brief   Represent a 2-tuple consisting of a VTK Id, and a distance**2 value.
 *
 * vtkDist2Tuple is used to represent a distance of some entity specified by VTK Id
 * (e.g., typically a point id) to another entity.
 */
struct vtkDist2Tuple
{
  vtkIdType Id;
  double Dist2;
  vtkDist2Tuple()
    : Id(-1)
    , Dist2(0)
  {
  }
  vtkDist2Tuple(vtkIdType id, double d2)
    : Id(id)
    , Dist2(d2)
  {
  }

  // Support sort operation from smallest to largest.
  bool operator<(const vtkDist2Tuple& tuple) const { return Dist2 < tuple.Dist2; }
};

/**
 * @class   vtkDist2TupleArray
 * @brief   Represent an array of vtkDist2Tuples. It derives from
 *          std::vector<vtkDist2Tuple>.
 *          .
 *
 * vtkDist2TupleArray is shorthand for std::vector<vtkDist2Tuple>. It can be readily used
 * in wrapped VTK interfaces.
 */
struct vtkDist2TupleArray : public std::vector<vtkDist2Tuple>
{
};
typedef std::vector<vtkDist2Tuple> vtkDist2TupleType;
typedef std::vector<vtkDist2Tuple>::iterator vtkDist2TupleIterator;


VTK_ABI_NAMESPACE_END
#endif
// VTK-HeaderTest-Exclude: vtkLocatorInterface.h
