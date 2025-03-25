// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkLabelPointCloud
 * @brief   label (i.e., segment) points based on scalar data value
 *
 * vtkLabelPointCloud labels points with an integer region id based
 * on the input points' scalar data value. This is a simple form of
 * segmentation typically used to convert continuous scalar data into
 * discrete segmentation labels. The input is passed through to the output
 * with the addition of a vtkIntArray (holding the labels) to the output's
 * point data attributes.
 *
 * This utility class may be used improve the performance of Voronoi and
 * Delaunay algorithms, and remove undesirable regions of
 * the tessellation (carve out unimportant space), or identify regions to
 * be tessellated.
 *
 * The filter requires associating data ranges with an integral label id.
 * Also, a value for points considered "outside" of the specified data ranges
 * should be specified. By convention, outside labels are <0. Note that the
 * data ranges can specify both inside and outside labels - this is useful
 * for carving out regions of points.
 *
 * @warning
 * This class has been threaded with vtkSMPTools. Using TBB or other
 * non-sequential type (set in the CMake variable
 * VTK_SMP_IMPLEMENTATION_TYPE) may improve performance significantly.
 *
 * @sa
 * vtkVoronoi2D vtkVoronoi3D vtkDelunay2D vtkDelaunay3D
 * vtkStaticPointLocator vtkLabeledImagePointSampler
 * vtkFillPointCloud
 */

#ifndef vtkLabelPointCloud_h
#define vtkLabelPointCloud_h

#include "vtkFiltersPointsModule.h" // For export macro
#include "vtkPointSetAlgorithm.h"
#include "vtkSmartPointer.h"        // For vtkSmartPointer

VTK_ABI_NAMESPACE_BEGIN

// Used internally for scalar mapping. It associates a data range with
// a label value.
struct MapRangeTuple
{
  double MinRange;
  double MaxRange;
  unsigned int Label;

MapRangeTuple(double minR, double maxR, unsigned int label) :
  MinRange(minR), MaxRange(maxR), Label(label) {}
  bool InRange(double s) const {return (s<=MinRange||s>MaxRange ? false : true);}
};
using MapRangeTuples = std::vector<MapRangeTuple>;


class VTKFILTERSPOINTS_EXPORT vtkLabelPointCloud : public vtkPointSetAlgorithm
{
public:
  ///@{
  /**
   * Standard methods for instantiating, obtaining type information, and
   * printing information.
   */
  static vtkLabelPointCloud* New();
  vtkTypeMacro(vtkLabelPointCloud, vtkPointSetAlgorithm);
  void PrintSelf(ostream& os, vtkIndent indent) override;
  ///@}

  ///@{
  /**
   * Creates one or more labeled regions.  The way to use it is to set an
   * outside label value (any data not in an inside label is assigned this
   * outside label); and then one or more inside labels with a specified
   * range (minRange,maxRange]. Make sure that the inside label ranges are
   * disjoint. (Note: this is effectively a simple segmentation algprithm
   * based on data values.)
   */
  vtkSetMacro(OutsideLabel, int);
  vtkGetMacro(OutsideLabel, int);
  void AddInsideLabel(double minRange, double maxRange, unsigned int labelValue);
  void RemoveAllInsideLabels() { this->RangeTuples.clear(); }
  ///@}

protected:
  vtkLabelPointCloud();
  ~vtkLabelPointCloud() override;

  // Used to map non-integral scalars to integral values (i.e., region labels).
  vtkTypeBool MapScalars;
  int OutsideLabel;
  MapRangeTuples RangeTuples;

  // Support second input
  int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*) override;
  int FillInputPortInformation(int port, vtkInformation* info) override;

private:
  vtkLabelPointCloud(const vtkLabelPointCloud&) = delete;
  void operator=(const vtkLabelPointCloud&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif
