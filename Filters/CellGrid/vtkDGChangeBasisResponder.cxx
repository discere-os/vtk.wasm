// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGChangeBasisResponder.h"

#include "vtkCellAttribute.h"
#include "vtkCellGrid.h"
#include "vtkCellGridChangeBasis.h"
#include "vtkDGHex.h"
#include "vtkDGInterpolateCalculator.h"
#include "vtkDGLagrangePoints.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDGTet.h"
#include "vtkDataSetAttributes.h"
#include "vtkDoubleArray.h"
#include "vtkFixedParameterProducer.h"
#include "vtkIdTypeArray.h"
#include "vtkObjectFactory.h"
#include "vtkSMPThreadLocal.h"
#include "vtkSMPTools.h"
#include "vtkStringToken.h"
#include "vtkTypeInt64Array.h"

#include "vtk_eigen.h"
#include VTK_EIGEN(Eigen)

#include <algorithm>
#include <unordered_set>

VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

vtkStandardNewMacro(vtkDGChangeBasisResponder);

bool vtkDGChangeBasisResponder::Query(
  vtkCellGridChangeBasis::Query* request, vtkCellMetadata* cellType, vtkCellGridResponders* caches)
{
  bool result = false;
  auto* dgCell = vtkDGCell::SafeDownCast(cellType);
  if (!dgCell) { return result; }

  switch (static_cast<vtkCellGridChangeBasis::Query::PassType>(request->GetPass()))
  {
  case vtkCellGridChangeBasis::Query::PassType::ChangeBasis:
    result = this->ChangeBasis(request, dgCell, caches);
    break;
  case vtkCellGridChangeBasis::Query::PassType::ReconcileDOF:
    result = this->ReconcileDOF(request, dgCell, caches);
    break;
  }
  return result;
}

bool vtkDGChangeBasisResponder::ChangeBasis(
  vtkCellGridChangeBasis::Query* request, vtkDGCell* cellType, vtkCellGridResponders* caches)
{
  (void)caches;

  if (request->GetSourceFunctionSpace() != "HGRAD"_token &&
    request->GetTargetFunctionSpace() != "HGRAD"_token)
  {
    vtkErrorMacro("Currently only conversion to/from HGRAD function spaces is supported.");
    return false;
  }

  std::string cellTypeName = cellType->GetClassName();
  vtkStringToken cellTypeToken(cellTypeName);
  if (cellType->GetParameterSpaceType() == vtkDGCell::ShapeType::Null ||
    request->GetSourceOrder() == 0 && request->GetTargetOrder() == 0)
  {
    // Values at vertices and constant functions never need to change coefficients
    // since they are constrained to produce exactly the value specified by all bases.
    return true;
  }

  auto* attribute = request->GetCellAttribute();
  if (!attribute)
  {
    attribute = cellType->GetCellGrid()->GetShapeAttribute();
  }
  auto cellTypeInfo = attribute->GetCellTypeInfo(cellTypeToken);
  if (cellTypeInfo.FunctionSpace != request->GetSourceFunctionSpace() ||
    cellTypeInfo.Basis != request->GetSourceBasis() ||
    cellTypeInfo.Order != request->GetSourceOrder())
  {
    // The attribute does not match the expected function space.
    return true;
  }

  auto it = cellTypeInfo.ArraysByRole.find("values");
  if (it == cellTypeInfo.ArraysByRole.end() || !vtkDataArray::SafeDownCast(it->second))
  {
    vtkErrorMacro("No array in \"values\" role or the array was not a vtkDataArray.");
    return false;
  }
  auto* values = vtkDataArray::SafeDownCast(it->second);
  if (cellTypeInfo.DOFSharing.IsValid())
  {
    request->GetDOFMap()[values].Responsible = cellTypeToken;
    request->GetDOFMap()[values].Values.resize(values->GetNumberOfTuples());
  }

  int nc = values->GetNumberOfComponents();
  auto* basisOp = cellType->GetOperatorEntry("Basis"_token, cellTypeInfo);
  bool dofSharing = cellTypeInfo.DOFSharing.IsValid();

  auto fixedParamProducer = caches->AttributeCalculator<vtkFixedParameterProducer>(
    cellType, attribute, cellType->GetAttributeTags(attribute));
  auto opParams = fixedParamProducer->GetFixedParameters();
  if (auto orderParams = std::dynamic_pointer_cast<vtkDGOperatorEntry::OrderParameters>(opParams))
  {
    auto order = (*orderParams)[0];
    for (int dim = 1; dim < orderParams->Dimension(); ++dim)
    {
      if ((*orderParams)[dim] != order)
      {
        vtkErrorMacro("Anisotropic order " << (*orderParams)[dim] << " != " << order << " unsupported.");
        return false;
      }
    }
  }

  // nbf = number of basis functions.
  // ncpb = number of components per basis function:
  int order = opParams ? opParams->GetIntegerProperty("OrderI"_token) : cellTypeInfo.Order;
  int nbf = basisOp->NumberOfFunctions(opParams.get());
  int tbs = nbf * basisOp->OperatorSize;
  int ncpb = (dofSharing ? nc : nc / nbf);
  bool ok = true;

  // Create a matrix to relate the basis functions.
  // This only works when HGRAD is the source (or destination)
  // as that forces the left- (or right-) hand side to exactly
  // match DOF values at the uniformly-spaced points.
  vtkNew<vtkDGLagrangePoints> lp;
  auto lagrangePoints = lp->Prepare<vtkDGLagrangePoints>(cellType, attribute);
  std::vector<std::vector<double>> parameters;
  lagrangePoints->GetParameters(parameters);
  int numParams = static_cast<int>(parameters.size());
  // std::vector<double> matrix(tbs * numParams);
  std::vector<double> basis(tbs);
  Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic> matrix(numParams, tbs);
  for (int ii = 0; ii <= numParams; ++ii)
  {
    auto& param(parameters[ii]);
    std::array<double, 3> pcoords{ 0., 0., 0. };
    int jj = 0;
    for (const auto& val : param)
    {
      pcoords[jj++] = val;
    }
    basisOp->Op(pcoords, basis, opParams.get());
    for (jj = 0; jj < tbs; ++jj)
    {
      matrix(ii, jj) = basis[jj];
    }
  }
  Eigen::HouseholderQR<Eigen::Matrix3d> solver(matrix);
  // XXX FIXME URHERE.
  // Eigen::Vector3d edelt(delta[0], delta[1], delta[2]);
  // auto xx = solver.solve(edelt);

  return ok;
}

bool vtkDGChangeBasisResponder::ReconcileDOF(
  vtkCellGridChangeBasis::Query* request, vtkDGCell* cellType, vtkCellGridResponders* caches)
{
  (void)caches;
  if (cellType->GetParameterSpaceType() == vtkDGCell::ShapeType::Null ||
    request->GetSourceOrder() == 0 && request->GetTargetOrder() == 0)
  {
    // Values at vertices and constant functions never need to change coefficients
    // since they are constrained to produce exactly the value specified by all bases.
    return true;
  }

  std::string cellTypeName = cellType->GetClassName();
  vtkStringToken cellTypeToken(cellTypeName);

  bool ok = true;
  auto& dofMap = request->GetDOFMap();
  for (const auto& entry : dofMap)
  {
    if (entry.second.Responsible == cellTypeToken)
    {
    }
  }
  return ok;
}

VTK_ABI_NAMESPACE_END
