// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGCell.h"
#include "vtkDGArrayParameterIterator.h"
#include "vtkDGAssembleCell.h"
#include "vtkDGOperatorApply.h"
#include "vtkCellGrid.h"
#include "vtkCellGridReader.h"
#include "vtkDGHex.h"
#include "vtkDGTet.h"
#include "vtkDGTri.h"
#include "vtkDataSetAttributes.h"
#include "vtkDoubleArray.h"
#include "vtkFiltersCellGrid.h"
#include "vtkIdTypeArray.h"
#include "vtkIntArray.h"
#include "vtkNew.h"
#include "vtkSmartPointer.h"
#include "vtkTable.h"
#include "vtkTestUtilities.h"
#include "vtkVector.h"

#include <cstdint>

namespace
{

#if 0
double tupleDiffMag(const std::vector<double>& aa, const std::vector<double>& bb, bool& ok)
{
  double diffMag = 0.;
  std::size_t nn = aa.size();
  if (bb.size() < nn)
  {
    nn = bb.size();
    std::cerr << "ERROR: Tuples of different size! (" << aa.size() << " vs " << bb.size() << "\n";
    ok = false;
  }
  for (std::size_t ii = 0; ii < nn; ++ii)
  {
    double compDiff = aa[ii] - bb[ii];
    diffMag += compDiff * compDiff;
  }
  diffMag = std::sqrt(diffMag);
  return diffMag;
}
#endif

bool LoadAndEvaluate(const char* filename,
  const std::vector<std::uint32_t>& testCellIds,
  const std::vector<double>& testCellParameters,
  const std::string& attributeName,
  const std::vector<double>& expectedValues)
{
  using namespace vtk::literals;

  if (!filename)
  {
    return false;
  }
  bool ok = true;

  vtkNew<vtkCellGridReader> reader;
  reader->SetFileName(filename);
  reader->Update();
  delete[] filename; // So ugly.

  auto* grid = vtkCellGrid::SafeDownCast(reader->GetOutputDataObject(0));
  auto cellAtt =
    grid->GetCellAttributeByName(attributeName); // TODO: Try one of every field type we support

  std::cout << "## " << reader->GetFileName() << " attribute \"" << attributeName << "\"\n";
  for (auto cellTypeName : grid->CellTypeArray())
  {
    auto* cellType = vtkDGCell::SafeDownCast(grid->GetCellType(cellTypeName));
    auto* cellIds = const_cast<std::uint32_t*>(testCellIds.data());
    auto* params = const_cast<double*>(testCellParameters.data());
    auto cellTypeInfo = cellAtt->GetCellTypeInfo(cellTypeName);
    auto cellShape = grid->GetShapeAttribute();
    auto cellShapeTypeInfo = cellShape->GetCellTypeInfo(cellTypeName);

    vtkDGOperatorScratch scratch;

    vtkDGArrayParameterIterator<std::uint32_t> iter(cellType, cellAtt, testCellIds.size(), cellIds, params, nullptr);
    // Need operator name to determine number of components for output tuples.
    vtkDGArrayOutputIterator<double> outIter(grid, iter, "Basis"_token);
    // Ctor creates an internal templated member that may be called within a
    // tight loop irrespective of the input and output iterator types.
    vtkDGOperatorPipeline computer(grid, cellType, cellAtt, "Basis"_token);
    for (; !iter->IsDone(); iter->Next(), outIter->Next())
    {
      compute(iter.GetCellId(), iter.GetParameters(), outIter->GetResult());
    }

    vtkDGOperatorEntry* opEntry = cellType->GetOperatorEntry("Basis"_token, cellTypeInfo);
    int numAttFunctions = opEntry->NumberOfFunctions(nullptr); // FIXME: Need to pass fixed parameters.
    scratch.CoeffSize[1] = numAttFunctions;

    vtkDGAssembleCellData<SharedDOF> assySharedDOF(cellType, cellAtt, &scratch);
    vtkDGAssembleCellData<UnsharedDOF> assyUnsharedDOF(cellType, cellAtt, &scratch);
    vtkDGAssembleCellData<Side> assySide(cellType, cellAtt, &scratch);
    vtkDGOperatorScratch shapeScratch;
    vtkDGAssembleCellData<SharedDOF> assyShapeSharedDOF(cellType, cellShape, &shapeScratch);
    vtkDGAssembleCellData<UnsharedDOF> assyShapeUnsharedDOF(cellType, cellShape, &shapeScratch);

    vtkDGOperatorEntry* shapeFunEntry = cellType->GetOperatorEntry("Basis"_token, cellShapeTypeInfo);
    vtkDGOperatorEntry* shapeJacEntry = cellType->GetOperatorEntry("BasisGradient"_token, cellShapeTypeInfo);
    // test(!!opEntry, "Expected to find a non-null Basis operator.");
    std::vector<double> value;
    vtkDGOperatorApply applyOp(cellType, cellAtt, opEntry, &scratch);
    std::vector<double> shapeFunction;
    std::vector<double> shapeGradient;
    std::vector<double> dividedGradient;
    vtkDGOperatorApply applyShapeOp(cellType, cellAtt, shapeJacEntry, &shapeScratch);
    vtkDGOperatorApply applyShapeFnOp(cellType, cellAtt, shapeFunEntry, &shapeScratch);

    bool haveHomogenousCoords = false;
    std::string base;
    double exp;
    int halfspace;
    if (vtkCellAttribute::DecodeSpace(cellShape->GetSpace().Data(), base, exp, halfspace))
    {
      haveHomogenousCoords = (base == "ℝℙ");
    }

    AssemblyMethod meth = cellTypeInfo.DOFSharing.IsValid() ? SharedDOF : UnsharedDOF;
    AssemblyMethod shapeMeth = cellShapeTypeInfo.DOFSharing.IsValid() ? SharedDOF : UnsharedDOF;
    if (meth == SharedDOF)
    {
      if (!cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"))
      {
        // If there are no values named as such, we assume there are
        // arrays named "side0", "side1", … to match individual SideSpecs entries.
        meth = Side;
      }
    }
    std::cout << "Assembly method *** " << static_cast<int>(meth) << " ***\n";
    bool invJac = false;
    bool jacDet = false;
    bool shapeNorm = false;
    switch (cellTypeInfo.FunctionSpace.GetId())
    {
    case "HDIV"_hash:  jacDet = true; shapeNorm = true; break;
    case "HCURL"_hash: invJac = true; shapeNorm = true; break;
    default: break;
    }

    for (; !iter.IsDone(); iter.Next())
    {
      vtkVector3d pp(0., 0., 0.);
      double* pv = iter.GetParameter();
      for (int ii = 0; ii < cellType->GetDimension(); ++ii)
      {
        pp[ii] = pv[ii];
      }
      std::cout << "idx " << iter.GetIndex() << " cell " << iter.GetCellId() << " param " << pp << "\n";
      switch (meth)
      {
      case SharedDOF: assySharedDOF.AssembleCoefficients(iter.GetCellId()); break;
      case UnsharedDOF: assyUnsharedDOF.AssembleCoefficients(iter.GetCellId()); break;
      case Side: assySide.AssembleCoefficients(iter.GetCellId()); break;
      default: { vtkErrorWithObjectMacro(cellAtt, "Unknown assembly method."); } break;
      }
      applyOp.Apply(iter.GetParameterVector(), iter.GetFixedParameters(), value.data());
      scratch.PrintSelf(std::cout, vtkIndent());
      std::cout << "  FunctionValue: ";
      for (std::size_t ii = 0; ii < value.size(); ++ii) { std::cout << " " << value[ii]; }
      std::cout << "\n";
      if (shapeNorm)
      {
        switch (shapeMeth)
        {
        case SharedDOF: assyShapeSharedDOF.AssembleCoefficients(iter.GetCellId()); break;
        case UnsharedDOF: assyShapeUnsharedDOF.AssembleCoefficients(iter.GetCellId()); break;
        default: { vtkErrorWithObjectMacro(cellAtt, "Unknown assembly method."); } break;
        }
        applyShapeOp.Apply(iter.GetParameterVector(), iter.GetFixedParameters(), shapeGradient.data()); // FIXME: iter.GetFixedParameters() is WRONG.
        scratch.PrintSelf(std::cout, vtkIndent());
        std::cout << "  ShapeGradientValue: ";
        for (std::size_t ii = 0; ii < shapeGradient.size(); ++ii) { std::cout << " " << shapeGradient[ii]; }
        std::cout << "\n";
        if (haveHomogenousCoords)
        {
          // Must also evaluate the shape function.
          applyShapeFnOp.Apply(iter.GetParameterVector(), iter.GetFixedParameters(), shapeFunction.data()); // FIXME: iter.GetFixedParameters() is WRONG.
          scratch.PrintSelf(std::cout, vtkIndent());
          std::cout << "  ShapeFunctionValue: ";
          for (std::size_t ii = 0; ii < shapeFunction.size(); ++ii) { std::cout << " " << shapeFunction[ii]; }
          std::cout << "\n";

          // Now transform the "homogenous" Jacobian into one that takes the
          // denominator into account via the chain rule.
          xxx // FIXME URHERE
        }
        if (invJac)
        {
          std::cout << "Compute inverse Jacobian\n";
          // Multiply value by invJac (or if haveHomogenousCoords, by special matrix)
        }
        else if (jacDet)
        {
          std::cout << "Compute Jacobian normalized by determinant\n";
          // Multiply value by jacDet (or if haveHomogenousCoords, by special matrix)
        }
      }
      std::cout << "\n\n";
    }
  }
  std::cout << "\n\n";

  return ok;
}

} // anonymous namespace

int TestNewEval(int argc, char* argv[])
{
  vtkFiltersCellGrid::RegisterCellsAndResponders();
  if (!LoadAndEvaluate(vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/dgHexahedra.dg", 0),
        {  0,            0,            1,               1             },
        {  0., 0., 0.,   1., 0., 0.,  -1.0, 0.5, 0.5,   0.5, 0.5, 0.5 }, "curl1",
        {  0.,           1.,           2.,              3. }))
  {
    return EXIT_FAILURE;
  }

  if (!LoadAndEvaluate(vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/dgHexahedra.dg", 0),
        {  0,            0,            1,               1             },
        {  0., 0., 0.,   1., 0., 0.,  -1.0, 0.5, 0.5,   0.5, 0.5, 0.5 }, "shape",
        {  0.,           1.,           2.,              3. }))
  {
    return EXIT_FAILURE;
  }

  if (!LoadAndEvaluate(vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/dgHexahedra.dg", 0),
        {  0,            0,            1,               1             },
        {  0., 0., 0.,   1., 0., 0.,   1.5, 0.5, 0.5,   2.5, 0.5, 0.5 }, "scalar3",
        {  0.,           1.,           2.,              3. }))
  {
    return EXIT_FAILURE;
  }

  if (!LoadAndEvaluate(vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/dgTetrahedra.dg", 0),
        {  0,            0,            1,               1             },
        {  0., 0., 0.,   1., 0., 0.,   1.5, 0.5, 0.5,   2.5, 0.5, 0.5 }, "scalar3",
        {  0.,           1.,           2.,              3. }))
  {
    return EXIT_FAILURE;
  }

  return EXIT_SUCCESS;
}
