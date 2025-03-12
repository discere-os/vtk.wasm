// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGCell.h"
#include "vtkDGArrayParameterIterator.h"
#include "vtkDGAssembleCell.h"
#include "vtkCellGrid.h"
#include "vtkCellGridReader.h"
#include "vtkDGHex.h"
#include "vtkDGTet.h"
#include "vtkDGTri.h"
#include "vtkDataSetAttributes.h"
#include "vtkDoubleArray.h"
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

  for (auto cellTypeName : grid->CellTypeArray())
  {
    auto* cellType = vtkDGCell::SafeDownCast(grid->GetCellType(cellTypeName));
    auto* cellIds = const_cast<std::uint32_t*>(testCellIds.data());
    auto* params = const_cast<double*>(testCellParameters.data());

    vtkDGArrayParameterIterator<std::uint32_t> iter(cellType, cellAtt, testCellIds.size(), cellIds, params, nullptr);
    vtkDGOperatorScratch scratch;
    vtkDGAssembleCellData<SharedDOF, vtkDGArrayParameterIterator<std::uint32_t>> assySharedDOF(cellType, cellAtt, iter, &scratch);
    vtkDGAssembleCellData<UnsharedDOF, vtkDGArrayParameterIterator<std::uint32_t>> assyUnsharedDOF(cellType, cellAtt, iter, &scratch);
    vtkDGAssembleCellData<Side, vtkDGArrayParameterIterator<std::uint32_t>> assySide(cellType, cellAtt, iter, &scratch);

    auto cellTypeInfo = cellAtt->GetCellTypeInfo(cellTypeName);
    AssemblyMethod meth = cellTypeInfo.DOFSharing.IsValid() ? SharedDOF : UnsharedDOF;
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

    for (; !iter.IsDone(); iter.Next())
    {
      vtkVector3d pp(0., 0., 0.);
      double* pv = iter.GetParameter();
      for (int ii = 0; ii < cellType->GetDimension(); ++ii)
      {
        pp[ii] = pv[ii];
      }
      std::cout << iter.GetIndex() << "  " << iter.GetCellId() << " " << pp << "\n";
      switch (meth)
      {
      case SharedDOF: assySharedDOF.AssembleCoefficients(); break;
      case UnsharedDOF: assyUnsharedDOF.AssembleCoefficients(); break;
      case Side: assySide.AssembleCoefficients(); break;
      default:
        {
          vtkErrorWithObjectMacro(cellAtt, "Unknown assemly method.");
        }
        break;
      }
      scratch.PrintSelf(std::cout, vtkIndent());
    }
  }

  return ok;
}

} // anonymous namespace

int main(int argc, char* argv[])
{
  if (!LoadAndEvaluate(vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/dgHexahedra.dg", 0),
        {  0,            0,            1,               1             },
        {  0., 0., 0.,   1., 0., 0.,   1.5, 0.5, 0.5,   2.5, 0.5, 0.5 }, "scalar1",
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
