// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkCellGrid.h"
#include "vtkDGEdge.h"
#include "vtkDGHex.h"
#include "vtkDGPyr.h"
#include "vtkDGQuad.h"
#include "vtkDGTet.h"
#include "vtkDGTri.h"
#include "vtkDGVert.h"
#include "vtkDGWdg.h"
#include "vtkFiltersCellGrid.h"
#include "vtkReferenceCell.h"
#include "vtkCellGridResponders.h"
#include "vtkNew.h"
#include "vtkSmartPointer.h"
#include "vtkDoubleArray.h"
#include "vtkTypeFloat32Array.h"
#include "vtkTypeInt32Array.h"
#include "vtkIntArray.h"
#include "vtkCellGridWriter.h"
#include "vtkDataSetAttributes.h"

#include <sstream>

using namespace vtk::literals;

namespace
{

using Classification = vtkReferenceCell::Classification;

constexpr auto eps = std::numeric_limits<double>::epsilon();

bool test(bool ok, const std::string& msg)
{
  if (!ok)
  {
    std::cerr << "ERROR: " << msg << "\n";
  }
  return ok;
}

struct PointTest
{
  std::vector<double> TestPoint;
  int SidesOfDimension;
  std::vector<double> ClosestPoint;
  int ClosestSide;
  double DistanceToSide;
};

template<typename CellType>
bool TestReferenceCell(const std::vector<PointTest>& testPoints)
{
  vtkNew<CellType> cell;
  vtkNew<vtkCellAttribute> dummy;
  auto refCell = cell->GetResponders()->template AttributeCalculator<vtkReferenceCell>(
    cell, dummy, cell->GetAttributeTags(dummy));
  if (!refCell)
  {
    vtkErrorWithObjectMacro(cell,
      "No reference-cell calculator for " << cell->GetClassName() << ".");
    return false;
  }

  // Make a cell grid to hold lines from test points to the nearest point.
  vtkNew<vtkCellGrid> testLines;
  auto* edges = testLines->AddCellMetadata<vtkDGEdge>();
  vtkNew<vtkDoubleArray> points;
  points->SetName("testPoints");
  points->SetNumberOfComponents(cell->GetDimension());
  points->SetNumberOfTuples(testPoints.size() * 2);
  vtkNew<vtkTypeInt32Array> conn;
  conn->SetName("testConn");
  conn->SetNumberOfComponents(2);
  conn->SetNumberOfTuples(testPoints.size());
  edges->GetCellSpec().Connectivity = conn.GetPointer();
  edges->GetCellSpec().SourceShape = vtkDGCell::Shape::Edge;
  testLines->GetAttributes("coords")->SetScalars(points);
  testLines->GetAttributes("vtkDGEdge")->SetScalars(conn);

  // Make a shape attribute for the cell grid.
  vtkNew<vtkCellAttribute> shape;
  shape->Initialize("shape", "ℝ³", 3);
  vtkCellAttribute::CellTypeInfo shapeInfo;
  shapeInfo.DOFSharing = "coords"_token;
  shapeInfo.FunctionSpace = "HGRAD"_token;
  shapeInfo.Order = 1;
  shapeInfo.Basis = "C"_token;
  shapeInfo.ArraysByRole["connectivity"] = conn;
  shapeInfo.ArraysByRole["values"] = points;
  shape->SetCellTypeInfo("vtkDGEdge"_token, shapeInfo);
  testLines->SetShapeAttribute(shape);

  // Make a side-id attribute for the cell grid.
  vtkNew<vtkIntArray> sideIdArray;
  sideIdArray->SetName("side id");
  sideIdArray->SetNumberOfTuples(testPoints.size());
  testLines->GetAttributes("vtkDGEdge"_token)->AddArray(sideIdArray);
  vtkNew<vtkCellAttribute> sideId;
  sideId->Initialize("sideId", "ℤ", 1);
  vtkCellAttribute::CellTypeInfo sideIdInfo;
  sideIdInfo.FunctionSpace = "constant"_token;
  sideIdInfo.Order = 0;
  sideIdInfo.Basis = "C"_token;
  sideIdInfo.ArraysByRole["values"] = sideIdArray;
  sideId->SetCellTypeInfo("vtkDGEdge"_token, sideIdInfo);
  testLines->AddCellAttribute(sideId);

  // Now iterate over test points and add an edge into the
  // output cell grid; the edge goes from the input point
  // to the closest point on the requested type of side.
  bool ok = true;
  vtkTypeInt32 ii = 0;
  // clang-format off
  for (const auto& testRec : testPoints)
  {
    std::vector<double> closestPoint;
    double distanceToSide;
    int closestSide = -2;
    auto pointClass = refCell->ClosestSide(
      testRec.TestPoint, closestPoint, closestSide, testRec.SidesOfDimension, &distanceToSide);
    // Store the results of the closest-point search in the \a testLines cell-grid:
    points->SetTuple(2 * ii, testRec.TestPoint.data());
    points->SetTuple(2 * ii + 1, closestPoint.data());
    std::array<vtkTypeInt32, 2> cellConn{ 2 * ii, 2 * ii + 1 };
    conn->SetTypedTuple(ii, cellConn.data());
    sideIdArray->SetTypedTuple(ii, &closestSide);
    // Print out the results of the closest-point search.
    std::cout
      << ii
      << " testPoint " << testRec.TestPoint[0] << " " << testRec.TestPoint[1] << " " << testRec.TestPoint[2] << "  "
      << (pointClass == Classification::Inside ? "in" : (pointClass == Classification::Outside ? "out" : "on")) << " "
      << "closestPoint " << closestPoint[0] << " " << closestPoint[1] << " " << closestPoint[2] << " "
      << "closestSide " << std::dec << closestSide << " "
      << "distanceToSide " << distanceToSide << "\n";
    ++ii;

    ok &= test(testRec.ClosestSide == closestSide, "Closest side is incorrect.");
    ok &= test(std::abs(testRec.DistanceToSide - distanceToSide) < 1e-12, "Distance to side is off.");
    for (int jj = 0; jj < 3; ++jj)
    {
      ok &= test(std::abs(testRec.ClosestPoint[jj] - closestPoint[jj]) < 1e-12,
        "Closest point does not match.");
    }
  }
  // clang-format on
  vtkNew<vtkCellGridWriter> wri;
  wri->SetInputDataObject(0, testLines.GetPointer());
  std::ostringstream tfile;
  tfile << "ClosestPoints-" << cell->GetClassName() << ".dg";
  wri->SetFileName(tfile.str().c_str());
  wri->Write();
  return ok;
}

} // anonymous namespace

int TestCellGridReferenceCell(int vtkNotUsed(argc), char* vtkNotUsed(argv)[])
{
  vtkFiltersCellGrid::RegisterCellsAndResponders();
  // clang-format off
  std::vector<PointTest> testPointsHex{
#if 0
    // dead center
    { {  0.0,  0.0,  0.0 },       2, { -1.0,  0.0,  0.0 },  3, -1.                  }, //   0
    { {  0.0,  0.0,  0.0 },       1, { -1.0,  0.0,  1.0 }, 17, -1.41421356237309515 }, //   1
    { {  0.0,  0.0,  0.0 },       0, { -1.0,  1.0,  1.0 }, 25, -1.73205080756887719 }, //   2

    // on surface (vertex)
    // -- nearest face
    { { -1.0, -1.0, -1.0 },       2, { -1.0, -1.0, -1.0 },  3,  0.                  }, //   3
    { {  1.0, -1.0, -1.0 },       2, {  1.0, -1.0, -1.0 },  1,  0.                  }, //   4
    { {  1.0,  1.0, -1.0 },       2, {  1.0,  1.0, -1.0 },  1,  0.                  }, //   5
    { { -1.0,  1.0, -1.0 },       2, { -1.0,  1.0, -1.0 },  3,  0.                  }, //   6
    { { -1.0, -1.0,  1.0 },       2, { -1.0, -1.0,  1.0 },  3,  0.                  }, //   7
    { {  1.0, -1.0,  1.0 },       2, {  1.0, -1.0,  1.0 },  1,  0.                  }, //   8
    { {  1.0,  1.0,  1.0 },       2, {  1.0,  1.0,  1.0 },  1,  0.                  }, //   9
    { { -1.0,  1.0,  1.0 },       2, { -1.0,  1.0,  1.0 },  3,  0.                  }, //  10
    // -- nearest edge
    { { -1.0, -1.0, -1.0 },       1, { -1.0, -1.0, -1.0 },  9,  0.                  }, //  11
    { {  1.0, -1.0, -1.0 },       1, {  1.0, -1.0, -1.0 },  7,  0.                  }, //  12
    { {  1.0,  1.0, -1.0 },       1, {  1.0,  1.0, -1.0 },  7,  0.                  }, //  13
    { { -1.0,  1.0, -1.0 },       1, { -1.0,  1.0, -1.0 },  9,  0.                  }, //  14
    { { -1.0, -1.0,  1.0 },       1, { -1.0, -1.0,  1.0 }, 17,  0.                  }, //  15
    { {  1.0, -1.0,  1.0 },       1, {  1.0, -1.0,  1.0 }, 15,  0.                  }, //  16
    { {  1.0,  1.0,  1.0 },       1, {  1.0,  1.0,  1.0 }, 15,  0.                  }, //  17
    { { -1.0,  1.0,  1.0 },       1, { -1.0,  1.0,  1.0 }, 17,  0.                  }, //  18
    // -- nearest vertex
    { { -1.0, -1.0, -1.0 },       0, { -1.0, -1.0, -1.0 }, 18,  0.                  }, //  19
    { {  1.0, -1.0, -1.0 },       0, {  1.0, -1.0, -1.0 }, 19,  0.                  }, //  20
    { {  1.0,  1.0, -1.0 },       0, {  1.0,  1.0, -1.0 }, 20,  0.                  }, //  21
    { { -1.0,  1.0, -1.0 },       0, { -1.0,  1.0, -1.0 }, 21,  0.                  }, //  22
    { { -1.0, -1.0,  1.0 },       0, { -1.0, -1.0,  1.0 }, 22,  0.                  }, //  23
    { {  1.0, -1.0,  1.0 },       0, {  1.0, -1.0,  1.0 }, 23,  0.                  }, //  24
    { {  1.0,  1.0,  1.0 },       0, {  1.0,  1.0,  1.0 }, 24,  0.                  }, //  25
    { { -1.0,  1.0,  1.0 },       0, { -1.0,  1.0,  1.0 }, 25,  0.                  }, //  26

    // on surface (edge)
    { {  0.0, -1.0 + eps, -1.0 }, 2, {  0.0, -1.0, -1.0 },  0, -eps                 }, //  27
    { {  1.0 - eps,  0.0, -1.0 }, 2, {  1.0,  0.0, -1.0 },  1, -eps                 }, //  28
    { {  0.0,  1.0 - eps, -1.0 }, 2, {  0.0,  1.0, -1.0 },  2, -eps                 }, //  29
    { { -1.0 + eps,  0.0, -1.0 }, 2, { -1.0,  0.0, -1.0 },  3, -eps                 }, //  30

    { {  0.0, -1.0 + eps,  1.0 }, 2, {  0.0, -1.0,  1.0 },  0, -eps                 }, //  31
    { {  1.0 - eps,  0.0,  1.0 }, 2, {  1.0,  0.0,  1.0 },  1, -eps                 }, //  32
    { {  0.0,  1.0 - eps,  1.0 }, 2, {  0.0,  1.0,  1.0 },  2, -eps                 }, //  33
    { { -1.0 + eps,  0.0,  1.0 }, 2, { -1.0,  0.0,  1.0 },  3, -eps                 }, //  34

    { { -1.0 + eps, -1.0,  0.0 }, 2, { -1.0, -1.0,  0.0 },  3, -eps                 }, //  35
    { {  1.0, -1.0 + eps,  0.0 }, 2, {  1.0, -1.0,  0.0 },  1, -eps                 }, //  36
    { {  1.0 - eps,  1.0,  0.0 }, 2, {  1.0,  1.0,  0.0 },  1, -eps                 }, //  37
    { { -1.0,  1.0 - eps,  0.0 }, 2, { -1.0,  1.0,  0.0 },  3, -eps                 }, //  38

    // on surface (face)
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  39
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  40
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  41
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  42
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  43
    { {  0.0, -1.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  0.                  }, //  44

    // inside, off center
    { { -0.5,  0.0,  0.0 },       2, { -1.0,  0.0,  0.0 },  3, -0.5                 }, //  45
    { {  0.5,  0.0,  0.0 },       2, {  1.0,  0.0,  0.0 },  1, -0.5                 }, //  46
    { {  0.0, -0.5,  0.0 },       2, {  0.0, -1.0,  0.0 },  0, -0.5                 }, //  47
    { {  0.0,  0.5,  0.0 },       2, {  0.0,  1.0,  0.0 },  2, -0.5                 }, //  48
    { {  0.0,  0.0, -0.5 },       2, {  0.0,  0.0, -1.0 },  4, -0.5                 }, //  49
    { {  0.0,  0.0,  0.5 },       2, {  0.0,  0.0,  1.0 },  5, -0.5                 }, //  50

    // outside, face center
    // -- closest face
    { { -2.0,  0.0,  0.0 },       2, { -1.0,  0.0,  0.0 },  3,  1.                  }, //  51
    { {  2.0,  0.0,  0.0 },       2, {  1.0,  0.0,  0.0 },  1,  1.                  }, //  52
    { {  0.0, -2.0,  0.0 },       2, {  0.0, -1.0,  0.0 },  0,  1.                  }, //  53
    { {  0.0,  2.0,  0.0 },       2, {  0.0,  1.0,  0.0 },  2,  1.                  }, //  54
    { {  0.0,  0.0, -2.0 },       2, {  0.0,  0.0, -1.0 },  4,  1.                  }, //  55
    { {  0.0,  0.0,  2.0 },       2, {  0.0,  0.0,  1.0 },  5,  1.                  }, //  56
#endif

    // outside, off center
    // -- closest edge
    { { -2.0,  0.0,  0.5 },       1, { -1.0, -1.0,  0.5 }, 10,  1.41421356237309515 }, //  57
    { { -2.0,  0.5,  0.0 },       1, { -1.0,  0.5, -1.0 }, 17,  1.41421356237309515 }, //  58
    { { -2.0,  0.0, -0.5 },       1, { -1.0, -1.0, -0.5 },  9,  1.41421356237309515 }, //  59
    { { -2.0, -0.5,  0.0 },       1, { -1.0, -0.5,  0.0 }, 12,  1.41421356237309515 }, //  60

    { {  2.0,  0.0,  0.5 },       1, {  1.0,  0.0,  0.5 }, 13,  1.41421356237309515 }, //  61
    { {  2.0,  0.5,  0.0 },       1, {  1.0,  0.5,  0.0 },  7,  1.41421356237309515 }, //  62
    { {  2.0,  0.0, -0.5 },       1, {  1.0,  0.0, -0.5 }, 15,  1.41421356237309515 }, //  63
    { {  2.0, -0.5,  0.0 },       1, {  1.0, -0.5,  0.0 }, 11,  1.41421356237309515 }, //  64

    { {  0.5, -2.0,  0.0 },       1, {  0.5, -1.0,  0.0 }, 14,  1.41421356237309515 }, //  65
    { {  0.0, -2.0,  0.5 },       1, {  0.0, -1.0,  0.5 }, 11,  1.41421356237309515 }, //  66
    { { -0.5, -2.0,  0.0 },       1, { -0.5, -1.0,  0.0 },  6,  1.41421356237309515 }, //  67
    { {  0.0, -2.0, -0.5 },       1, {  0.0, -1.0, -0.5 }, 10,  1.41421356237309515 }, //  68

    { { -0.5,  2.0, -0.5 },       1, { -0.5,  1.0, -0.5 }, 13,  1.                  }, //  69
    { { -0.5,  2.0,  0.5 },       1, { -0.5,  1.0,  0.5 }, 13,  1.                  }, //  70
    { {  0.5,  2.0,  0.5 },       1, {  0.5,  1.0,  0.5 }, 16,  1.                  }, //  71
    { {  0.5,  2.0, -0.5 },       1, {  0.5,  1.0, -0.5 }, 16,  1.                  }, //  72

    { { -0.5, -0.5, -2.0 },       1, { -0.5, -0.5, -1.0 },  7,  1.                  }, //  73
    { {  0.5, -0.5, -2.0 },       1, {  0.5, -0.5, -1.0 },  8,  1.                  }, //  74
    { {  0.5,  0.5, -2.0 },       1, {  0.5,  0.5, -1.0 },  8,  1.                  }, //  75
    { { -0.5,  0.5, -2.0 },       1, { -0.5,  0.5, -1.0 },  7,  1.                  }, //  76

    { { -0.5, -0.5,  2.0 },       1, { -0.5, -0.5,  1.0 }, 15,  1.                  }, //  77
    { {  0.5, -0.5,  2.0 },       1, {  0.5, -0.5,  1.0 }, 15,  1.                  }, //  78
    { {  0.5,  0.5,  2.0 },       1, {  0.5,  0.5,  1.0 }, 16,  1.                  }, //  79
    { { -0.5,  0.5,  2.0 },       1, { -0.5,  0.5,  1.0 }, 16,  1.                  }, //  80

    // -- closest vertex
    { { -2.0, -0.5, -0.5 },       0, { -1.0, -1.0, -1.0 }, 18,  1.224744871391589   }, // 
    { { -2.0,  0.5, -0.5 },       0, { -1.0,  1.0, -1.0 }, 21,  1.224744871391589   }, // 
    { { -2.0,  0.5,  0.5 },       0, { -1.0,  1.0,  1.0 }, 25,  1.224744871391589   }, // 
    { { -2.0, -0.5,  0.5 },       0, { -1.0, -1.0,  1.0 }, 22,  1.224744871391589   }, // 

    { {  2.0, -0.5, -0.5 },       0, {  1.0, -1.0, -1.0 }, 19,  1.224744871391589   }, // 
    { {  2.0,  0.5, -0.5 },       0, {  1.0,  1.0, -1.0 }, 20,  1.224744871391589   }, // 
    { {  2.0,  0.5,  0.5 },       0, {  1.0,  1.0,  1.0 }, 24,  1.224744871391589   }, // 
    { {  2.0, -0.5,  0.5 },       0, {  1.0, -1.0,  1.0 }, 23,  1.224744871391589   }, // 

    { { -0.5, -2.0, -0.5 },       0, { -1.0, -1.0, -1.0 }, 18,  1.224744871391589   }, // 
    { { -0.5, -2.0,  0.5 },       0, { -1.0, -1.0,  1.0 }, 22,  1.224744871391589   }, // 
    { {  0.5, -2.0,  0.5 },       0, {  1.0, -1.0,  1.0 }, 23,  1.224744871391589   }, // 
    { {  0.5, -2.0, -0.5 },       0, {  1.0, -1.0, -1.0 }, 19,  1.224744871391589   }, // 

    { { -0.5,  2.0, -0.5 },       0, { -1.0,  1.0, -1.0 }, 21,  1.224744871391589   }, // 
    { { -0.5,  2.0,  0.5 },       0, { -1.0,  1.0,  1.0 }, 25,  1.224744871391589   }, // 
    { {  0.5,  2.0,  0.5 },       0, {  1.0,  1.0,  1.0 }, 24,  1.224744871391589   }, // 
    { {  0.5,  2.0, -0.5 },       0, {  1.0,  1.0, -1.0 }, 20,  1.224744871391589   }, // 

    { { -0.5, -0.5, -2.0 },       0, { -1.0, -1.0, -1.0 }, 18,  1.224744871391589   }, // 
    { {  0.5, -0.5, -2.0 },       0, {  1.0, -1.0, -1.0 }, 19,  1.224744871391589   }, // 
    { {  0.5,  0.5, -2.0 },       0, {  1.0,  1.0, -1.0 }, 20,  1.224744871391589   }, // 
    { { -0.5,  0.5, -2.0 },       0, { -1.0,  1.0, -1.0 }, 21,  1.224744871391589   }, // 

    { { -0.5, -0.5,  2.0 },       0, { -1.0, -1.0,  1.0 }, 22,  1.224744871391589   }, // 
    { {  0.5, -0.5,  2.0 },       0, {  1.0, -1.0,  1.0 }, 23,  1.224744871391589   }, // 
    { {  0.5,  0.5,  2.0 },       0, {  1.0,  1.0,  1.0 }, 24,  1.224744871391589   }, // 
    { { -0.5,  0.5,  2.0 },       0, { -1.0,  1.0,  1.0 }, 25,  1.224744871391589   }, // 

    // outside, edge center
    // -- closest face
    { { -2.0,  0.0, -2.0 },       2, { -1.0,  0.0, -1.0 },  3,  1.41421356237309515 }, // 
    { { -2.0, -2.0,  0.0 },       2, { -1.0, -1.0,  0.0 },  3,  1.41421356237309515 }, // 
    { { -2.0,  0.0,  2.0 },       2, { -1.0,  0.0,  1.0 },  3,  1.41421356237309515 }, // 
    { { -2.0,  2.0,  0.0 },       2, { -1.0,  1.0,  0.0 },  3,  1.41421356237309515 }, // 
    { {  0.0, -2.0, -2.0 },       2, {  0.0, -1.0, -1.0 },  0,  1.41421356237309515 }, // 
    { {  0.0, -2.0,  2.0 },       2, {  0.0, -1.0,  1.0 },  0,  1.41421356237309515 }, // 
    { {  0.0,  2.0, -2.0 },       2, {  0.0,  1.0, -1.0 },  2,  1.41421356237309515 }, // 
    { {  0.0,  2.0,  2.0 },       2, {  0.0,  1.0,  1.0 },  2,  1.41421356237309515 }, // 
    { {  2.0,  0.0, -2.0 },       2, {  1.0,  0.0, -1.0 },  1,  1.41421356237309515 }, // 
    { {  2.0, -2.0,  0.0 },       2, {  1.0, -1.0,  0.0 },  1,  1.41421356237309515 }, // 
    { {  2.0,  0.0,  2.0 },       2, {  1.0,  0.0,  1.0 },  1,  1.41421356237309515 }, // 
    { {  2.0,  2.0,  0.0 },       2, {  1.0,  1.0,  0.0 },  1,  1.41421356237309515 }, // 
    // -- closest edge
    { { -2.0,  0.0, -2.0 },       1, { -1.0,  0.0, -1.0 },  9,  1.41421356237309515 }, // 
    { { -2.0, -2.0,  0.0 },       1, { -1.0, -1.0,  0.0 }, 10,  1.41421356237309515 }, // 
    { { -2.0,  0.0,  2.0 },       1, { -1.0,  0.0,  1.0 }, 17,  1.41421356237309515 }, // 
    { { -2.0,  2.0,  0.0 },       1, { -1.0,  1.0,  0.0 }, 12,  1.41421356237309515 }, // 
    { {  0.0, -2.0, -2.0 },       1, {  0.0, -1.0, -1.0 },  6,  1.41421356237309515 }, // 
    { {  0.0, -2.0,  2.0 },       1, {  0.0, -1.0,  1.0 }, 14,  1.41421356237309515 }, // 
    { {  0.0,  2.0, -2.0 },       1, {  0.0,  1.0, -1.0 },  8,  1.41421356237309515 }, // 
    { {  0.0,  2.0,  2.0 },       1, {  0.0,  1.0,  1.0 }, 16,  1.41421356237309515 }, // 
    { {  2.0,  0.0, -2.0 },       1, {  1.0,  0.0, -1.0 },  7,  1.41421356237309515 }, // 
    { {  2.0, -2.0,  0.0 },       1, {  1.0, -1.0,  0.0 }, 11,  1.41421356237309515 }, // 
    { {  2.0,  0.0,  2.0 },       1, {  1.0,  0.0,  1.0 }, 15,  1.41421356237309515 }, // 
    { {  2.0,  2.0,  0.0 },       1, {  1.0,  1.0,  0.0 }, 13,  1.41421356237309515 }, // 

    // outside, corners
    // -- closest face
    { { -2.0, -2.0, -2.0 },       2, { -1.0, -1.0, -1.0 },  3,  1.73205080756887719 },
    { {  2.0, -2.0, -2.0 },       2, {  1.0, -1.0, -1.0 },  1,  1.73205080756887719 },
    { {  2.0,  2.0, -2.0 },       2, {  1.0,  1.0, -1.0 },  1,  1.73205080756887719 },
    { { -2.0,  2.0, -2.0 },       2, { -1.0,  1.0, -1.0 },  3,  1.73205080756887719 },
    { { -2.0, -2.0,  2.0 },       2, { -1.0, -1.0,  1.0 },  3,  1.73205080756887719 },
    { {  2.0, -2.0,  2.0 },       2, {  1.0, -1.0,  1.0 },  1,  1.73205080756887719 },
    { {  2.0,  2.0,  2.0 },       2, {  1.0,  1.0,  1.0 },  1,  1.73205080756887719 },
    { { -2.0,  2.0,  2.0 },       2, { -1.0,  1.0,  1.0 },  3,  1.73205080756887719 },
    // -- closest vertex
    { { -2.0, -2.0, -2.0 },       0, { -1.0, -1.0, -1.0 }, 18,  1.73205080756887719 },
    { {  2.0, -2.0, -2.0 },       0, {  1.0, -1.0, -1.0 }, 19,  1.73205080756887719 },
    { {  2.0,  2.0, -2.0 },       0, {  1.0,  1.0, -1.0 }, 20,  1.73205080756887719 },
    { { -2.0,  2.0, -2.0 },       0, { -1.0,  1.0, -1.0 }, 21,  1.73205080756887719 },
    { { -2.0, -2.0,  2.0 },       0, { -1.0, -1.0,  1.0 }, 22,  1.73205080756887719 },
    { {  2.0, -2.0,  2.0 },       0, {  1.0, -1.0,  1.0 }, 23,  1.73205080756887719 },
    { {  2.0,  2.0,  2.0 },       0, {  1.0,  1.0,  1.0 }, 24,  1.73205080756887719 },
    { { -2.0,  2.0,  2.0 },       0, { -1.0,  1.0,  1.0 }, 25,  1.73205080756887719 }
  };

  if (
    // !TestDGCellType<vtkDGEdge>(vtkDGCell::ShapeType::Prismatic) ||
    !TestReferenceCell<vtkDGHex>(testPointsHex)  // ||
    // !TestDGCellType<vtkDGPyr>(vtkDGCell::ShapeType::Mixed) ||
    // !TestDGCellType<vtkDGQuad>(vtkDGCell::ShapeType::Prismatic) ||
    // !TestDGCellType<vtkDGTet>(vtkDGCell::ShapeType::Barycentric) ||
    // !TestDGCellType<vtkDGTri>(vtkDGCell::ShapeType::Barycentric) ||
    // !TestDGCellType<vtkDGVert>(vtkDGCell::ShapeType::Null) ||
    // !TestDGCellType<vtkDGWdg>(vtkDGCell::ShapeType::Mixed)
    )
  {
    return EXIT_FAILURE;
  }
  // clang-format on

  return EXIT_SUCCESS;
}
