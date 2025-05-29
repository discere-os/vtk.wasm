// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkPNSubdivisionFilter.h"

#include "vtkCell.h"
#include "vtkCellArray.h"
#include "vtkCellArrayIterator.h"
#include "vtkCellIterator.h"
#include "vtkEdgeTable.h"
#include "vtkExtractEdges.h" // For ivar.
#include "vtkInformation.h"
#include "vtkInformationVector.h"
#include "vtkMath.h"
#include "vtkObjectFactory.h"
#include "vtkPNCurve.h"
#include "vtkPNTriangle.h"
#include "vtkPointData.h"
#include "vtkPolyData.h"
#include "vtkPolyDataNormals.h"
#include "vtkSMPTools.h"
#include "vtkSmartPointer.h"
#include "vtkStreamingDemandDrivenPipeline.h"

#include <map>
#include <array>
#include <vector>
#include <utility>
#include <functional>

VTK_ABI_NAMESPACE_BEGIN

namespace
{

template<typename EdgeMap>
std::function<vtkIdType(int)> lookupEdge(vtkIdType p0, vtkIdType p1, const EdgeMap& edgeData)
{
  if (p0 < p1)
  {
    const typename EdgeMap::mapped_type& ids(edgeData.at(std::make_pair(p0, p1)));
    // Iterate forward
    return [&ids](int ii) { return ids[ii]; };
  }
  else // p1 < p0
  {
    const typename EdgeMap::mapped_type& ids(edgeData.at(std::make_pair(p1, p0)));
    int nn = static_cast<int>(ids.size()) - 1;
    // Iterate backward
    return [&ids, nn](int ii) { return ids[nn - ii]; };
  }
}

} // anonymous namespace

vtkStandardNewMacro(vtkPNSubdivisionFilter);

vtkPNSubdivisionFilter::vtkPNSubdivisionFilter()
{
  this->EdgeFilter->UseAllPointsOn();
}

void vtkPNSubdivisionFilter::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  auto i2 = indent.GetNextIndent();
  os << indent << "EdgeFilter:\n";
  this->EdgeFilter->PrintSelf(os, i2);
  os << indent << "PNCurve:\n";
  this->PNCurve->PrintSelf(os, i2);
  os << indent << "PNTriangle:\n";
  this->PNTriangle->PrintSelf(os, i2);
  os << indent << "Normals:\n";
  this->Normals->PrintSelf(os, i2);
  os << indent << "NumberOfDivisions: " << this->NumberOfDivisions << "\n";
  os << indent << "AddOutputNormals: " << (this->AddOutputNormals ? "Y" : "N") << "\n";
}

int vtkPNSubdivisionFilter::RequestData(
  vtkInformation* request, vtkInformationVector** inInfoVec, vtkInformationVector* outInfo)
{
  using EdgeMidpoints = std::vector<vtkIdType>;
  vtkNew<vtkPolyDataNormals> generateNormals;
  auto* input = vtkPolyData::GetData(inInfoVec[0]);
  auto* output = vtkPolyData::GetData(outInfo);

  bool inputHasNormals = true;
  auto* points = input->GetPoints();
  if (points->GetNumberOfPoints() <= 0 || input->GetNumberOfPolys() == 0)
  {
    // Empty input → empty output.
    output->Initialize();
    return 1;
  }
  if (input->GetNumberOfVerts() > 0 || input->GetNumberOfLines() > 0)
  {
    vtkErrorMacro("vtkPNSubdivisionFilter cannot process inputs with vertices, lines, or strips.");
    return 0;
  }

  auto* normal = input->GetPointData()->GetNormals();
  if (!normal)
  {
    inputHasNormals = false;
    this->Normals->SetInputDataObject(input);
    this->Normals->Update();
    input = this->Normals->GetOutput();
    points = input->GetPoints();
    normal = input->GetPointData()->GetNormals();
  }

  if (!normal)
  {
    vtkErrorMacro("No normals present and unable to compute any.");
    return 0;
  }

  this->EdgeFilter->SetInputDataObject(0, input);
  this->EdgeFilter->Update();
  auto* opts = output->GetPoints();
  if (!opts)
  {
    vtkNew<vtkPoints> tmpPts;
    tmpPts->SetDataTypeToDouble();
    output->SetPoints(tmpPts);
    opts = output->GetPoints();
  }

  auto* offs = this->EdgeFilter->GetOutput()->GetLines()->GetOffsetsArray();
  auto* conn = this->EdgeFilter->GetOutput()->GetLines()->GetConnectivityArray();
  std::map<std::pair<vtkIdType, vtkIdType>, EdgeMidpoints> edgeData;
  if (offs->GetNumberOfTuples() <= 0) { return 0; }
  vtkIdType numEdges = (offs->GetNumberOfTuples() - 1);
  vtkIdType numNewEdgePoints = numEdges * this->NumberOfDivisions;
  vtkIdType numTris = input->GetPolys()->GetNumberOfCells();
  vtkIdType numNewFacePoints = numTris * ((this->NumberOfDivisions - 1) * this->NumberOfDivisions) / 2;
  opts->Allocate(points->GetNumberOfPoints() + numNewEdgePoints + numNewFacePoints);
  vtkSMPTools::For(0, points->GetNumberOfPoints(), [&](vtkIdType begin, vtkIdType end)
    {
      vtkVector3d coord;
      for (vtkIdType ii = begin; ii < end; ++ii)
      {
        points->GetPoint(ii, coord.GetData());
        opts->InsertNextPoint(coord.GetData());
      }
    }
  );
  vtkIdType nextPoint = points->GetNumberOfPoints();

  vtkTypeInt64 cc;
  vtkTypeInt64 dd;
  vtkTypeInt64 pp;
  vtkTypeInt64 p0;
  vtkTypeInt64 p1;
  offs->GetIntegerTuple(0, &cc);
  vtkVector3d x0;
  vtkVector3d x1;
  vtkVector3d n0;
  vtkVector3d n1;
  for (vtkIdType ee = 1; ee < offs->GetNumberOfTuples(); ++ee, cc = dd)
  {
    offs->GetIntegerTuple(ee, &dd);
    if (dd - cc != 2) { continue; } // TODO: ERROR out
    conn->GetIntegerTuple(cc, &p0);
    conn->GetIntegerTuple(cc + 1, &p1);
    if (p1 < p0)
    {
      auto tmp = p1;
      p1 = p0;
      p0 = tmp;
    }
    points->GetPoint(p0, x0.GetData());
    points->GetPoint(p1, x1.GetData());
    normal->GetTuple(p0, n0.GetData());
    normal->GetTuple(p1, n1.GetData());
    std::pair<vtkIdType, vtkIdType> edgeIndex(p0, p1);
    this->PNCurve->Initialize(x0, x1, n0, n1);
    for (int mm = 0; mm < this->NumberOfDivisions; ++mm)
    {
      double rr = (mm + 1.) / (this->NumberOfDivisions + 1.);
      auto xx = this->PNCurve->Interpolate(rr);
      auto xid = opts->InsertNextPoint(xx.GetData());
      // Verify xid == nextPoint
      ++nextPoint;
      edgeData[edgeIndex].push_back(xid);
    }
  }

  vtkNew<vtkCellArray> otri;
  output->SetPolys(otri);
  auto* itri = input->GetPolys();
  vtkSmartPointer<vtkCellArrayIterator> itriIt;
  itriIt.TakeReference(itri->NewIterator());
  vtkIdType numTriIn = itri->GetNumberOfCells();
  vtkIdType numOutPerIn = (this->NumberOfDivisions + 1) * (this->NumberOfDivisions + 1);
  std::vector<std::vector<vtkIdType>> tpts;
  tpts.resize(this->NumberOfDivisions + 2);
  for (int ii = 0; ii < this->NumberOfDivisions + 2; ++ii)
  {
    tpts[ii].resize(this->NumberOfDivisions + 2 - ii);
  }
  vtkIdType numTriOut = numTriIn * numOutPerIn;
  otri->AllocateExact(numTriOut, numTriOut * 3);
  for (vtkIdType ii = 0; ii < numTriIn; ++ii)
  {
    vtkIdType numInPts;
    const vtkIdType* inConn;
    itriIt->GetCellAtId(ii, numInPts, inConn);
    if (numInPts != 3) { continue; }
    // Add corner point IDs to tpts
    tpts[0][0] = inConn[0];
    tpts[0][this->NumberOfDivisions + 1] = inConn[1];
    tpts[this->NumberOfDivisions + 1][0] = inConn[2];
    // Add mid-edge point IDs to tpts
    // Edge 0-1
    auto ee = lookupEdge(inConn[0], inConn[1], edgeData);
    for (int jj = 1; jj < this->NumberOfDivisions + 1; ++jj)
    {
      tpts[0][jj] = ee(jj - 1);
    }
    // Edge 1-2
    ee = lookupEdge(inConn[2], inConn[1], edgeData);
    for (int jj = 1; jj < this->NumberOfDivisions + 1; ++jj)
    {
      tpts[this->NumberOfDivisions + 1 - jj][jj] = ee(jj - 1);
    }
    // Edge 2-0
    ee = lookupEdge(inConn[0], inConn[2], edgeData);
    for (int jj = 1; jj < this->NumberOfDivisions + 1; ++jj)
    {
      tpts[jj][0] = ee(jj - 1);
    }
    // Create mid-face points and add ids to tpts
    vtkVector3d p0, p1, p2;
    vtkVector3d n0, n1, n2;
    points->GetPoint(inConn[0], p0.GetData());
    points->GetPoint(inConn[1], p1.GetData());
    points->GetPoint(inConn[2], p2.GetData());
    normal->GetTuple(inConn[0], n0.GetData());
    normal->GetTuple(inConn[1], n1.GetData());
    normal->GetTuple(inConn[2], n2.GetData());
    this->PNTriangle->Initialize(p0, p1, p2, n0, n1, n2);
    for (int kk = 1; kk < this->NumberOfDivisions; ++kk)
    {
      for (int jj = 1; jj <= this->NumberOfDivisions - kk; ++jj)
      {
        vtkVector2d rs;
        rs[0] = jj / (this->NumberOfDivisions + 1.);
        rs[1] = kk / (this->NumberOfDivisions + 1.);
        auto xx = this->PNTriangle->Interpolate(rs);
        tpts[kk][jj] = opts->InsertNextPoint(xx.GetData());
      }
    }
    // Now create output triangles using tpts.
    std::array<vtkIdType, 3> oconn;
    for (int kk = 0; kk <= this->NumberOfDivisions; ++kk)
    {
      for (int jj = 0; jj <= this->NumberOfDivisions - kk; ++jj)
      {
        oconn[0] = tpts[kk][jj];
        oconn[1] = tpts[kk][jj + 1];
        oconn[2] = tpts[kk+ 1][jj];
        otri->InsertNextCell(3, oconn.data());
        if (jj < this->NumberOfDivisions - kk)
        {
          oconn[0] = oconn[1];
          oconn[1] = tpts[kk + 1][jj + 1];
          otri->InsertNextCell(3, oconn.data());
        }
      }
    }
  }

  if (this->AddOutputNormals)
  {
    this->Normals->SetInputDataObject(output);
    this->Normals->Update();
    output->ShallowCopy(this->Normals->GetOutput());
  }

  return 1;
}

VTK_ABI_NAMESPACE_END
