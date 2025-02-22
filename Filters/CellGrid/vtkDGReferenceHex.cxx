// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkDGReferenceHex.h"

#include "vtkDGHex.h"
#include "vtkObjectFactory.h"

#include <cmath>
#include <limits>

VTK_ABI_NAMESPACE_BEGIN

namespace {

constexpr double rlolo = -1. - std::numeric_limits<double>::epsilon();
constexpr double rlohi = -1. + std::numeric_limits<double>::epsilon();
constexpr double rhilo = +1. - std::numeric_limits<double>::epsilon();
constexpr double rhihi = +1. + std::numeric_limits<double>::epsilon();

int nearestVert(std::vector<double>& point, int side1, int side2)
{
  double ds1 = 0.;
  double ds2 = 0.;
  for (int ii = 0; ii < 3; ++ii)
  {
    double delta1 = point[ii] - vtkDGHex::Parameters[side1 - 18][ii];
    double delta2 = point[ii] - vtkDGHex::Parameters[side2 - 18][ii];
    ds1 += delta1 * delta1;
    ds2 += delta2 * delta2;
  }
  int closestVertexSide = ds1 < ds1 ? side1 : side2;
  auto cp = vtkDGHex::Parameters[closestVertexSide - 18];
  std::copy(cp.begin(), cp.end(), point.begin());
  return closestVertexSide;
}

// Return the edge nearest \a closest from \a edges in a coordinate
// system defined by \a axis0 and \a axis1.
//
// The edges in \a edges must be ordered so that they correspond to
// the [-R, -S, +R, +S] edges of the face.
// NB: The -R/-S indicate the edge runs along the lowest R/S coordinate and
//     the +R/+S indicate the edge runs along the highest R/S coordinate.
int nearestFaceEdge(
  std::vector<double>& closest,
  int axis0,
  int axis1,
  const std::array<int, 4>& edges)
{
  std::array<double, 2> faceLocalRS{ closest[axis0], closest[axis1] };
  int edgeR, edgeS;
  if (faceLocalRS[0] < 0.)
  {
    edgeR = edges[0];
    faceLocalRS[0] = -faceLocalRS[0];
  }
  else
  {
    edgeR = edges[2];
  }
  if (faceLocalRS[1] < 0.)
  {
    edgeS = edges[1];
    faceLocalRS[1] = -faceLocalRS[1];
  }
  else
  {
    edgeS = edges[3];
  }
  auto closestEdgeSide = faceLocalRS[0] > faceLocalRS[1] ? edgeR : edgeS;
  auto sideConn = vtkDGHex::Sides[closestEdgeSide + 1];
  if (sideConn.size() != 2)
  {
    vtkGenericWarningMacro("Closest edge side " << closestEdgeSide << " not an edge.");
    return -1;
  }
  auto e0 = vtkDGHex::Parameters[sideConn[0]];
  auto e1 = vtkDGHex::Parameters[sideConn[1]];
  // Now find the point on edge e0–e1 closest to closestEdge. We know
  // that all the edges are axis-aligned, so find the axis the edge lies upon
  // and use that coordinate of closestPoint; the remaining coordinates are
  // from e0/e1.
  for (int ii = 0; ii < 3; ++ii)
  {
    if (e0[ii] == e1[ii])
    {
      closest[ii] = e0[ii];
    }
    else
    {
      closest[ii] = (closest[ii] < -1. ? -1. : (closest[ii] > 1. ? 1. : closest[ii]));
    }
  }

  return closestEdgeSide;
}

// Return the vertex nearest \a closest from \a verts in a coordinate
// system defined by \a axis0 and \a axis1.
//
// The vertices in \a verts must be ordered so that they correspond to
// the [(-R, -S), (+R, -S), (-R, +S), (+R, +S)] coordinates.
// NB: The -R/-S indicate the vertex lies at the lowest R/S value and
//     the +R/+S indicate the vertex lies at the highest R/S value.
int nearestFaceVert(
  std::vector<double>& closest, int axis0, int axis1, const std::array<int, 4>& verts)
{
  // Choose coodinates from \a closest, inverting the axis if indicated (by an
  // axis number > 2). The result is face-local parametric coordinates.
  std::array<double, 2> faceLocalRS{ closest[axis0], closest[axis1] };
  // Find the quadrant of [-1, 1]×[-1, 1] faceLocalRS lies withinn:
  int index =
    (faceLocalRS[0] < 0 ? 0 : 1) +
    (faceLocalRS[1] < 0 ? 0 : 2);
  // Return the vertex for the quadrant.
  auto cp = vtkDGHex::Parameters[verts[index] - 18];
  std::copy(cp.begin(), cp.end(), closest.begin());
  return verts[index];
}

} // anonymous namespace

vtkStandardNewMacro(vtkDGReferenceHex);

void vtkDGReferenceHex::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
}

vtkDGReferenceHex::Classification vtkDGReferenceHex::ClassifyPoint(
  const std::vector<double>& coord) const
{
  if (coord.size() != 3)
  {
    throw std::logic_error("Hexahedra require 3 parametric coordinates.");
  }
  int bdy = 0;
  for (int ii = 0; ii < 3; ++ii)
  {
    if (coord[ii] < rlolo || coord[ii] > rhihi)
    {
      return Classification::Outside;
    }
    else if (coord[ii] > rlohi && coord[ii] < rhilo)
    {
      // Do nothing. We are inside.
    }
    else
    {
      // Mark the boundary we lie on.
      bdy |= (1<<ii);
    }
  }
  return bdy == 0 ? Classification::Inside : Classification::OnBoundary;
}

vtkDGReferenceHex::Classification vtkDGReferenceHex::ClosestPoint(
  const std::vector<double>& input,
  std::vector<double>& closest,
  double* distance) const
{
  if (input.size() != 3)
  {
    throw std::logic_error("Hexahedra require 3 parametric coordinates.");
  }
  Classification result = Classification::Inside;
  for (int ii = 0; ii < 3; ++ii)
  {
    if (input[ii] < rlolo || input[ii] > rhihi)
    {
      result = Classification::Outside;
      closest[ii] = input[ii] < rlolo ? -1. : 1.;
    }
    else
    {
      if (input[ii] < rlohi)
      {
        closest[ii] = -1.;
        result = Classification::OnBoundary;
      }
      else if (input[ii] > rhilo )
      {
        closest[ii] = +1.;
        result = Classification::OnBoundary;
      }
      else
      {
        closest[ii] = input[ii];
      }
    }
  }
  return result;
}

vtkDGReferenceHex::Classification vtkDGReferenceHex::ClosestSide(
  const std::vector<double>& input,
  std::vector<double>& closest,
  int& closestSideId,
  int sideOfDimension,
  double* distanceToSide) const
{
  if (input.size() != 3)
  {
    throw std::logic_error("Hexahedra require 3 parametric coordinates.");
  }
  if (sideOfDimension < -1 || sideOfDimension > 2)
  {
    throw std::logic_error("Hexahedra can only produce sides of dimension 0, 1, or 2.");
  }
  closest.resize(3);
  std::array<std::array<int, 2>, 3> axisFaces{{ { 3, 1 }, { 0, 2 }, { 4, 5 } }};
  double fd = std::numeric_limits<double>::infinity(); // face distance
  int axisFace = -1;
  std::array<double, 3> faceDist;
  Classification result = Classification::Inside;
  // The \a bits variable holds 2 bits per axis.
  // The least significant bits are for axis 0 (the R axis);
  // the  most significant bits are for axis 2 (the T axis).
  // For a given axis:
  // + if the least significant bit is set, the parameter is on or below
  //   the lower boundary of the axis (<= rlohi).
  // + if the least significant bit is set, the parameter is on or above
  //   the upper boundary of the axis (>= rhilo).
  std::uint64_t bits = 0;
  for (int ii = 0; ii < 3; ++ii)
  {
    if (input[ii] < rlolo || input[ii] > rhihi)
    {
      result = Classification::Outside;
      closest[ii] = input[ii] < rlohi ? -1. : 1.;
    }
    else
    {
      if (input[ii] <= rlohi || input[ii] >= rhilo)
      {
        closest[ii] = input[ii] <= rlohi ? -1. : +1.;
        result = Classification::OnBoundary;
      }
      else
      {
        closest[ii] = input[ii];
      }
    }
    double axLo = std::abs(closest[ii] + 1.);
    double axHi = std::abs(closest[ii] - 1.);
    if (std::abs(axLo) <= std::abs(axHi))
    {
      faceDist[ii] = axLo;
      if (axLo < fd)
      {
        axisFace = axisFaces[ii][0];
        fd = axLo;
        closestSideId = (ii == 0 ? 3 : (ii == 1 ? 0 : 4));
      }
    }
    else
    {
      faceDist[ii] = axHi;
      if (axHi < fd)
      {
        axisFace = axisFaces[ii][1];
        fd = axHi;
        closestSideId = (ii == 0 ? 1 : (ii == 1 ? 2 : 5));
      }
    }
    // std::uint64_t axisLoc = (std::abs(closest[ii] - 1.) <= std::abs(closest[ii] + 1.) ? 2 : 1);
    // std::uint32_t axisOut = ((closest[ii] < -1. || closest[ii] > +1) ? 1 : 0);
    std::uint32_t axisOnOrOut = input[ii] < rlohi ? 1 : (input[ii] > rhilo ? 2 : 0);
    bits |= (axisOnOrOut << (2 * ii));
  }
  // We have the closest face now (axisFace).
  // However, we may be closer to an edge or vertex **if**
  // the \a input is outside the reference cell. Inside
  // the reference cell, lower-dimensional sides may be
  // as close as – but never closer than – a face.
  // if (sideOfDimension != 2 && result == Classification::Outside)
  if (sideOfDimension != 2)
  {
    switch (axisFace)
    {
    case 0: // -S normal (0, 1, 5, 4)
      switch (bits & 0b110011)
      {
      // Closer to vertices:
      case 0b010001: closestSideId = sideOfDimension != 1 ? 18 :  6; break; // vert 0
      case 0b010010: closestSideId = sideOfDimension != 1 ? 19 :  6; break; // vert 1
      case 0b100001: closestSideId = sideOfDimension != 1 ? 22 : 14; break; // vert 4
      case 0b100010: closestSideId = sideOfDimension != 1 ? 23 : 14; break; // vert 5
      // Closer to edges:
      case 0b000001: closestSideId = sideOfDimension != 0 ? 10 : nearestVert(closest, 18, 22); break; // edge 0-4
      case 0b000010: closestSideId = sideOfDimension != 0 ? 11 : nearestVert(closest, 19, 23); break; // edge 1-5
      case 0b010000: closestSideId = sideOfDimension != 0 ?  6 : nearestVert(closest, 18, 19); break; // edge 0-1
      case 0b100000: closestSideId = sideOfDimension != 0 ? 14 : nearestVert(closest, 22, 23); break; // edge 4-5
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 0; break;
        case 1: closestSideId = nearestFaceEdge(closest, 0, 2, {  6, 11, 14, 10 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 0, 2, { 18, 19, 22, 23 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code -S face 0 (" << (bits & 0b110011) << ")."); } break;
      }
      break;
    case 1: // +R normal (1, 2, 6, 5)
      switch (bits & 0b111100)
      {
      // Closer to vertices:
      case 0b010100: closestSideId = sideOfDimension != 1 ? 19 :  7; break; // vert 1
      case 0b011000: closestSideId = sideOfDimension != 1 ? 20 :  7; break; // vert 2
      case 0b100100: closestSideId = sideOfDimension != 1 ? 23 : 15; break; // vert 5
      case 0b101000: closestSideId = sideOfDimension != 1 ? 24 : 15; break; // vert 6
      // Closer to edges:
      case 0b000100: closestSideId = sideOfDimension != 0 ? 11 : nearestVert(closest, 19, 23); break; // edge 1-5
      case 0b001000: closestSideId = sideOfDimension != 0 ? 13 : nearestVert(closest, 20, 24); break; // edge 2-6
      case 0b010000: closestSideId = sideOfDimension != 0 ?  7 : nearestVert(closest, 19, 20); break; // edge 1-2
      case 0b100000: closestSideId = sideOfDimension != 0 ? 15 : nearestVert(closest, 23, 24); break; // edge 5-6
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 1; break;
        case 1: closestSideId = nearestFaceEdge(closest, 1, 2, { 11, 13,  7, 15 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 1, 2, { 19, 20, 23, 24 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code +R face 1 (" << (bits & 0b111100) << ")."); } break;
      }
      break;
    case 2: // +S normal (3, 7, 6, 2)
      switch (bits & 0b110011)
      {
      // Closer to vertices:
      case 0b010001: closestSideId = sideOfDimension != 1 ? 21 :  8; break; // vert 3
      case 0b010010: closestSideId = sideOfDimension != 1 ? 20 :  8; break; // vert 2
      case 0b100001: closestSideId = sideOfDimension != 1 ? 25 : 16; break; // vert 7
      case 0b100010: closestSideId = sideOfDimension != 1 ? 24 : 16; break; // vert 6
      // Closer to edges:
      case 0b000001: closestSideId = sideOfDimension != 0 ? 12 : nearestVert(closest, 21, 25); break; // edge 3-7
      case 0b000010: closestSideId = sideOfDimension != 0 ? 13 : nearestVert(closest, 20, 24); break; // edge 2-6
      case 0b010000: closestSideId = sideOfDimension != 0 ?  8 : nearestVert(closest, 20, 21); break; // edge 2-3
      case 0b100000: closestSideId = sideOfDimension != 0 ? 16 : nearestVert(closest, 24, 25); break; // edge 6-7
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 2; break;
        case 1: closestSideId = nearestFaceEdge(closest, 2, 0, { 12, 13,  8, 16 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 2, 0, { 21, 25, 20, 24 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code +S face 2 (" << (bits & 0b110011) << ")."); } break;
      }
      break;
    case 3: // -R normal (0, 4, 7, 3)
      switch (bits & 0b111100)
      {
      // Closer to vertices:
      case 0b010100: closestSideId = sideOfDimension != 1 ? 18 :  9; break; // vert 0
      case 0b011000: closestSideId = sideOfDimension != 1 ? 21 :  9; break; // vert 3
      case 0b100100: closestSideId = sideOfDimension != 1 ? 22 : 17; break; // vert 4
      case 0b101000: closestSideId = sideOfDimension != 1 ? 25 : 17; break; // vert 7
      // Closer to edges:
      case 0b000100: closestSideId = sideOfDimension != 0 ? 10 : nearestVert(closest, 18, 22); break; // edge 0-4
      case 0b001000: closestSideId = sideOfDimension != 0 ? 12 : nearestVert(closest, 21, 25); break; // edge 3-7
      case 0b010000: closestSideId = sideOfDimension != 0 ?  9 : nearestVert(closest, 18, 21); break; // edge 0-3
      case 0b100000: closestSideId = sideOfDimension != 0 ? 17 : nearestVert(closest, 22, 25); break; // edge 4-7
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 3; break;
        case 1: closestSideId = nearestFaceEdge(closest, 2, 1, {  9, 10, 17, 12 }); break; // 10, 12,  9, 17 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 2, 1, { 18, 22, 21, 25 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code -R face 3 (" << (bits & 0b111100) << ")."); } break;
      }
      break;
    case 4: // -T normal (0, 3, 2, 1)
      switch (bits & 0b001111)
      {
      // Closer to vertices:
      case 0b000101: closestSideId = sideOfDimension != 1 ? 18 :  6; break; // vert 0
      case 0b000110: closestSideId = sideOfDimension != 1 ? 19 :  6; break; // vert 1
      case 0b001001: closestSideId = sideOfDimension != 1 ? 21 :  8; break; // vert 3
      case 0b001010: closestSideId = sideOfDimension != 1 ? 20 :  8; break; // vert 2
      // Closer to edges:
      case 0b000001: closestSideId =  9; break; // edge 0-3
      case 0b000010: closestSideId =  7; break; // edge 1-2
      case 0b000100: closestSideId =  6; break; // edge 0-1
      case 0b001000: closestSideId =  8; break; // edge 2-3
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 4; break;
        case 1: closestSideId = nearestFaceEdge(closest, 1, 0, {  9,  7,  6,  8 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 1, 0, { 18, 21, 19, 20 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code -T face 4 (" << (bits & 0b001111) << ")."); } break;
      }
      break;
    case 5: // +T normal (4, 5, 6, 7)
      switch (bits & 0b001111)
      {
      // Closer to vertices:
      case 0b000101: closestSideId = sideOfDimension != 1 ? 22 : 14; break; // vert 4
      case 0b000110: closestSideId = sideOfDimension != 1 ? 23 : 14; break; // vert 5
      case 0b001001: closestSideId = sideOfDimension != 1 ? 25 : 16; break; // vert 7
      case 0b001010: closestSideId = sideOfDimension != 1 ? 24 : 16; break; // vert 6
      // Closer to edges:
      case 0b000001: closestSideId = sideOfDimension != 0 ? 17 : nearestVert(closest, 22, 25); break; // edge 4-7
      case 0b000010: closestSideId = sideOfDimension != 0 ? 15 : nearestVert(closest, 23, 24); break; // edge 5-6
      case 0b000100: closestSideId = sideOfDimension != 0 ? 14 : nearestVert(closest, 22, 23); break; // edge 4-5
      case 0b001000: closestSideId = sideOfDimension != 0 ? 16 : nearestVert(closest, 24, 25); break; // edge 6-7
      // Closer to face:
      case 0b000000:
        switch (sideOfDimension)
        {
        default:
        case 2: closestSideId = 5; break;
        case 1: closestSideId = nearestFaceEdge(closest, 0, 1, { 17, 15, 14, 16 }); break;
        case 0: closestSideId = nearestFaceVert(closest, 0, 1, { 22, 23, 25, 24 }); break;
        }
        break;
      default:
        { vtkErrorMacro("Bad code +T face 5 (" << (bits & 0b001111) << ")."); } break;
      }
      break;
    default:
      { vtkErrorMacro("Bad face code: " << axisFace << "."); }
      break;
    }
  }
  else
  {
    // We have found the nearest face. Project the point onto the face to obtain \a closest
    // by assigning coordinates tangent to the face.
    closest[0] = (closestSideId < 4 && (closestSideId % 2 == 1)) ? (closestSideId == 1 ? +1. : -1.) : closest[0];
    closest[1] = (closestSideId < 4 && (closestSideId % 2 == 0)) ? (closestSideId == 2 ? +1. : -1.) : closest[1];
    closest[2] = (closestSideId >= 4) ? (closestSideId == 5 ? +1. : -1.) : closest[2];
  }
  // std::cout << "axisFace " << axisFace << " fd " << fd << " bits 0x" << std::hex << bits << std::dec << "\n";
  if (distanceToSide)
  {
    *distanceToSide = 0.;
#if 0
    if (result == Classification::Inside)
    {
      *distanceToSide = -1 * faceDist[axisFace > 3 ? 2 : (axisFace % 2 ? 0 : 1)];
    }
    else
#endif
    {
      for (int ii = 0; ii < 3; ++ii)
      {
        double delta = closest[ii] - input[ii];
        *distanceToSide += delta * delta;
      }
      // *distanceToSide = std::sqrt(*distanceToSide);
      *distanceToSide = result == Classification::Inside ?
        -1. * std::sqrt(*distanceToSide) : std::sqrt(*distanceToSide);
    }
  }
  return result;
}

VTK_ABI_NAMESPACE_END
