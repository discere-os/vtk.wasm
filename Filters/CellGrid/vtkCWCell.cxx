// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#include "vtkCWCell.h"

#include "vtkDataArray.h"
#include "vtkObjectFactory.h"

VTK_ABI_NAMESPACE_BEGIN

using namespace vtk::literals;

namespace
{

template<typename IdContainer, typename Map>
bool checkIdsInMap(const IdContainer& ids, const Map& idMap)
{
  for (const auto& id : ids)
  {
    auto it = idMap.find(id);
    if (it == idMap.end())
    {
      return false;
    }
  }
  return true;
}

template<typename IdContainer, typename Map>
bool checkIdsInMapNoRepeats(const IdContainer& ids, const Map& idMap)
{
  std::unordered_set<typename IdContainer::value_type> unique;
  for (const auto& id : ids)
  {
    auto it = idMap.find(id);
    if (it == idMap.end())
    {
      return false;
    }
    if (unique.insert(id).second == false)
    {
      return false;
    }
  }
  return true;
}

template<typename IdContainer>
vtkCWCell::ObjectIdentifiers appendUnsignedIds(
  std::uint64_t cellId,
  const IdContainer& ids,
  vtkDataArray* array,
  std::unordered_map<std::uint64_t, std::unordered_set<std::uint64_t>>& dependencies)
{
  auto offset = static_cast<std::uint64_t>(array->GetNumberOfTuples());
  std::uint64_t num = ids.size();
  auto ii = static_cast<vtkIdType>(offset);
  array->Resize(offset + num);
  for (const auto& id : ids)
  {
    dependencies[id].insert(cellId);
    vtkTypeUInt64 unsignedId = id;
    array->SetUnsignedTuple(ii++, &unsignedId);
  }
  return vtkCWCell::ObjectIdentifiers{ offset, num };
}

template<typename IdContainer>
vtkCWCell::ObjectIdentifiers appendSignedIds(
  std::uint64_t cellId,
  const IdContainer& ids,
  vtkDataArray* array,
  std::unordered_map<std::uint64_t, std::unordered_set<std::uint64_t>>& dependencies)
{
  auto offset = static_cast<std::uint64_t>(array->GetNumberOfTuples());
  std::uint64_t num = ids.size();
  auto ii = static_cast<vtkIdType>(offset);
  array->Resize(offset + num);
  for (const auto& id : ids)
  {
    dependencies[id > 0 ? id : -id].insert(cellId);
    vtkTypeInt64 signedId = id;
    array->SetIntegerTuple(ii++, &signedId);
  }
  return vtkCWCell::ObjectIdentifiers{ -1, offset, num };
}

template<typename Map>
void removeFoundIfInData(std::unordered_set<std::uint64_t>& found, const Map& data)
{
  auto next = found.begin();
  for (auto it = found.begin(); next != found.end(); it = next)
  {
    auto vertIt = data.find(*it);
    ++it;
    if (vertIt != data.end())
    {
      found.erase(next);
    }
  }
}

} // anonymous namespace

vtkStandardNewMacro(vtkCWCell);

vtkCWCell::vtkCWCell()
{
}

vtkCWCell::~vtkCWCell()
{
}

void vtkCWCell::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);

  os << indent << "Vertices: " << this->Vertices.size() << '\n';
  os << indent << "WireVertices: " << this->WireVertices << '\n';
  os << indent << "Wires: " << this->Wires.size() << '\n';
  os << indent << "LoopWires: " << this->LoopWires << '\n';
  os << indent << "Loops: " << this->Loops.size() << '\n';
  os << indent << "FacetLoops: " << this->FacetLoops << '\n';
  os << indent << "Facets: " << this->Facets.size() << '\n';
  os << indent << "ShellFacets: " << this->ShellFacets << '\n';
  os << indent << "Shells: " << this->Shells.size() << '\n';
  os << indent << "VolumeShells: " << this->VolumeShells << '\n';
  os << indent << "Volumes: " << this->Volumes.size() << '\n';
  os << indent << "ClassMembers: " << this->ClassMembers << '\n';
  os << indent << "Classes: " << this->Classes.size() << '\n';
  os << indent << "DomainMembers: " << this->DomainMembers << '\n';
  os << indent << "Domains: " << this->Domains.size() << '\n';
  os << indent << "NodalGhostMarks: " << this->NodalGhostMarks << '\n';
  os << indent << "SelectionType: " << this->SelectionType << '\n';
}

vtkIdType vtkCWCell::GetNumberOfCells()
{
  // An upper bound on the number of cells is this->NextId,
  // but we allow "holes," so it may not be the true count.
  vtkIdType NumCells = 0;
  NumCells += static_cast<vtkIdType>(this->Vertices.size());
  NumCells += static_cast<vtkIdType>(this->Wires.size());
  NumCells += static_cast<vtkIdType>(this->Loops.size());
  NumCells += static_cast<vtkIdType>(this->Facets.size());
  NumCells += static_cast<vtkIdType>(this->Shells.size());
  NumCells += static_cast<vtkIdType>(this->Volumes.size());
  NumCells += static_cast<vtkIdType>(this->Classes.size());
  NumCells += static_cast<vtkIdType>(this->Domains.size());
  return NumCells;
}

std::uint64_t vtkCWCell::GetNumberOfCellsOfType(std::uint16_t cellTypes)
{
  vtkIdType NumCells = 0;
  // clang-format off
  if (cellTypes & IdType::Vertex) { NumCells += static_cast<vtkIdType>(this->Vertices.size()); }
  if (cellTypes & IdType::Wire)   { NumCells += static_cast<vtkIdType>(this->Wires.size()); }
  if (cellTypes & IdType::Loop)   { NumCells += static_cast<vtkIdType>(this->Loops.size()); }
  if (cellTypes & IdType::Facet)  { NumCells += static_cast<vtkIdType>(this->Facets.size()); }
  if (cellTypes & IdType::Shell)  { NumCells += static_cast<vtkIdType>(this->Shells.size()); }
  if (cellTypes & IdType::Volume) { NumCells += static_cast<vtkIdType>(this->Volumes.size()); }
  if (cellTypes & IdType::Class)  { NumCells += static_cast<vtkIdType>(this->Classes.size()); }
  if (cellTypes & IdType::Domain) { NumCells += static_cast<vtkIdType>(this->Domains.size()); }
  // clang-format on
  return NumCells;
}

void vtkCWCell::ShallowCopy(vtkCellMetadata* otherMetadata)
{
  auto* other = vtkCWCell::SafeDownCast(otherMetadata);
  if (!other)
  {
    vtkErrorMacro(
      "Cannot shallow-copy cell metadata " << otherMetadata
      << " (" << (otherMetadata ? otherMetadata->GetClassName() : "-") << ") "
      << "of a different type.");
    return;
  }

  this->NextId = other->NextId;
  this->NextVertex = other->NextVertex;
  this->NextWire = other->NextWire;
  this->NextLoop = other->NextLoop;
  this->NextFacet = other->NextFacet;
  this->NextShell = other->NextShell;
  this->NextVolume = other->NextVolume;
  this->NextDomain = other->NextDomain;
  this->Vertices = other->Vertices;
  this->WireVertices = other->WireVertices;
  this->Wires = other->Wires;
  this->LoopWires = other->LoopWires;
  this->Loops = other->Loops;
  this->FacetLoops = other->FacetLoops;
  this->Facets = other->Facets;
  this->ShellFacets = other->ShellFacets;
  this->Shells = other->Shells;
  this->VolumeShells = other->VolumeShells;
  this->Volumes = other->Volumes;
  this->ClassMembers = other->ClassMembers;
  this->Classes = other->Classes;
  this->DomainMembers = other->DomainMembers;
  this->Domains = other->Domains;
  this->NodalGhostMarks = other->NodalGhostMarks;
  this->SelectionType = other->SelectionType;
}

void vtkCWCell::DeepCopy(vtkCellMetadata* otherMetadata)
{
  auto* other = vtkCWCell::SafeDownCast(otherMetadata);
  if (!other)
  {
    vtkErrorMacro(
      "Cannot deep-copy cell metadata " << otherMetadata
      << " (" << (otherMetadata ? otherMetadata->GetClassName() : "-") << ") "
      << "of a different type.");
    return;
  }

  this->NextId = other->NextId;
  this->NextVertex = other->NextVertex;
  this->NextWire = other->NextWire;
  this->NextLoop = other->NextLoop;
  this->NextFacet = other->NextFacet;
  this->NextShell = other->NextShell;
  this->NextVolume = other->NextVolume;
  this->NextDomain = other->NextDomain;
  this->Vertices = other->Vertices;
  this->WireVertices->DeepCopy(other->WireVertices);
  this->Wires = other->Wires;
  this->LoopWires->DeepCopy(other->LoopWires);
  this->Loops = other->Loops;
  this->FacetLoops->DeepCopy(other->FacetLoops);
  this->Facets = other->Facets;
  this->ShellFacets->DeepCopy(other->ShellFacets);
  this->Shells = other->Shells;
  this->VolumeShells->DeepCopy(other->VolumeShells);
  this->Volumes = other->Volumes;
  this->ClassMembers->DeepCopy(other->ClassMembers);
  this->Classes = other->Classes;
  this->DomainMembers->DeepCopy(other->DomainMembers);
  this->Domains = other->Domains;
  this->NodalGhostMarks->DeepCopy(other->NodalGhostMarks);
  this->SelectionType = other->SelectionType;
}

bool vtkCWCell::Reset()
{
  bool didModify = this->NextId > 1 || this->GetNumberOfCells() > 0;
  this->NextId = 1;
  this->NextVertex = 0;
  this->NextWire = 0;
  this->NextLoop = 0;
  this->NextFacet = 0;
  this->NextShell = 0;
  this->NextVolume = 0;
  this->NextDomain = 0;
  this->Vertices.clear();
  this->WireVertices->Reset();
  this->Wires.clear();
  this->LoopWires->Reset();
  this->Loops.clear();
  this->FacetLoops->Reset();
  this->Facets.clear();
  this->ShellFacets->Reset();
  this->Shells.clear();
  this->VolumeShells->Reset();
  this->Volumes.clear();
  this->ClassMembers->Reset();
  this->Classes.clear();
  this->DomainMembers->Reset();
  this->Domains.clear();
  this->SelectionType = -1;
  this->NodalGhostMarks = nullptr;
  return didModify;
}

std::uint64_t vtkCWCell::AddVertex(vtkIdType pointId)
{
  auto cellId = this->NextId++;
  this->Vertices[cellId] = VertexRecord{ pointId < 0 ? this->NextVertex++ : pointId };
  return cellId;
}

std::uint64_t vtkCWCell::AddWire(const std::vector<std::uint64_t>& vertices, bool closed, bool check)
{
  if (check)
  {
    if (!checkIdsInMapNoRepeats(vertices, this->Vertices))
    {
      return vtkCWCell::Invalid();
    }
  }
  auto cellId = this->NextId++;
  auto appended = appendUnsignedIds(cellId, vertices, this->WireVertices, this->Dependencies);
  this->Wires[cellId] = WireRecord{ this->NextWire++, appended.Start, appended.Length, closed};
  return cellId;
}

std::uint64_t vtkCWCell::AddLoop(const std::vector<std::int64_t>& wires, bool check)
{
  if (check)
  {
    if (!checkIdsInMapNoRepeats(wires, this->Wires))
    {
      return vtkCWCell::Invalid();
    }
  }
  auto cellId = this->NextId++;
  auto loopRec = appendSignedIds(cellId, wires, this->LoopWires, this->Dependencies);
  loopRec.Id = this->NextLoop++;
  this->Loops[cellId] = LoopRecord{ loopRec };
  return cellId;
}

std::uint64_t vtkCWCell::AddFacet(const std::vector<std::int64_t>& loops, bool check)
{
  if (check)
  {
    if (!checkIdsInMapNoRepeats(loops, this->Loops))
    {
      return vtkCWCell::Invalid();
    }
  }
  auto cellId = this->NextId++;
  auto facetRec = appendSignedIds(cellId, loops, this->FacetLoops, this->Dependencies);
  facetRec.Id = this->NextFacet++;
  this->Facets[cellId] = FacetRecord{ facetRec };
  return cellId;
}

std::uint64_t vtkCWCell::AddSimpleFacet(const std::vector<std::uint64_t>& vertices, bool check)
{
  auto wireId = this->AddWire(vertices, true, check);
  if (wireId == vtkCWCell::Invalid())
  {
    return wireId;
  }
  auto loopId = this->AddLoop({ static_cast<std::int64_t>(wireId) }, check);
  if (loopId == vtkCWCell::Invalid())
  {
    this->RemoveCell(wireId, true);
    return loopId;
  }
  return this->AddFacet({ static_cast<std::int64_t>(loopId) }, check);
}

std::uint64_t vtkCWCell::AddShell(const std::vector<std::int64_t>& facets, bool check)
{
  if (check)
  {
    if (!checkIdsInMapNoRepeats(facets, this->Facets))
    {
      return vtkCWCell::Invalid();
    }
  }
  auto cellId = this->NextId++;
  auto shellRec = appendSignedIds(cellId, facets, this->ShellFacets, this->Dependencies);
  shellRec.Id = this->NextShell++;
  this->Shells[cellId] = ShellRecord{ shellRec };
  return cellId;
}

std::uint64_t vtkCWCell::AddVolume(const std::vector<std::int64_t>& shells, bool check)
{
  if (check)
  {
    if (!checkIdsInMapNoRepeats(shells, this->Shells))
    {
      return vtkCWCell::Invalid();
    }
  }
  auto cellId = this->NextId++;
  auto volumeRec = appendSignedIds(cellId, shells, this->VolumeShells, this->Dependencies);
  volumeRec.Id = this->NextVolume++;
  this->Volumes[cellId] = VolumeRecord{ volumeRec };
  return cellId;
}

std::uint64_t vtkCWCell::AddSimpleVolume(const std::vector<std::int64_t>& facets, bool check)
{
  auto shellId = this->AddShell(facets, check);
  if (shellId == vtkCWCell::Invalid())
  {
    return shellId;
  }
  return this->AddVolume({ static_cast<std::int64_t>(shellId) }, check);
}

vtkStringToken vtkCWCell::AddClass(vtkStringToken className, std::uint16_t allowedTypes, bool uniqueMembers)
{
  if (allowedTypes == 0)
  {
    vtkErrorMacro("Cannot create a class that will never have members.");
    return vtkStringToken::InvalidHash();
  }
  if (allowedTypes & IdType::Class)
  {
    vtkErrorMacro("Cannot create a class that contains classes as members (yet).");
    return vtkStringToken::InvalidHash();
  }
  auto it = this->Classes.find(className);
  if (it != this->Classes.end())
  {
    return vtkStringToken::InvalidHash();
  }
  this->Classes[className] = ClassRecord{ allowedTypes, uniqueMembers, {} };
  return className;
}

std::uint64_t vtkCWCell::AddDomain(vtkStringToken className, const std::vector<std::int64_t>& members, bool check)
{
  auto classIt = this->Classes.find(className);
  if (classIt == this->Classes.end())
  {
    vtkErrorMacro(
      "No such class 0x" << std::hex << className.GetId() << std::dec
      << " \"" << className.Data() << "\".");
    return vtkCWCell::Invalid();
  }

  if (check && !this->CheckDomainMembers(members, className))
  {
    return vtkCWCell::Invalid();
  }
  auto cellId = this->NextId++;
  auto appended = appendSignedIds(cellId, members, this->DomainMembers, this->Dependencies);
  this->Domains[cellId] = DomainRecord{ this->NextDomain++, appended.Start, appended.Length, className };
  classIt->second.Domains.insert(static_cast<std::int64_t>(cellId));
  return cellId;
}

bool vtkCWCell::RemoveCell(std::uint64_t cellId, bool removeDependents)
{
  auto depIt = this->Dependencies.find(cellId);
  if (depIt != this->Dependencies.end())
  {
    if (!removeDependents)
    {
      return false;
    }
    for (const auto& dep : depIt->second)
    {
      this->RemoveCell(dep, true);
    }
    // TODO: At this point, depIt->second should be empty. Verify it?
    this->Dependencies.erase(depIt);
  }
  vtkTypeUInt64 invalid = vtkCWCell::Invalid();
  vtkTypeInt64 invalidOriented = vtkCWCell::InvalidOriented();
  auto vertIt = this->Vertices.find(cellId);
  if (vertIt != this->Vertices.end())
  {
    this->Vertices.erase(vertIt);
    return true;
  }

  auto wireIt = this->Wires.find(cellId);
  if (wireIt != this->Wires.end())
  {
    auto offset = static_cast<vtkIdType>(wireIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(wireIt->second.Length); ++ii)
    {
      vtkTypeUInt64 id;
      this->WireVertices->GetUnsignedTuple(ii + offset, &id);
      this->Dependencies[id].erase(cellId);
      this->WireVertices->SetUnsignedTuple(ii + offset, &invalid);
    }
    this->Wires.erase(wireIt);
    return true;
  }

  auto loopIt = this->Loops.find(cellId);
  if (loopIt != this->Loops.end())
  {
    auto offset = static_cast<vtkIdType>(loopIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(loopIt->second.Length); ++ii)
    {
      vtkTypeInt64 id;
      this->LoopWires->GetIntegerTuple(ii + offset, &id);
      if (id < 0) { id = -id; }
      this->Dependencies[id].erase(cellId);
      this->LoopWires->SetIntegerTuple(ii + offset, &invalidOriented);
    }
    this->Loops.erase(loopIt);
    return true;
  }

  auto facetIt = this->Facets.find(cellId);
  if (facetIt != this->Facets.end())
  {
    auto offset = static_cast<vtkIdType>(facetIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(facetIt->second.Length); ++ii)
    {
      vtkTypeInt64 id;
      this->FacetLoops->GetIntegerTuple(ii + offset, &id);
      if (id < 0) { id = -id; }
      this->Dependencies[id].erase(cellId);
      this->FacetLoops->SetIntegerTuple(ii + offset, &invalidOriented);
    }
    this->Facets.erase(facetIt);
    return true;
  }

  auto shellIt = this->Shells.find(cellId);
  if (shellIt != this->Shells.end())
  {
    auto offset = static_cast<vtkIdType>(shellIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(shellIt->second.Length); ++ii)
    {
      vtkTypeInt64 id;
      this->ShellFacets->GetIntegerTuple(ii + offset, &id);
      if (id < 0) { id = -id; }
      this->Dependencies[id].erase(cellId);
      this->ShellFacets->SetIntegerTuple(ii + offset, &invalidOriented);
    }
    this->Shells.erase(shellIt);
    return true;
  }

  auto volumeIt = this->Volumes.find(cellId);
  if (volumeIt != this->Volumes.end())
  {
    auto offset = static_cast<vtkIdType>(volumeIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(volumeIt->second.Length); ++ii)
    {
      vtkTypeInt64 id;
      this->VolumeShells->GetIntegerTuple(ii + offset, &id);
      if (id < 0) { id = -id; }
      this->Dependencies[id].erase(cellId);
      this->VolumeShells->SetIntegerTuple(ii + offset, &invalidOriented);
    }
    this->Volumes.erase(volumeIt);
    return true;
  }

  auto domainIt = this->Domains.find(cellId);
  if (domainIt != this->Domains.end())
  {
    auto offset = static_cast<vtkIdType>(domainIt->second.Start);
    for (vtkIdType ii = 0; ii < static_cast<vtkIdType>(domainIt->second.Length); ++ii)
    {
      vtkTypeInt64 id;
      this->DomainMembers->GetIntegerTuple(ii + offset, &id);
      if (id < 0) { id = -id; }
      this->Dependencies[id].erase(cellId);
      this->DomainMembers->SetIntegerTuple(ii + offset, &invalidOriented);
    }
    this->Domains.erase(domainIt);
    return true;
  }

  vtkErrorMacro("Cannot remove cell " << cellId << " of unknown type.");
  return false;
}

bool vtkCWCell::RemoveClass(vtkStringToken className, bool removeDomains)
{
  auto classIt = this->Classes.find(className);
  if (classIt == this->Classes.end())
  {
    return false;
  }

  if (!classIt->second.Domains.empty())
  {
    if (!removeDomains)
    {
      return false;
    }
    for (const auto& domain : classIt->second.Domains)
    {
      this->RemoveCell(domain, true);
    }
  }
  this->Classes.erase(classIt);
  return true;
}

vtkCellGridResponders::TagSet vtkCWCell::GetAttributeTags(
  vtkCellAttribute* attribute, bool inheritedTypes)
{
  vtkCellGridResponders::TagSet tags;
  if (!attribute)
  {
    return tags;
  }

  std::unordered_set<vtkStringToken> typeMatches;
  if (inheritedTypes)
  {
    auto hh = this->InheritanceHierarchy();
    typeMatches.insert(hh.begin(), hh.end());
  }
  else
  {
    typeMatches.insert(this->GetClassName());
  }

  auto attributeInfo = attribute->GetCellTypeInfo(this->GetClassName());
  tags = vtkCellGridResponders::TagSet{ { "Type"_token, typeMatches },
    { "dof-sharing"_token, { attributeInfo.DOFSharing.GetId() } },
    { "function-space"_token, { attributeInfo.FunctionSpace.GetId() } },
    { "basis"_token, { attributeInfo.Basis.GetId() } },
    { "order"_token, { static_cast<vtkStringToken::Hash>(attributeInfo.Order) } } };
  return tags;
}

bool vtkCWCell::CheckDomainMembers(const std::vector<std::int64_t>& members, vtkStringToken className)
{
  auto classIt = this->Classes.find(className);
  if (classIt == this->Classes.end())
  {
    return false;
  }

  // If the domain is in a class that requires unique-ness among its
  // members, check that none of these proposed \a members are in any
  // other domain currently in the class.
  if (classIt->second.UniqueDomainMembers)
  {
    for (const auto& member : members)
    {
      auto id = static_cast<std::uint64_t>(member < 0 ? -member : member);
      auto depIt = this->Dependencies.find(id);
      if (depIt == this->Dependencies.end())
      {
        continue;
      }
      for (const auto& domain : classIt->second.Domains)
      {
        if (depIt->second.find(domain) != depIt->second.end())
        {
          // \a member is already a member of \a domain; it cannot be added to
          // another yet-to-be-created domain in this class.
          return false;
        }
      }
    }
  }

  // Copy the input set of members to "unfound", which we will incrementally erase.
  std::unordered_set<std::uint64_t> unfound;
  for (const auto& member : members)
  {
    if (member < 0)
    {
      unfound.insert(static_cast<std::uint64_t>(-member));
    }
    else
    {
      unfound.insert(static_cast<std::uint64_t>(member));
    }
  }

  if (classIt->second.MemberTypes & IdType::Vertex)
  {
    removeFoundIfInData(unfound, this->Vertices);
  }
  if (classIt->second.MemberTypes & IdType::Wire)
  {
    removeFoundIfInData(unfound, this->Wires);
  }
  if (classIt->second.MemberTypes & IdType::Loop)
  {
    removeFoundIfInData(unfound, this->Loops);
  }
  if (classIt->second.MemberTypes & IdType::Facet)
  {
    removeFoundIfInData(unfound, this->Facets);
  }
  if (classIt->second.MemberTypes & IdType::Shell)
  {
    removeFoundIfInData(unfound, this->Shells);
  }
  if (classIt->second.MemberTypes & IdType::Volume)
  {
    removeFoundIfInData(unfound, this->Volumes);
  }
  if (classIt->second.MemberTypes & IdType::Domain)
  {
    removeFoundIfInData(unfound, this->Domains);
  }
  return unfound.empty();
}

VTK_ABI_NAMESPACE_END
