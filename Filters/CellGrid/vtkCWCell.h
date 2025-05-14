// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
/**
 * @class   vtkCWCell
 * @brief   CW-Complex cells.
 *
 * This class models arbitrary polyhedral and polygonal cells as
 * collections of cycles of lower-dimensional cells.
 *
 * + Vertices have no lower-dimensional cells.
 * + Wires are edges composed of vertices (order matters, but vertices have no sign).
 * + Loops are ordered sequences of edges (order and sign/sense matter).
 * + Facets are sets of oriented loops (the first loop is outer and CCW; others are inner and CW).
 * + Shells are sets of oriented facets (with facets whose normals point outward).
 * + Volumes are sets of oriented shells (the first shell is outer; others are inner voids).
 *
 * Each of these types (vertices, wires, loops, facets, shells, and volumes) is stored
 * separately and uses different arrays to hold specifications.
 * + Vertices are defined solely by their spatial coordinates (held in a vtkDataArray
 *   whose number of tuples specifies the number of vertex IDs);
 * + Wires are sequences of ordered unsigned integers (vertex IDs) and are
 *   stored with two arrays (one of which is offsets into the sequences for each wire);
 * + Facets are sequences of ordered, signed integers (wire IDs, with the sign bit used
 *   to indicate the sense of the wire relative to the facet) and are stored with
 *   two arrays (one of which is offsets into the other indicating the start of each facet);
 * + Shells are unordered sequences of signed integers (facet IDs with the sign bit used
 *   to indicate the sense of the facet relative to the shell) and are stored with
 *   two arrays (one of which is offsets into the other indicating the start of each shell); and
 * + Volumes are ordered sequences of signed integers (shell IDs with the sign bit used to
 *   indicate the sense of the face relative to the shell) and are stored with two arraye (one
 *   of which is offsets into the other indicating the start of each shell).
 *
 * Facets may have one outer wire and any number of inner wires (voids).
 * Shells may have any number of facets but they must all have outward-pointing normals.
 * Volumes may have one outer shell and any number of inner shells (voids).
 *
 * Vertices each have a mapping to point coordinates in 2, 3, or 4 (homogenous) dimensions
 * that define the shape of the cell in the complex.
 * In the future, edges and facets may also have deformation functions (zero at lower-dimensional
 * boundaries) which add curvature to them without introducing self-intersections.
 * Until this is supported, CW-cells are piecewise linear complexes (PLCs).
 * The function space for shape attributes is named "PLC," since the cells do not require
 * parametric coordinates. (As homology group computation support is added, this may change.)
 * The "PLC" function space requires an array to specify coordinates for vertex CW-cells
 * and may provide other arrays to define (constant per facet) facet coordinate frames and
 * triangulations for rendering:
 *
 * + "coordinates" – a vtkDataArray holding the coordintes of the corresponding vertex
 *   with either 2, 3, or 4 components per tuple.
 * + "facet_frames" – a vtkDataArray with 3 (normal-only) or 9 (origin, normal, and binormal vectors)
 *   components to specify a parameter-space for each facet's plane, with 1 tuple per facet.
 *   Facet frames may be used by query-responders to process facet geometry in a numerically
 *   stable way. This array is optional since a vtkCWCell instance may not have facets (and even if
 *   it does, the information may be inferred).
 * + "facet_tess" – an integer-valued vtkDataArray with 3 components per tuple identifying a triangulation
 *   of each facet. If this array exists, it must have at least as many tuples as there are facets (one
 *   triangle per facet). If this array does not exist, all facets are assumed to be convex and may be
 *   triangulated with a fan starting at any vertex of the facet's first and only wire.
 * + "facet_tess_offset" – an integer-valued vtkDataArray holding offsets into the "facet_tess" array. This
 *   array must be present if "facet_tess" is present and must have FF+1 tuples, where FF is the number of
 *   facets. This array specifies the first and last triangle that tessellates the facet.
 *
 * In the future, roles may be added for the aforementioned edge and facet deformation fields.
 *
 * Indices may be added at some future date to quickly look up neighbors to
 * edges, facets, volumes, etc.
 *
 * Each cell may have vtkCellAttributes in a constant function space (i.e., one
 * scalar/vector/tensor value per CW-cell). In the future, support for
 * mean value coordinates or other interpolation techniques may be added.
 */

#ifndef vtkCWCell_h
#define vtkCWCell_h

#include "vtkFiltersCellGridModule.h" // For export macro.

#include "vtkCellAttribute.h"      // For CellTypeInfo.
#include "vtkCellGridResponders.h" // For vtkCellGridResponders::TagSet.
#include "vtkCellMetadata.h"
#include "vtkDataArray.h"       // for vtkDataArray::PrintValues
#include "vtkStringToken.h"     // For vtkStringToken::Hash.
#include "vtkVector.h"          // For IsInside, GetParametricCenterOfSide APIs.

#include <unordered_map> // For ID→Record mappings.

VTK_ABI_NAMESPACE_BEGIN

class vtkCellAttribute;
class vtkCellGrid;
class vtkDataArray;
class vtkDataSetAttributes;
class vtkTypeFloat32Array;
class vtkTypeInt32Array;

class VTKFILTERSCELLGRID_EXPORT vtkCWCell : public vtkCellMetadata
{
public:
  static vtkCWCell* New();
  vtkTypeMacro(vtkCWCell, vtkCellMetadata);
  vtkInheritanceHierarchyOverrideMacro(vtkCWCell);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  // clang-format off

  /// Identifiers may reference different types of records; this enumeration
  /// lists those records.
  enum IdType : std::uint16_t
  {
    Vertex =   1, //!< Vertices are IDs that have a location in some underlying Euclidean space.
    Wire   =   2, //!< Wires are IDs that have an ordered sequence of vertices.
    Loop   =   4, //!< Loops are IDs that have a periodic, ordered sequence of wires.
    Facet  =   8, //!< Facets are IDs that have an outer wire and any number of inner wires.
    Shell  =  16, //!< Shells are IDs that collect facets into a boundary-free surface.
    Volume =  32, //!< Volumes are IDs that have an outer shell and any number of inner shells (voids).
    Class  =  64, //!< Classes are IDs that correspond to functions groups of domains.
    Domain = 128, //!< Domains are IDs of any data (any IdType) that serve a function determined by their class.

    // Some combinations of the above
    AnyGeometry = 0x3f, //!< Any IDs except for Class or Domain.
    AnyDomain   = 0xbf, //!< Any type except for Class (which has IDs that may overlap other cell types).
    None        = 0x00, //!< No cell IDs will match.
  };

  // clang-format on

  /// Return the number of cells of this type present in this cell grid.
  ///
  /// For CW complexes, this is the sum of the number of vertex, facet, and volume records.
  vtkIdType GetNumberOfCells() override;

  /// Return the number of cells of the given type(s) present in this grid.
  std::uint64_t GetNumberOfCellsOfType(std::uint16_t cellTypes);

  ///@{
  /// Copy cell-specific data from \a other into ourselves (erasing our own
  /// content in the process).
  void ShallowCopy(vtkCellMetadata* other) override;
  void DeepCopy(vtkCellMetadata* other) override;
  ///@}

  /// Reset the vtkCWCell so there are no longer any cells present.
  bool Reset();

  /// Add a vertex.
  std::uint64_t AddVertex(vtkIdType pointId);
  /// Add a wire.
  std::uint64_t AddWire(const std::vector<std::uint64_t>& vertices, bool closed, bool check = false);
  /// Add a loop formed of oriented wires.
  std::uint64_t AddLoop(const std::vector<std::int64_t>& wires, bool check = false);
  /// Add a facet formed of oriented loops.
  std::uint64_t AddFacet(const std::vector<std::int64_t>& loops, bool check = false);
  /// Add a facet formed from a single closed loop of the provided \a vertices.
  ///
  /// This method will create a closed wire from the vertices, then a loop from the wire, then a
  /// facet from the loop. If \a check is true, this may return Invalid() when the input
  /// vertices do not exist or are cells of the wrong type (i.e., not vertices).
  std::uint64_t AddSimpleFacet(const std::vector<std::uint64_t>& vertices, bool check = false);
  /// Add a shell formed of oriented facets.
  std::uint64_t AddShell(const std::vector<std::int64_t>& facets, bool check = false);
  /// Add a volume formed of oriented shells.
  std::uint64_t AddVolume(const std::vector<std::int64_t>& shells, bool check = false);
  /// Add a simple volume formed of a single shell with the given \a facets.
  ///
  /// This method will create a shell and then create a volume from it.
  std::uint64_t AddSimpleVolume(const std::vector<std::int64_t>& facets, bool check = false);
  /// Add a class with the given \a className and constraints.
  ///
  /// The \a allowedTypes argument dictates which types of cells may be class members
  /// and \a uniqueMembers indicates whether domains of the class may have child members
  /// repeated.
  ///
  /// For example, a class with \a allowedTypes set to IdType::Volume and \a uniqueMembers true
  /// will not allow the same volume to belong to multiple domains in the class.
  /// This allows things like a "materials" class to have domains that uniquely assign material IDs
  /// to all volumes (or all faces, etc., depending on \a allowedTypes) in the mesh.
  vtkStringToken AddClass(vtkStringToken className, std::uint16_t allowedTypes, bool uniqueMembers);
  /// Add a domain to a class.
  ///
  /// \a Members of the domain are constrained to be in the \a allowedTypes bit-vector for the named
  /// class if \a checkMembers is true.
  std::uint64_t AddDomain(vtkStringToken className, const std::vector<std::int64_t>& members, bool check = true);

  /// Return an invalid cell ID.
  static constexpr std::uint64_t Invalid() { return ~0ULL; }
  /// Return an invalid oriented cell ID.
  static constexpr std::int64_t InvalidOriented() { return ~0LL; }

  /// Remove the given the cell with the given \a cellId, optionally removing dependent cells.
  ///
  /// Iff 1+ cells were removed, this method returns true.
  bool RemoveCell(std::uint64_t cellId, bool removeDependents);

  /// Remove the given the class with the given \a className, optionally removing dependent domains.
  ///
  /// If the class was removed, this method returns true.
  bool RemoveClass(vtkStringToken className, bool removeDomains);

  /// A structure used to locate a relevant region of a vtkDataArray's tuples.
  struct ObjectIdentifiers
  {
    /// The index of the object among others of its same type.
    vtkIdType Id{ -1 };
    /// The start of the IDs for this object in an array.
    std::uint64_t Start{ 0 };
    /// The length (number of IDs) of the object.
    std::uint64_t Length{ 0 };
  };

  /// Metadata for each vertex.
  struct VertexRecord
  {
    vtkIdType CoordinateId{ 0 };
  };

  /// Metadata for each wire.
  struct WireRecord : ObjectIdentifiers
  {
    /// Indicate whether the wire is periodic (true) or finite (false).
    bool IsClosed{ false };
  };

  /// Metadata for a loop of wires.
  struct LoopRecord : ObjectIdentifiers { };

  /// Metadata for a facet made of loops.
  struct FacetRecord : ObjectIdentifiers { };

  /// Metadata for all loops.
  struct ShellRecord : ObjectIdentifiers { };

  /// Metadata for a volume bounded by shells.
  struct VolumeRecord : ObjectIdentifiers { };

  /// Metadata for a class of cell-groupings.
  struct ClassRecord
  {
    /// A bit vector of enumerants from the Type enumeration.
    std::uint16_t MemberTypes{ 0 };
    /// Should domains in this class have exclusive ownership of their members?
    bool UniqueDomainMembers{ false };
    /// All the domains of this class type.
    ///
    /// We store these in a set rather than a vtkDataArray as insertion
    /// here happens at the creation of domains rather than at the creation
    /// of this class.
    std::unordered_set<std::int64_t> Domains;
  };

  /// Metadata for a domain composed of cells.
  struct DomainRecord : ObjectIdentifiers
  {
    /// A class to which the domain belongs. (Examples: "material", "assembly", "boundaries").
    vtkStringToken Class;
  };

  // clang-format off
  const std::unordered_map<std::uint64_t, VertexRecord>& GetVertexRecords() const { return this->Vertices; }
  const std::unordered_map<std::uint64_t, WireRecord>& GetWireRecords() const { return this->Wires; }
  const std::unordered_map<std::uint64_t, LoopRecord>& GetLoopRecords() const { return this->Loops; }
  const std::unordered_map<std::uint64_t, FacetRecord>& GetFacetRecords() const { return this->Facets; }
  const std::unordered_map<std::uint64_t, ShellRecord>& GetShellRecords() const { return this->Shells; }
  const std::unordered_map<std::uint64_t, VolumeRecord>& GetVolumeRecords() const { return this->Volumes; }
  const std::unordered_map<vtkStringToken, ClassRecord>& GetClassRecords() const { return this->Classes; }
  const std::unordered_map<std::uint64_t, DomainRecord>& GetDomainRecords() const { return this->Domains; }
  // clang-format on

  /// A convenience function to fetch attribute-calculator tags for an attribute.
  ///
  /// Query-responders are ultimately responsible for providing tags when fetching
  /// a attribute-calculator, but this method is a convenience since many responders
  /// will follow the same pattern.
  ///
  /// Pass \a inheritedTypes as true when passing the result to
  /// vtkCellGridResponders::AttributeCalculator() (so that any responder which
  /// applies to an inherited class will be used to find a calculator).
  /// Pass \a inheritedTypes as false when using the result to register a
  /// calculator (so that the calculator is not made available to parent classes
  /// of this cell type).
  vtkCellGridResponders::TagSet GetAttributeTags(
    vtkCellAttribute* attribute, bool inheritedTypes = false);

protected:
  /// Construct a CW-complex.
  vtkCWCell();
  /// Destroy a CW-complex.
  ~vtkCWCell() override;

#if 0
  /// The number of vertex CW-cells in this mesh.
  vtkTypeUInt64 NumberOfVertices{ 0 };
#endif

#if 0
  /// This defines the range of valid Vertex IDs and also the location of each vertex.
  ///
  /// It should have 1-3 components per tuple if IsHomogenous is false and 2-4 otherwise.
  vtkSmartPointer<vtkDataArray> VertexCoodinates;

  /// True if the final coordinate of VertexCoordinates is a denominator.
  bool IsHomogeneous;
#endif

#if 1
  /// This method is used by AddDomain() to ensure \a members are of the
  /// proper type and have unique children if the class requires it.
  bool CheckDomainMembers(const std::vector<std::int64_t>& members, vtkStringToken className);

  /// The next ID to be assigned.
  std::uint64_t NextId{ 1 };

  /// The next ID to be assigned to a vertex.
  vtkIdType NextVertex{ 0 };
  vtkIdType NextWire{ 0 };
  vtkIdType NextLoop{ 0 };
  vtkIdType NextFacet{ 0 };
  vtkIdType NextShell{ 0 };
  vtkIdType NextVolume{ 0 };
  vtkIdType NextDomain{ 0 };

  /// A map from Vertex ID to a record that includes the offset of the vertex's coordinates
  /// (in the array of coordinates to be provided by shape-attribute).
  ///
  /// This map allows CW vertex IDs to be non-consecutive while point coordinates should
  /// always be a 0-based consecutive vtkDataArray of tuples.
  std::unordered_map<std::uint64_t, VertexRecord> Vertices;

  /// IDs of all vertices in all wires; in order. The array must be integer-valued and unsigned.
  vtkSmartPointer<vtkDataArray> WireVertices;

  /// A map from Wire ID to a record that holds the start and number of vertices as well as
  /// whether the wire is a closed loop (i.e., periodic) or not.
  std::unordered_map<std::uint64_t, WireRecord> Wires;

  /// The IDs of wires in all loops.
  vtkSmartPointer<vtkDataArray> LoopWires;

  /// Metadata for all loops.
  std::unordered_map<std::uint64_t, LoopRecord> Loops;

  /// The IDs of loops in all facets
  vtkSmartPointer<vtkDataArray> FacetLoops;

  /// Metadata for a facet of loops.
  std::unordered_map<std::uint64_t, FacetRecord> Facets;

  /// The IDs of facets in all shells.
  vtkSmartPointer<vtkDataArray> ShellFacets;

  /// Metadata for all shells.
  std::unordered_map<std::uint64_t, ShellRecord> Shells;

  /// The IDs of all shells in all volumes.
  vtkSmartPointer<vtkDataArray> VolumeShells;

  /// Metadata for all volumes.
  std::unordered_map<std::uint64_t, VolumeRecord> Volumes;

  /// IDs for all members of all classes.
  vtkSmartPointer<vtkDataArray> ClassMembers;

  /// All classes of cells.
  std::unordered_map<vtkStringToken, ClassRecord> Classes;

  /// The IDs of all member IDs of a domain.
  vtkSmartPointer<vtkDataArray> DomainMembers;

  /// Metadata for all domains
  std::unordered_map<std::uint64_t, DomainRecord> Domains;

  /// Reverse lookup of immediate dependencies of all cells.
  std::unordered_map<std::uint64_t, std::unordered_set<std::uint64_t>> Dependencies;

#else
  /// IDs of all vertices in all wires; in order. The array must be integer-valued and unsigned.
  vtkSmartPointer<vtkDataArray> WireVertices;
  /// Tuple ID offsets into the WireVertices array.
  ///
  /// Each tuple in this array corresponds to the start/end of a wire's vertices in WireVertices.
  /// This array must start at 0 and be monotonically increasing. Its final value should be
  /// equal to WireVertices->GetNumberOfTuples().
  ///
  /// The number of wires in the mesh is WireOffsets->GetNumberOfTuples() - 1.
  vtkSmartPointer<vtkDataArray> WireOffsets;

  /// IDs of all wires in a facet; in order.
  ///
  /// The first ID in the array is the outer wire; all others are inner wires (voids).
  /// The array must be integer-valued and signed (to indicate the orientation of the wire
  /// within the facet).
  vtkSmartPointer<vtkDataArray> FacetWires;
  /// Tuple ID offsets into the FacetWires array.
  ///
  /// Each tuple in this array corresponds to the start/end of a facet's wires in FacetWires.
  /// This array must start at 0 and be monotonically increasing. Its final value should be
  /// equal to FacetWires->GetNumberOfTuples().
  ///
  /// The number of facets in the mesh is FacetOffsets->GetNumberOfTuples() - 1.
  vtkSmartPointer<vtkDataArray> FacetOffsets;

  /// IDs of all facets in a shell. Order is unimportant.
  ///
  /// The array must be integer-valued and signed (to indicate the orientation of the facet
  /// within the shell).
  vtkSmartPointer<vtkDataArray> ShellFacets;
  /// Tuple ID offsets into the ShellFacets array.
  ///
  /// Each tuple in this array corresponds to the start/end of a facet's wires in ShellFacets.
  /// This array must start at 0 and be monotonically increasing. Its final value should be
  /// equal to ShellFacets->GetNumberOfTuples().
  vtkSmartPointer<vtkDataArray> ShellOffsets;

  /// IDs of all shells in a volume. The first entry is the outer shell; all others are inner shells (voids).
  ///
  /// The array must be integer-valued and signed (to indicate the orientation of the shell
  /// within the volume).
  vtkSmartPointer<vtkDataArray> VolumeShells;
  /// Tuple ID offsets into the VolumeShells array.
  ///
  /// Each tuple in this array corresponds to the start/end of a volume's shells in VolumeShells.
  /// This array must start at 0 and be monotonically increasing. Its final value should be
  /// equal to VolumeShells->GetNumberOfTuples().
  vtkSmartPointer<vtkDataArray> VolumeOffsets;
#endif

  /// An array holding per-point "ghost" information (or null).
  ///
  /// If this array is non-null, then the mesh is distributed across
  /// multiple vtkCellGrid instances and this array has a mark for
  /// each point that is either 0 or from vtkDataSetAttributes::PointGhostTypes.
  ///
  /// Vertices marked as ghosts may be referenced by any wire but a volume's
  /// vertices (across all shells/facets/loops/wires) must have have least one vertex
  /// that is not marked as a ghost until ghost cells are supported (which they
  /// are not currently).
  vtkDataArray* NodalGhostMarks{ nullptr };

  /// This determines what should be selected.
  ///
  /// A value of -1 indicates the rendered cell (vertex, wire, facet) should
  /// be selected. Non-negative values indicate that attached IDs of the given
  /// IdTypes should be selected.
  int SelectionType{ -1 };
private:
  vtkCWCell(const vtkCWCell&) = delete;
  void operator=(const vtkCWCell&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif
