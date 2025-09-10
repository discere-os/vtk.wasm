#ifndef vtkDGAssembleCellData_h
#define vtkDGAssembleCellData_h

#include "vtkDGOperatorScratch.h" // For ivar.
#include "vtkStringToken.h"

/**\brief Base class for assembling cell data into scratch space
 *        for operator evaluation.
 */
class vtkDGAssembleCellDataBase
{
public:
  vtkDGAssembleCellDataBase(
    vtkDGCell* cellType, vtkCellAttribute* cellAttribute, vtkDGOperatorScratch* scratch)
    : CellType(cellType)
    , Attribute(cellAttribute)
    , Scratch(scratch)
  {
    if (!this->CellType || !this->Attribute || !this->Scratch)
    {
      vtkGenericWarningMacro("DOF assembler passed null data.");
      return;
    }
    this->RebuildSourceMap();
  }

  /// Clear and rebuild this->SourceMap.
  ///
  /// If you modify cells in a vtkDGCell by changing the blanking, connectivity
  /// arrays, or number of this->CellType->SideSpecs entries, call this method
  /// before performing any interpolation.
  void RebuildSourceMap()
  {
    this->SourceMap.clear();
    // Build SourceMap to quickly find vtkDGCell::Source* for a given cellId.
    auto& cellSpec(this->CellType->GetCellSpec());
    if (!cellSpec.Blanked)
    {
      vtkTypeUInt64 pastLastCell = cellSpec.Offset + cellSpec.Connectivity->GetNumberOfTuples();
      this->SourceMap[pastLastCell] = &cellSpec;
    }
    for (auto& sideSpec : this->CellType->GetSideSpecs())
    {
      if (!sideSpec.Blanked)
      {
        vtkTypeUInt64 pastLastCell = sideSpec.Offset + sideSpec.Connectivity->GetNumberOfTuples();
        this->SourceMap[pastLastCell] = &sideSpec;
      }
    }
  }

  /// Return the scratch space holding data for interpolation.
  const vtkDGOperatorScratch* GetScratch() const { return this->Scratch; }
  vtkDGOperatorScratch* GetScratch() { return this->Scratch; }

  /// Return the cell type this assembly is performed for.
  vtkDGCell* GetCellType() { return this->CellType; }

  /// Return the cell source for a given \a cellId.
  ///
  /// This will return nullptr if \a cellId is not handled by
  /// any CellSpec/SideSpec in this->CellType.
  vtkDGCell::Source* GetCellSource(vtkTypeUInt64 cellId)
  {
    auto it = this->SourceMap.upper_bound(cellId);
    if (it == this->SourceMap.end())
    {
      it = this->SourceMap.begin();
      if (this->SourceMap.empty() || it->second->Offset >= cellId)
      {
        vtkErrorWithObjectMacro(this->CellType,
          "Invalid cell ID " << cellId << " below all non-blanked " <<
          this->CellType->GetClassName() << " cell identifiers.");
        return nullptr;
      }
    }
    vtkTypeUInt64 lastCellId = it->second->Offset + it->second->Connectivity->GetNumberOfTuples();
    if (lastCellId <= cellId)
    {
      vtkErrorWithObjectMacro(this->CellType,
        "Invalid cell ID " << cellId << " ∉ "
        "[" << it->second->Offset << ", " << lastCellId << "[ for " <<
        this->CellType->GetClassName() << " cells.");
      return nullptr;
    }
    return it->second;
  }

  /// Return the cell attribute this assembly is performed for.
  vtkCellAttribute* GetAttribute() { return this->Attribute; }

protected:
  vtkDGCell* CellType;
  int SourceId;
  vtkCellAttribute* Attribute;
  vtkDGOperatorScratch* Scratch;
  std::map<vtkTypeUInt64, vtkDGCell::Source*> SourceMap;
};

/// An enumeration of the ways arrays are used to assemble values for operators.
///
/// + `UnsharedDOF` indicates that each tuple of the "values" array holds all the
///   coefficients for the entire cell's degrees of freedom (DOF).
/// + `SharedDOF` indicates that each tuple of the "values" array holds
///   coefficients for a single degree of freedom (DOF) in the cell;
///   the "connectivity" array holds a single index into the "values" array
///   for each DOF.
/// + `PermutedSharedDOF` indicates that each tuple of the "values" array holds
///   coefficients for a singled DOF in the cell; however, the "connectivity"
///   array holds starting locations in "values" for 1 **or more** DOF tuples
///   of coefficients. The "permutations" array specifies – for some entries
///   in the "connectivity" tuple – how to permute and adjust signs of
///   multiple consecutive entries in the "values" array to obtain coefficients
///   for 1 or more DOF in the cell.
/// + `Side` indicates that the attribute is undefined on primary cells and
///   takes on a single value per side as specified in the "values" array –
///   which has one tuple per side rather than a tuple per primary or per DOF.
///   A separate, single-tuple "primary" array may hold the value taken on
///   interior to primary cells; if not present, NaN is reported.
/// + `Block` indicates that the attribute takes on a single value; either
///   the first tuple of the "values" array is used or, if a "block" array
///   is present, the "block"-th tuple in the "values" array is used.
enum AssemblyMethod
{
  UnsharedDOF,       // cellId (→ sideId) → primaryId → values
  SharedDOF,         // cellId (→ sideId) → primaryId → connectivity → values
  PermutedSharedDOF, // cellId (→ sideId) → primaryId → connectivity+permutations → values
  Side,              // cellId  → sideId  → values
  Block              // blockId → values
};

/**\brief Assemble array data for one cell from a vtkCellAttribute into scratch space.
  *
  * This assembly must accept a cell ID from an input parameter-iterator and use
  * that cell ID to properly marshall array data into scratch space depending on
  *
  * + Whether the \a cellId corresponds to a primary or side (based on locating the
  *   vtkDGCell::Source instance containing the \a cellId). If the cell is a side,
  *   then the side-connectivity must be used to determine the corresponding
  *   \a primaryId. Otherwise the \a primaryId must be ascertained from the \a cellId
  *   (via vtkDGCell::Source::Offset).
  * + Whether the \a cellAttribute uses DOF sharing (for continuity) or not (allowing
  *   discontinuities at cell boundaries). If sharing DOF, a \a connectivity matrix must
  *   be used to look up tuples in a \a values array. Otherwise, the entire tuple from
  *   the \a primaryId's row of \a values must be copied into scratch. In the case of
  *   block-constant data, the \a primaryId is ignored in favor of a separately-supplied
  *   \a blockId array index (via the vtkCellAttribute::CellTypeInfo::ArraysByRole map).
  *
  * The process above must terminate early when the \a scratch space indicates
  * the proper \a cellId (or \a primaryId or \a blockId) is already resident.
  *
  * When the vtkCellAttribute::CellTypeInfo::FunctionSpace indicates normalization
  * is required, the process above must be duplicated for the shape attribute's
  * coefficients as well. The shape attribute will reference the same \a cellId or
  * \a primaryId, but may share DOF (or not share DOF) independently of the attribute
  * being interpolated.
  */
template<AssemblyMethod AttributeAssembly>
class vtkDGAssembleCellData;

// Specialization of vtkDGAssembleCellData to cells with shared coefficients.
template<>
class vtkDGAssembleCellData<UnsharedDOF> : public vtkDGAssembleCellDataBase
{
public:
  vtkDGAssembleCellData(
    vtkDGCell* cellType, vtkCellAttribute* cellAttribute,
    vtkDGOperatorScratch* scratch)
    : vtkDGAssembleCellDataBase(cellType, cellAttribute, scratch)
  {
    using namespace vtk::literals;
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"_token);
    if (valuesArray && this->Scratch->CoeffSize[1])
    {
      this->Scratch->CoeffSize[0] = valuesArray->GetNumberOfComponents() / this->Scratch->CoeffSize[1];
      this->Scratch->Coefficients.resize(this->Scratch->CoeffSize[0] * this->Scratch->CoeffSize[1]);
    }
  }

  /// Using the input parameter iterator's current state, fetch values
  /// into the scratch Coefficients vector.
  void AssembleCoefficients(vtkTypeUInt64 cellId)
  {
    using namespace vtk::literals;
    if (this->Scratch->CurrentCellId == cellId)
    {
      // No work to do.
      return;
    }
    auto* cellSource = this->GetCellSource(cellId);
    if (!cellSource)
    {
      // Error already emitted.
      return;
    }
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"_token);
    if (!valuesArray)
    {
      vtkErrorWithObjectMacro(this->Attribute,
        "Attribute \"" << this->Attribute->GetName().Data() << "\" is "
        "missing \"values\" array "
        "for \"" << this->CellType->GetClassName() << "\".");
      return;
    }
    this->Scratch->CurrentCellId = cellId;
    auto tupleId = cellId - cellSource->Offset;
    if (cellSource->SideType >= 0)
    {
      this->Scratch->SideConnectivity.resize(2);
      cellSource->Connectivity->GetUnsignedTuple(tupleId, this->Scratch->PrimaryConnectivity.data());
      if (this->Scratch->SideConnectivity[0] == this->Scratch->PrimaryId)
      {
        // No work to do; new side but the same primary as the last evaluation.
        return;
      }
      this->Scratch->PrimaryId = this->Scratch->SideConnectivity[0];
      auto& primarySource(this->CellType->GetCellSource(-1));
      tupleId = this->Scratch->PrimaryId - primarySource.Offset;
    }
    else
    {
      if (this->Scratch->PrimaryId == cellId)
      {
        // No work to do; new cellId but same primary as the last evaluation.
        return;
      }
      this->Scratch->PrimaryId = cellId;
    }
    // At this point, tupleId is the offset into an array of primary cells.
    // this->Scratch->Coefficients.resize(valuesArray->GetNumberOfComponents());
    this->Scratch->Coefficients.resize(this->Scratch->CoeffSize[0] * this->Scratch->CoeffSize[1]);
    valuesArray->GetTuple(tupleId, this->Scratch->Coefficients.data());
  }
};

// Specialization of vtkDGAssembleCellData to cells with shared coefficients.
template<>
class vtkDGAssembleCellData<SharedDOF> : public vtkDGAssembleCellDataBase
{
public:
  vtkDGAssembleCellData(
    vtkDGCell* cellType, vtkCellAttribute* cellAttribute,
    vtkDGOperatorScratch* scratch)
    : vtkDGAssembleCellDataBase(cellType, cellAttribute, scratch)
  {
    using namespace vtk::literals;
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"_token);
    auto* connectivity = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("connectivity"_token);
    if (valuesArray && connectivity)
    {
      this->Scratch->CoeffSize[0] = valuesArray->GetNumberOfComponents();
      this->Scratch->CoeffSize[1] = connectivity->GetNumberOfComponents();
      this->Scratch->Coefficients.resize(this->Scratch->CoeffSize[0] * this->Scratch->CoeffSize[1]);
    }
  }

  /// Using the input parameter iterator's current state, fetch values
  /// into the scratch Coefficients vector.
  void AssembleCoefficients(vtkTypeUInt64 cellId)
  {
    using namespace vtk::literals;
    if (this->Scratch->CurrentCellId == cellId)
    {
      // No work to do.
      return;
    }
    auto* cellSource = this->GetCellSource(cellId);
    if (!cellSource)
    {
      // Error already emitted.
      return;
    }
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"_token);
    auto* connectivity = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("connectivity"_token);
    if (!valuesArray || !connectivity)
    {
      vtkErrorWithObjectMacro(this->Attribute,
        "Attribute \"" << this->Attribute->GetName().Data() << "\" is "
        "missing \"values\" or \"connectivity\" array "
        "for \"" << this->CellType->GetClassName() << "\".");
      return;
    }
    this->Scratch->CurrentCellId = cellId;
    auto tupleId = cellId - cellSource->Offset;
    if (cellSource->SideType >= 0)
    {
      this->Scratch->SideConnectivity.resize(2);
      cellSource->Connectivity->GetUnsignedTuple(tupleId, this->Scratch->PrimaryConnectivity.data());
      if (this->Scratch->SideConnectivity[0] == this->Scratch->PrimaryId)
      {
        // No work to do; new side but the same primary as the last evaluation.
        return;
      }
      this->Scratch->PrimaryId = this->Scratch->SideConnectivity[0];
      auto& primarySource(this->CellType->GetCellSource(-1));
      tupleId = this->Scratch->PrimaryId - primarySource.Offset;
    }
    else
    {
      if (this->Scratch->PrimaryId == cellId)
      {
        // No work to do; new cellId but same primary as the last evaluation.
        return;
      }
      this->Scratch->PrimaryId = cellId;
    }
    // At this point, tupleId is the offset into an array of primary cells.
    this->Scratch->PrimaryConnectivity.resize(connectivity->GetNumberOfComponents());
    connectivity->GetUnsignedTuple(tupleId, this->Scratch->PrimaryConnectivity.data());

    // Now fetch data for each connectivity entry. Note that for higher order cells,
    // a connectivity entry may also have a matching permutation that dictates how
    // multiple involved DOF starting at the pointId must be reordered.
    // If no permutation array exists, then we assume the connectivity entries are
    // all single offsets into the values array.
    vtkDataArray* permutationArray = nullptr;
    if (!permutationArray)
    {
      std::uint64_t offset = 0;
      // The primary connectivity size dictates the coefficient matrix size
      // (because there is a single coefficient tuple per connectivity entry).
      this->Scratch->Coefficients.resize(this->Scratch->CoeffSize[0] * this->Scratch->CoeffSize[1]);
      // this->Scratch->Coefficients.resize(valuesArray->GetNumberOfComponents() *
      //   this->Scratch->PrimaryConnectivity.size());
      for (const auto& conn : this->Scratch->PrimaryConnectivity)
      {
        valuesArray->GetTuple(conn, this->Scratch->Coefficients.data() + offset);
        offset += valuesArray->GetNumberOfComponents();
      }
    }
    else
    {
      vtkErrorWithObjectMacro(this->CellType, "Permuted DOF not supported yet.");
      // NB: The primary connectivity size is less than or equal to the
      //     Coefficient matrix size as some connectivity entries may correspond
      //     to a contiguous range of coefficient tuples that will be permuted
      //     (in order and/or sign) during assembly into non-contiguous regions
      //     of the scratch Coefficient matrix.
    }
  }
};

// Specialization of vtkDGAssembleCellData to side-fields.
template<>
class vtkDGAssembleCellData<Side> : public vtkDGAssembleCellDataBase
{
public:
  vtkDGAssembleCellData(
    vtkDGCell* cellType, vtkCellAttribute* cellAttribute, vtkDGOperatorScratch* scratch)
    : vtkDGAssembleCellDataBase(cellType, cellAttribute, scratch)
  {
    using namespace vtk::literals;
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>(this->CellType->GetSideSpecArrayRole(0));
    if (valuesArray)
    {
      this->Scratch->CoeffSize[0] = valuesArray->GetNumberOfComponents();
      this->Scratch->CoeffSize[1] = 1;
    }
  }

  /// Using the input parameter iterator's current state, fetch values
  /// into the scratch Coefficients vector.
  void AssembleCoefficients(vtkTypeUInt64 cellId)
  {
    using namespace vtk::literals;
    if (this->Scratch->CurrentCellId == cellId)
    {
      // No work to do.
      return;
    }
    auto* cellSource = this->GetCellSource(cellId);
    if (!cellSource)
    {
      // Error already emitted.
      return;
    }
    auto cellTypeInfo = this->Attribute->GetCellTypeInfo(this->CellType->GetClassName());
    auto* valuesArray = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("values"_token);
    if (!valuesArray)
    {
      vtkErrorWithObjectMacro(this->Attribute,
        "Attribute \"" << this->Attribute->GetName().Data() << "\" is "
        "missing \"values\" array "
        "for \"" << this->CellType->GetClassName() << "\".");
      return;
    }

    // this->Scratch->Coefficients.resize(valuesArray->GetNumberOfComponents());
    this->Scratch->Coefficients.resize(this->Scratch->CoeffSize[0] * this->Scratch->CoeffSize[1]);
    this->Scratch->CurrentCellId = cellId;
    // Handle values for primary cells.
    if (cellSource->SideType < 0)
    {
      auto* primaryCellValue = cellTypeInfo.GetArrayForRoleAs<vtkDataArray>("primary"_token);
      if (primaryCellValue->GetNumberOfComponents() != valuesArray->GetNumberOfComponents())
      {
        vtkErrorWithObjectMacro(this->Attribute,
          "Substitute value for primary cells must have the same number of "
          "components (" << primaryCellValue->GetNumberOfComponents() << ") as "
          "side values (" << valuesArray->GetNumberOfComponents() << ").");
        return;
      }
      if (primaryCellValue->GetNumberOfTuples() < 1)
      {
        vtkErrorWithObjectMacro(this->Attribute,
          "Substitute value for primary cells must have at least 1 tuple.");
        return;
      }
      if (primaryCellValue)
      {
        primaryCellValue->GetTuple(0, this->Scratch->Coefficients.data());
      }
      else
      {
        // Record NaN values for all coefficients.
        for (int ii = 0; ii < valuesArray->GetNumberOfComponents(); ++ii)
        {
          this->Scratch->Coefficients[ii] = std::numeric_limits<double>::quiet_NaN();
        }
      }
      return;
    }
    else
    {
      // TODO:
    }
    auto tupleId = cellId - cellSource->Offset;
    valuesArray->GetTuple(tupleId, this->Scratch->Coefficients.data());
  }
};

#endif // vtkDGAssembleCellData_h
