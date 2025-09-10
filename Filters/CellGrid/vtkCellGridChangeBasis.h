// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkCellGridChangeBasis_h
#define vtkCellGridChangeBasis_h

#include "vtkCellGridAlgorithm.h"
#include "vtkFiltersCellGrid.h" // For export macro

VTK_ABI_NAMESPACE_BEGIN

/**
 * @class   vtkCellGridChangeBasis
 * @brief   Project a cell-attribute's values from one basis to another.
 *
 * vtkCellGridChangeBasis is a filter that converts a cell-attribute's
 * degrees of freedom from one basis to another.
 * This conversion need not be exact, though responders should strive
 * to be exact if this is possible.
 *
 * When changing a basis, if an attribute's DOFs are shared between
 * multiple cells, it is possible that a single DOF is referenced by
 * cells of different types (which are potentially handled by different
 * responders). The query subclass of this algorithm provides a facility
 * for responders to coordinate computation of a new value for shared DOF.
 * If vtkCellAttribute::CellTypeInfo indicates that DOFSharing is enabled,
 * a responder can ask the for query's DOF map for a given vtkDataArray and
 * store values suggested for its cells in this map.
 * Then, during the ReconcileDOF, the responder registered to a non-empty
 * DOF map entry can compute an appropriate value for the DOF values or use
 * the query's utility to simply average the values.
 *
 * This filter was designed specifically to convert from HGRAD (Lagrange)
 * basis functions to Bernstein-Bezier basis functions of the same polynomial
 * order – specifically so that downstream processing, such as isocontour
 * computation, can use the convex hull and (for curves) variation diminishing
 * properties of the Bernstein basis to simplify their work.
 */
class VTKFILTERSCELLGRID_EXPORT vtkCellGridChangeBasis : public vtkCellGridAlgorithm
{
public:
  ///@{
  /**
   * Standard methods for instantiation, obtaining type information, and
   * printing.
   */
  static vtkCellGridChangeBasis* New();
  vtkTypeMacro(vtkCellGridChangeBasis, vtkCellGridAlgorithm);
  void PrintSelf(ostream& os, vtkIndent indent) override;
  ///@}

  /// A structure to hold values inferred for all the cells referencing a shared DOF.
  struct DOFMapEntry
  {
    /// The cell-type responder in charge of merging entries during the ReconcileDOF pass. 
    vtkStringToken Responsible;

    /// An array of arrays holding DOF values inserted for each cell referencing the DOF.
    ///
    /// The outer array is sized to match the number of tuples in the vtkDataArray
    /// used as a key to this DOFMapEntry value. This inner array should be of size M*N
    /// where M is the number of cells referencing the DOF and N is the number of
    /// components-per-tuple of the vtkDataArray.
    std::vector<std::vector<double>> Values;
  };

  /**
   * Return the MTime also considering the query.
   */
  vtkMTimeType GetMTime() override;

  /** @class Query
   * @brief A cell-grid query for changing cell-attribute basis functions.
   */
  class Query : public vtkCellGridQuery
  {
  public:
    ///@{
    /**
     * Standard methods for instantiation, obtaining type information, and
     * printing.
     */
    static Query* New();
    vtkTypeMacro(vtkCellGridChangeBasis::Query, vtkCellGridQuery);
    void PrintSelf(ostream& os, vtkIndent indent) override;
    ///@}

    /// Construct a query.
    Query();
    ~Query() override;

    /**
     * Return the MTime also considering the cell-attribute.
     */
    vtkMTimeType GetMTime() override;

    ///@{
    /**
     * Specify the cell-attribute to be converted.
     */
    virtual void SetCellAttribute(vtkCellAttribute*);
    vtkGetObjectMacro(CellAttribute, vtkCellAttribute);
    ///@}

    ///@{
    /**
     * Set/get the function space that should be converted.
     */
    vtkSetStringTokenMacro(SourceFunctionSpace);
    vtkGetStringTokenMacro(SourceFunctionSpace);
    ///@}

    ///@{
    /**
     * Set/get the basis that should be converted.
     */
    vtkSetStringTokenMacro(SourceBasis);
    vtkGetStringTokenMacro(SourceBasis);
    ///@}

    ///@{
    /**
     * Set/get the order that should be converted.
     */
    vtkSetMacro(SourceOrder, int);
    vtkGetMacro(SourceOrder, int);
    ///@}

    ///@{
    /**
     * Set/get the destination function space.
     */
    vtkSetStringTokenMacro(TargetFunctionSpace);
    vtkGetStringTokenMacro(TargetFunctionSpace);
    ///@}

    ///@{
    /**
     * Set/get the destination basis.
     */
    vtkSetStringTokenMacro(TargetBasis);
    vtkGetStringTokenMacro(TargetBasis);
    ///@}

    ///@{
    /**
     * Set/get the order that should be converted.
     */
    vtkSetMacro(TargetOrder, int);
    vtkGetMacro(TargetOrder, int);
    ///@}

    /// Clear the DOFMap for each invocation.
    bool Initialize() override;
    bool Finalize() override;

    /// This query performs 2 passes.
    bool IsAnotherPassRequired() override;

    /// The names of the 2 passes for this query.
    enum PassType
    {
      ChangeBasis, //!< The first pass computes updated basis values.
      ReconcileDOF //!< The second pass allows responders to reconcile multiply-constrained DOF.
    };

    ///@{
    /// Return a map responders may populate with new basis values for shared DOF.
    const std::unordered_map<vtkDataArray*, DOFMapEntry>& GetDOFMap() const { return this->DOFMap; }
    std::unordered_map<vtkDataArray*, DOFMapEntry>& GetDOFMap() { return this->DOFMap; }
    ///@}

    /// A convenience method for responders to create arrays at
    /// the requested output precision given an \a input array.
    vtkDataArray* CreateNewDataArray(vtkDataArray* input) const;

  protected:
    vtkCellAttribute* CellAttribute{ nullptr };
    vtkStringToken SourceFunctionSpace;
    vtkStringToken SourceBasis;
    int SourceOrder{ -1 };
    vtkStringToken TargetFunctionSpace;
    vtkStringToken TargetBasis;
    int TargetOrder{ -1 };
    std::unordered_map<vtkDataArray*, DOFMapEntry> DOFMap;
    int OutputPointsPrecision{ vtkAlgorithm::DesiredOutputPrecision::DEFAULT_PRECISION };
  };

  ///@{
  /// Methods on the algorithm that simply forward data to the request.
  void SetCellAttribute(vtkCellAttribute* att);
  void SetSourceFunctionSpace(char* functionSpace);
  void SetSourceBasis(char* basis);
  void SetSourceOrder(int order);
  void SetTargetFunctionSpace(char* functionSpace);
  void SetTargetBasis(char* basis);
  void SetTargetOrder(int order);
  ///@}

protected:
  vtkCellGridChangeBasis();
  ~vtkCellGridChangeBasis() override;

  int RequestData(vtkInformation*, vtkInformationVector**, vtkInformationVector*) override;

  vtkNew<Query> Request;

private:
  vtkCellGridChangeBasis(const vtkCellGridChangeBasis&) = delete;
  void operator=(const vtkCellGridChangeBasis&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif
