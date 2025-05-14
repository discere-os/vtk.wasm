#ifndef vtkDGOperatorScratch_h
#define vtkDGOperatorScratch_h

#include "vtkFiltersCellGridModule.h" // For export macro.
#include "vtkType.h" // For vtkTypeUInt64.
#include "vtkIndent.h" // For PrintSelf.

#include <array> // For API.
#include <iostream> // For API.
#include <vector> // For ivars.

VTK_ABI_NAMESPACE_BEGIN

/// Scratch space for interpolating vtkCellAttribute data on a vtkDGCell instance.
///
/// The vtkDGCell class allows any cellId (which names a cell) to correspond to
/// a **primary** cell (i.e., one that is indepdendent of other cells) or
/// a **side** cell (i.e., one defined as the boundary to a higher-dimensional cell).
/// This scratch storage holds tuple values looked up in vtkDataArrays that describe
/// the entire mesh. These tuple values are used to assemble a matrix of coefficients
/// that are multiplied by an operator matrix to obtain the value of the operator at
/// some point in space inside the cell.
///
/// In the case the operator is a "basis" operator, the value corresponds to the
/// cell-attribute's value. If the operator is a "gradient", each value corresponds
/// to the derivative of the cell-attribute with respect to each spatial dimension.
/// Similarly, the "curl" and "div" operators produce vectors in reference-coordinate
/// space that must be transformed by the shape cell-attribute into world coordinates.
/// Some function spaces may provide operators that return integrals of attributes
/// without using quadrature.
class VTKFILTERSCELLGRID_EXPORT vtkDGOperatorScratch
{
public:
  /// Print the scratch space data to \a os.
  void PrintSelf(std::ostream& os, const vtkIndent& indent);

  /// The ID of the cell whose data has been assembled into \a Coefficients.
  vtkTypeUInt64 CurrentCellId{ ~0ULL };

  /// The ID of the primary whose data has been assembled into \a Coefficients.
  ///
  /// Since multiple sides (each of which is a cell with its own cell ID)
  /// may refer to the same PrimaryId, this may save the expense of fetching
  /// and assembling data into \a Coefficients.
  vtkTypeUInt64 PrimaryId{ ~0ULL };

  /// For cell IDs that correspond to sides, this holds the (cell ID, side ID)
  /// for the \a CurrentCellId.
  std::vector<vtkTypeUInt64> SideConnectivity;

  /// The connectivity data for a single primary indicated by PrimaryId.
  ///
  /// This is only populated if cells share DOFs.
  /// Otherwise, only \a Coefficients is populated.
  std::vector<vtkTypeUInt64> PrimaryConnectivity;

  /// The shape of the Coefficients matrix.
  ///
  /// This is populated by vtkDGAssembleCellData's constructor.
  std::array<int, 2> CoeffSize;

  /// The assembled coefficient values for a single cell ID.
  std::vector<double> Coefficients;

  /// The operator function-value vector.
  ///
  /// This is storage used to hold a matrix (or tensor) of
  /// functions evaluated at parameters specified by an input iterator.
  /// Result is then multiplied with this->Coefficients to obtain
  /// either the final value (into the output iterator) or an
  /// intermediate then normalized by the shape Jacobian.
  std::vector<double> OperatorValues;
};

VTK_ABI_NAMESPACE_END

#endif // vtkDGOperatorScratch_h
