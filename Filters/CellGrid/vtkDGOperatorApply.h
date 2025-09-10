#ifndef vtkDGOperatorApply_h
#define vtkDGOperatorApply_h

#include "vtkCellAttribute.h"
#include "vtkDGCell.h"
#include "vtkDGOperatorEntry.h"
#include "vtkDGOperatorScratch.h"
#include "vtkDoubleArray.h"
#include "vtkFloatArray.h"

#include "vtk_eigen.h"
#include VTK_EIGEN(Eigen)

#include <vector>

VTK_ABI_NAMESPACE_BEGIN

/**\brief Apply an operator by evaluating it at a parameter value
  *       multiplying the resulting matrix by coefficients that have
  *       been assembled in scratch space.
  *
  * The \a result data may be either a vector of floating-point
  * storage or a vtkDataArray (either vtkDoubleArray or vtkFloatArray).
  * In either case, the constructor will ensure the result has adequate
  * space.
  */
class vtkDGOperatorApply;
{
public:
  vtkDGOperatorApply(
    vtkDGCell* cellType, vtkCellAttribute* cellAtt, const vtkDGOperatorEntry* entry,
    vtkDGOperatorScratch* scratch)
    : Attribute(cellAtt)
    , Operator(entry)
    , Scratch(scratch)
  {
    if (!cellType || !cellAtt || !entry || !scratch)
    {
      vtkGenericWarningMacro("vtkDGOperatorApply was passed invalid parameters.");
      return;
    }
  }

  void Apply(const std::vector<double>& param, vtkDGFixedParameters* fp, double* result)
  {
    // Ensure scratch space is allocated.
    int numFunctions = this->Operator->NumberOfFunctions(nullptr);
    this->Scratch->OperatorValues.resize(numFunctions * this->Operator->OperatorSize);
    this->Result.resize(this->Attribute->GetNumberOfComponents() * this->Operator->OperatorSize);

    // assert(param.size() == this->CellType->GetDimension());
    this->Operator->Op(param, this->Scratch->OperatorValues, nullptr);

    // Map the scratch-space cell coefficient-vector to an eigen coefficient matrix
    // assert(this->Result.size() == this->Attribute->GetNumberOfComponents() * this->Operator->OperatorSize);

    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> coeffMat(
      this->Scratch->Coefficients.data(), this->Scratch->CoeffSize[0], this->Scratch->CoeffSize[1]);
    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> fnMat(
      this->Scratch->OperatorValues.data(), numFunctions, this->Operator->OperatorSize);
    Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> value(
      result, this->Scratch->CoeffSize[0], this->Operator->OperatorSize);
    value = coeffMat * fnMat;

    std::cout << coeffMat << " × " << fnMat << " = " << value << "\n";
  }

protected:
  vtkCellAttribute* Attribute;
  const vtkDGOperatorEntry* Operator;
  vtkDGOperatorScratch* Scratch;
};

VTK_ABI_NAMESPACE_END

#endif // vtkDGOperatorApply_h
