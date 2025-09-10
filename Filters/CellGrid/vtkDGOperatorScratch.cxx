#include "vtkDGOperatorScratch.h"

#include "vtk_eigen.h"
#include VTK_EIGEN(Eigen)

VTK_ABI_NAMESPACE_BEGIN

namespace
{

template<typename ValueType>
std::ostream& dumpVector(std::ostream& os, const std::vector<ValueType>& values)
{
  if (values.empty())
  {
    os << " (empty)";
  }
  for (const auto& value : values)
  {
    os << " " << value;
  }
  return os;
}

} // anonymous namespace

void vtkDGOperatorScratch::PrintSelf(std::ostream& os, const vtkIndent& indent)
{
  os << indent << "CurrentCellId: " << this->CurrentCellId << "\n";
  os << indent << "PrimaryId: " << this->PrimaryId << "\n";
  os << indent << "SideConnectivity:"; dumpVector(os, this->SideConnectivity); os << "\n";
  os << indent << "PrimaryConnectivity:"; dumpVector(os, this->PrimaryConnectivity); os << "\n";
  os << indent << "Coefficients:"; dumpVector(os, this->Coefficients); os << "\n";
  os << indent << "OperatorValues:"; dumpVector(os, this->OperatorValues); os << "\n";

#if 0
  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> coeffMat(
    this->Coefficients.data(), this->Coefficients.size() / 8, 8);
  os << coeffMat << " was coeffMat\n";

  Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>> fnMat(
    this->OperatorValues.data(), 8, this->OperatorValues.size() / 8);
  os << fnMat << " was fnMat\n";
#endif // For debugging only
}

VTK_ABI_NAMESPACE_END
