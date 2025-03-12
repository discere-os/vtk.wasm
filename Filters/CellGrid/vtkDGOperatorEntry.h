// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause
#ifndef vtkDGOperatorEntry_h
#define vtkDGOperatorEntry_h

#include "vtkObject.h"

#include "vtkFiltersCellGridModule.h" // For export macro.
#include "vtkStringToken.h"           // For ivar.
#include "vtkMath.h"                  // For FixedParameters API.

#include <array>
#include <vector>

VTK_ABI_NAMESPACE_BEGIN

/**
 * @class   vtkDGOperatorEntry
 * @brief   A record for a basis in a function space that is specific to one cell shape.
 *
 * OperatorName → vtkCellAttribute::CellTypeInfo (FS, Basis, Order) → CellShape →
 * vtkDGOperatorEntry.
 *
 * OperatorName: one of "Basis"_token, "BasisGradient"_token, "Curl"_token, "Div"_token, etc.
 * FunctionSpace: one of "constant"_token, "HGRAD"_token, "HCURL"_token, "HDIV"_token, "Bezier"_token.
 * Basis: one of "I"_token, "C"_token, "F"_token.
 * Order: a non-negative integer.
 * CellShape: one of "vtkDGHex"_token, "vtkDGQuad"_token, etc. but may also include
 *    "vtkDeRhamCell"_token, or "vtkDGCell"_token. In this way, if a cell does not
 *    have its own operator it can see whether a more generic version exists.
 *    This accomodates the "constant" function space where all shapes produce the
 *    same function.
 *
 * Note that this class does not hold all the information needed to evaluate an operator;
 * operators that take in fixed parameters (via `FixedParameters*`) must have that information
 * provided by a vtkCellAttribute and/or vtkDGCell instance. The fixed parameters are designed
 * to accommodate 2 use cases:
 * 1. operators that take a polynomial order which may vary (per vtkCellGrid or per cell); and
 * 2. operators that take floating-point parameters which may vary (per vtkCellGrid or per cell).
 * The parameters are fixed for the cell (i.e., they may not vary spatially).
 */
class VTKFILTERSCELLGRID_EXPORT vtkDGOperatorEntry : public vtkObject
{
public:
  /// A base class for fixed parameters passed to operators.
  ///
  /// A single vtkDGOperatorEntry may be responsible for evaluating an
  /// operator at many different fixed (per block of cell) parameters.
  /// We do not want every combination of parameters to result in a
  /// registration ahead of time. (Example: Many probability distributions
  /// have floating-point parameters such as the Poisson and Beta
  /// distributions. Blocks of cells with the same parameter value
  /// should be able to pass these parameters in at run time.)
  struct FixedParameters
  {
    virtual int GetIntegerProperty(vtkStringToken key) const { return 0; }
    virtual double GetDoubleProperty(vtkStringToken key) const { return vtkMath::Nan(); }
  };

  /// A subclass of FixedParameters for passing polynomial order(s) as a parameter.
  ///
  /// The final parameter should be the number of values the operator provides
  /// for the given order (stored in the first parameters).
  struct OrderParameters : public FixedParameters
  {
    OrderParameters() = default;
    OrderParameters(const std::vector<int>& order) : Order(order) { }
    OrderParameters(const OrderParameters&) = delete;
    void operator = (const OrderParameters&) = delete;

    /// The order along each axis of the parameter space, plus a final entry
    /// indicating the number of function values (the product of the orders
    /// along each axis).
    std::vector<int> Order;
    /// Return information about integer-valued fixed parameters.
    int GetIntegerProperty(vtkStringToken key) const override
    {
      using namespace vtk::literals;
      switch (key.GetId())
      {
      case "OrderI"_hash:
        return this->Order[0];
      case "OrderJ"_hash:
        return this->Order[1];
      case "OrderK"_hash:
        return this->Order[2];
      case "NumberOfFunctions"_hash:
        return *this->Order.rbegin();
      default:
        break;
      }
      return 0;
    }
    /// Return the dimension of the parameter space.
    int Dimension() const { return this->Order.size() - 1; }
    /// Return the order along the \a axis-th dimension of the parameter space.
    int operator[] (int axis) const
    {
      return this->Order[axis];
    }
  };

  /// The function signature of operators.
  ///
  /// Operators take:
  /// + a 3-tuple of parametric coordinates;
  /// + an n-vector of output operation values; and
  /// + a pointer to their corresponding vtkDGOperatorEntry.
  using OperatorFunction =
    std::function<void(const std::array<double, 3>, std::vector<double>&, FixedParameters*)>;

  vtkTypeMacro(vtkDGOperatorEntry, vtkObject);
  static vtkDGOperatorEntry* New();
  static vtkSmartPointer<vtkDGOperatorEntry> Create(
    int numFunc, int opSize, OperatorFunction op, const std::string& shader);
  void PrintSelf(ostream& os, vtkIndent indent) override;

  vtkDGOperatorEntry() = default;
  vtkDGOperatorEntry(int numFunc, int opSize, OperatorFunction op, const std::string& shader)
    : StaticFunctionCount(numFunc)
    , OperatorSize(opSize)
    , Op(op)
    , ShaderOp(shader)
  {
  }

  /// Entries may be implicitly converted to booleans.
  ///
  /// When the function used to invoke the operation is null,
  /// the conversion returns false. Otherwise it returns true.
  operator bool() const { return !!this->Op; }

  /// Return a glsl string that defines this operator.
  std::string GetShaderString(
    const std::string& functionName, const std::string& parameterName) const;

  /// The number of functions in the basis.
  ///
  /// Note that each basis function may evaluate to a scalar or a vector.
  /// See FunctionSize for more information.
  ///
  /// If this->StaticFunctionCount (initialized at construction) is null,
  /// then \a fixedParams must be non-null and provide an integer property
  /// when passed "NumberOfFunctions"_hash.
  int NumberOfFunctions(FixedParameters* fixedParams = nullptr) const
  {
    using namespace vtk::literals;
    return this->StaticFunctionCount > 0 ? this->StaticFunctionCount :
      fixedParams->GetIntegerProperty("NumberOfFunctions"_token);
  };

  /// The number of coordinates each operator-function evaluates to.
  ///
  /// For H(grad) and constant function spaces, this is 1.
  /// For H(curl) and H(div), this is the dimension of the cell.
  /// For the gradient of H(grad) function spaces, this is the dimension of the cell.
  /// For the gradient of the constant function space, this is 0.
  int OperatorSize{ 1 };

  /// A function you may call to evaluate the operator.
  ///
  /// You pass in the parametric coordinates (always an (r, s, t) 3-tuple) and a
  /// vector to hold the function values.
  ///
  /// The `std::vector<double>` you pass to the \a Op functor must be
  /// resized to hold at least nn = `NumberOfFunctions` * `OperatorSize`
  /// entries **before** you invoke \a Op. The first nn entries will
  /// have new values written to them.
  OperatorFunction Op;

  /// A string holding the source code to evaluate all the basis functions.
  std::string ShaderOp;

  /// If the basis has a fixed size (independent of fixed parameters), this
  /// holds that size. A zero or negative value indicates the size is dependent
  /// on the fixed parameters passed to the \a OperatorFunction.
  int StaticFunctionCount{ 0 };

protected:
  vtkDGOperatorEntry(const vtkDGOperatorEntry&) = delete;
  void operator = (const vtkDGOperatorEntry&) = delete;
};

VTK_ABI_NAMESPACE_END
#endif // vtkDGOperatorEntry_h
