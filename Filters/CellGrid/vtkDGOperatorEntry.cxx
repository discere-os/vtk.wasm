// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkDGOperatorEntry.h"

#include "vtkObjectFactory.h"

#include <sstream>

VTK_ABI_NAMESPACE_BEGIN

vtkStandardNewMacro(vtkDGOperatorEntry);

vtkSmartPointer<vtkDGOperatorEntry> vtkDGOperatorEntry::Create(
  int numFunc, int opSize, OperatorFunction op, const std::string& shader)
{
  auto result = vtkSmartPointer<vtkDGOperatorEntry>::New();
  result->StaticFunctionCount = numFunc;
  result->Op = op;
  result->OperatorSize = opSize;
  result->ShaderOp = shader;
  return result;
}

void vtkDGOperatorEntry::PrintSelf(ostream& os, vtkIndent indent)
{
  this->Superclass::PrintSelf(os, indent);
  os << indent << "StaticFunctionCount: " << this->StaticFunctionCount << "\n";
  os << indent << "OperatorSize: " << this->OperatorSize << "\n";
  os << indent << "Op: " << this->Op.target<OperatorFunction>() << "\n";
  os << indent << "ShaderOp: \"" << this->ShaderOp << "\"\n";
}

std::string vtkDGOperatorEntry::GetShaderString(
  const std::string& functionName, const std::string& parameterName) const
{
  std::ostringstream wrapper;
  int parameterSize = this->NumberOfFunctions() * this->OperatorSize;
  wrapper << "void " << functionName << "(in vec3 param, "
          << "out float " << parameterName << "[" << parameterSize << "])\n"
          << "{\n"
          << "  RealT eps = 1.19209e-07;\n"
          << "  RealT rr = param.x;\n"
          << "  RealT ss = param.y;\n"
          << "  RealT tt = param.z;\n"
          << this->ShaderOp << "\n"
          << "}\n";
  return wrapper.str();
}

VTK_ABI_NAMESPACE_END
