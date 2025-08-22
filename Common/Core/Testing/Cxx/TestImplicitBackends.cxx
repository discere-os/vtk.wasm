// SPDX-FileCopyrightText: Copyright (c) Ken Martin, Will Schroeder, Bill Lorensen
// SPDX-License-Identifier: BSD-3-Clause

#include "vtkAffineImplicitBackend.h"
#include "vtkComponentImplicitBackend.h"
#include "vtkImplicitArray.h"
#include "vtkNew.h"
#include "vtkNormImplicitBackend.h"

#include "vtkCharArray.h"
#include "vtkDoubleArray.h"
#include "vtkFloatArray.h"
#include "vtkIntArray.h"
#include "vtkStringArray.h"
#include "vtkTypeUInt64Array.h"
#include "vtkVariantArray.h"

#include <array>

#if defined(_WIN32) || defined(_WIN64)
#include <windows.h>
#endif

namespace
{

template <vtkArrayComponents NormType, typename ValueType>
bool TestNormValueType(vtkDataArray* baseArray, const std::array<ValueType, 4>& expected)
{
  vtkNew<vtkImplicitArray<vtkNormImplicitBackend<ValueType, NormType>>> normArray;
  normArray->SetBackend(std::make_shared<vtkNormImplicitBackend<ValueType, NormType>>(baseArray));
  normArray->SetName((std::string(baseArray->GetName()) + "_" + vtk::to_string(NormType)).c_str());

  std::cout << "  Testing " << vtk::to_string(NormType) << "\n";
  std::cout << "    Array name \"" << normArray->GetName() << "\"\n";
  bool ok = true;
  for (vtkIdType ii = 0; ii < 4; ++ii)
  {
    std::cout << "    tuple " << ii << " norm " << normArray->GetTuple1(ii) << "\n";
    if (normArray->GetTuple1(ii) != expected[ii])
    {
      ok = false;
      std::cerr << "  ERROR: Expected " << expected[ii] << " got " << normArray->GetTuple1(ii)
                << "\n";
    }
  }

  return ok;
}

template <typename ValueType>
bool TestComponentArray(vtkDataArray* baseArray, int component)
{
  vtkNew<vtkImplicitArray<vtkComponentImplicitBackend<ValueType>>> compArray;
  compArray->SetBackend(
    std::make_shared<vtkComponentImplicitBackend<ValueType>>(baseArray, component));
  compArray->SetName((std::string(baseArray->GetName()) + "_" + std::to_string(component)).c_str());

  std::cout << "  Testing component " << component << "\n";
  std::cout << "    Array name \"" << compArray->GetName() << "\"\n";
  bool ok = true;
  bool componentIsValid = (component >= 0 && component < baseArray->GetNumberOfComponents());
  for (vtkIdType ii = 0; ii < 4; ++ii)
  {
    std::cout << "    tuple " << ii << " value " << compArray->GetTuple1(ii) << "\n";
    if (componentIsValid && compArray->GetTuple1(ii) != baseArray->GetComponent(ii, component))
    {
      ok = false;
      std::cerr << "  ERROR: Expected " << baseArray->GetComponent(ii, component) << " got "
                << compArray->GetTuple1(ii) << "\n";
    }
    else if (!componentIsValid && compArray->GetTuple1(ii) != baseArray->GetComponent(ii, 0))
    {
      ok = false;
      std::cerr << "  ERROR: Expected " << baseArray->GetComponent(ii, 0) << " got "
                << compArray->GetTuple1(ii) << "\n";
    }
  }

  return ok;
}

template <typename VArrayType, typename ValueType>
bool TestValueType(const std::array<ValueType, 4>& l1Norms, const std::array<ValueType, 4>& l2Norms,
  const std::array<ValueType, 4>& lInfNorms)
{
  constexpr bool Signed = std::is_signed<ValueType>::value;
  // First, create a base array whose norms we'll compute.
  vtkNew<VArrayType> baseArray;
  // clang-format off
  std::array<std::array<ValueType, 2>, 4> data{{
    {                 3 ,                 4 },
    {                 5 , Signed ? -12 : 12 },
    { Signed ? -10 : 10 , Signed ? -10 : 10 },
    {                 0 ,                 1 }
  }};
  // clang-format on
  baseArray->SetName("test_data");
  baseArray->SetNumberOfComponents(2);
  baseArray->SetNumberOfTuples(static_cast<vtkIdType>(data.size()));
  vtkIdType ii = 0;
  for (const auto& tuple : data)
  {
    baseArray->SetTypedTuple(ii++, tuple.data());
  }
  std::cout << "Testing with " << baseArray->GetClassName() << "\n";

  bool ok = true;
  // Test valid component numbers map to the proper entry of each tuple.
  ok &= TestComponentArray<ValueType>(baseArray, 0);
  ok &= TestComponentArray<ValueType>(baseArray, 1);
  // Test that invalid component numbers get mapped to the 0-th component.
  // This will print a warning (not an error) and the test should succeed
  // because it checks against component 0 if the passed value is invalid.
  ok &= TestComponentArray<ValueType>(baseArray, 2);

  // Test each type of norm (L₁, L₂, L∞) on the array:
  ok &= TestNormValueType<vtkArrayComponents::L1Norm>(baseArray, l1Norms);
  ok &= TestNormValueType<vtkArrayComponents::L2Norm>(baseArray, l2Norms);
  ok &= TestNormValueType<vtkArrayComponents::LInfNorm>(baseArray, lInfNorms);

  // Test that vtk::ComponentOrNormAsArray() can accept an implicit array and
  // not just "traditional" vtkGenericDataArray<vtkAOSDataArrayTemplate<Type>,Type>
  // arrays.
  vtkNew<vtkImplicitArray<vtkAffineImplicitBackend<ValueType>>> affine;
  affine->SetBackend(std::make_shared<vtkAffineImplicitBackend<ValueType>>(1, 1));
  affine->SetNumberOfComponents(3);
  affine->SetNumberOfTuples(4);
  affine->SetName("affine");
  affine->SetComponentName(2, "z");
  std::cout << "  Testing vtk::ComponentOrNormAsArray on affine backend\n";
  auto affineNorm = vtk::ComponentOrNormAsDataArray(affine, vtkArrayComponents::L2Norm);
  auto affineZ = vtk::ComponentOrNormAsDataArray(affine, 2);
  if (affineNorm && affineZ)
  {
    std::cout << "    Arrays: \"" << affineZ->GetName() << "\""
              << " \"" << affineNorm->GetName() << "\"\n";
    if (std::string(affineZ->GetName()) != "affine_z" ||
      std::string(affineNorm->GetName()) != "affine_L2Norm")
    {
      ok = false;
      std::cerr << "      ERROR: Unexpected array names.\n";
    }
    std::array<double, 3> tuple;
    double norm;
    double zz;
    for (ii = 0; ii < 4; ++ii)
    {
      affineNorm->GetTuple(ii, &norm);
      affineZ->GetTuple(ii, &zz);
      affine->GetTuple(ii, tuple.data());
      double expectedNorm =
        std::sqrt(tuple[0] * tuple[0] + tuple[1] * tuple[1] + tuple[2] * tuple[2]);
      std::cout << "    tuple " << ii << " (" << tuple[0] << "," << tuple[1] << "," << tuple[2]
                << ")"
                << " norm " << norm << " z " << zz << "\n";
      // NB: The loose tolerance here (1e-6) allows float- (rather than double-) precision
      //     computation by the array. This happens when the input is a vtkFloatArray.
      if (std::abs(norm - expectedNorm) > 1e-6)
      {
        ok = false;
        std::cerr << "      ERROR! Norm differs by " << (expectedNorm - norm)
                  << " from expected.\n";
      }
      if (std::abs(tuple[2] - zz) > 1e-14)
      {
        ok = false;
        std::cerr << "      ERROR! Z differs by " << (tuple[2] - zz) << " from expected.\n";
      }
    }
  }
  else
  {
    std::cerr << "  ERROR! Null norm or component array returned!\n";
    ok = false;
  }
  return ok;
}

bool TestNonDataArrayComponentExtraction()
{
  bool ok = true;
  std::string arrayName;

  std::cout << "  Testing vtk::ComponentOrNormAsArray on variant array:\n";
  vtkNew<vtkVariantArray> variantData;
  variantData->SetName("variant3");
  variantData->SetNumberOfComponents(3);
  variantData->SetNumberOfTuples(3);
  // Set a component name, but specifically not the component we extract
  // so we can test the "empty component name" path:
  variantData->SetComponentName(0, "x");
  std::array<vtkVariant, 9> vv{ vtkVariant(0.), vtkVariant(1.), vtkVariant(2.), vtkVariant(true),
    vtkVariant(1ULL << 42), vtkVariant(), vtkVariant("foo"), vtkVariant("bar"), vtkVariant("baz") };
  for (int ii = 0; ii < 9; ++ii)
  {
    variantData->SetValue(ii, vv[ii]);
  }
  auto abstractVariantY = vtk::ComponentOrNormAsArray(variantData, 1);
  auto variantY = vtkVariantArray::SafeDownCast(abstractVariantY);
  if (variantY)
  {
    arrayName = variantY->GetName();
    std::cout << "    Array name \"" << arrayName << "\"\n";
    if (arrayName != std::string(variantData->GetName()) + std::string("_1"))
    {
      ok = false;
      std::cerr << "    ERROR: Array name \"" << arrayName << "\" is not \"variant3_1\".\n";
    }
    for (int ii = 0; ii < 3; ++ii)
    {
      auto vyi = variantY->GetValue(ii);
      auto vdi = variantData->GetValue(3 * ii + 1);
      std::cout << "    " << ii << ": " << vyi.ToString() << " (" << vyi.GetTypeAsString() << ")"
                << " " << vdi.ToString() << " (" << vdi.GetTypeAsString() << ")\n";
      if (vyi != vdi)
      {
        std::cerr << "      ERROR: Mismatch\n";
        ok = false;
      }
    }
  }
  else
  {
    std::cerr << "    ERROR: Result was null or not a variant array\n";
    ok = false;
  }

  std::cout << "  Testing vtk::ComponentOrNormAsArray on string array:\n";
  vtkNew<vtkStringArray> stringData;
  stringData->SetName("string2");
  stringData->SetNumberOfComponents(2);
  stringData->SetNumberOfTuples(3);
  stringData->SetComponentName(1, "y");
  std::array<std::string, 6> ss{
    "0.",
    "1.",
    "true",
    "1<<42",
    "foo",
    "bar",
  };
  for (int ii = 0; ii < 6; ++ii)
  {
    stringData->SetValue(ii, ss[ii]);
  }
  auto abstractStringY = vtk::ComponentOrNormAsArray(stringData, 1);
  auto stringY = vtkStringArray::SafeDownCast(abstractStringY);
  if (stringY)
  {
    arrayName = stringY->GetName();
    std::cout << "    Array name \"" << arrayName << "\"\n";
    if (arrayName != std::string(stringData->GetName()) + std::string("_y"))
    {
      ok = false;
      std::cerr << "    ERROR: Array name \"" << arrayName << "\" is not \"string2_y\".\n";
    }
    for (int ii = 0; ii < 3; ++ii)
    {
      auto syi = stringY->GetValue(ii);
      auto sdi = stringData->GetValue(2 * ii + 1);
      std::cout << "    " << ii << ": \"" << syi << "\" \"" << sdi << "\"\n";
      if (syi != sdi)
      {
        std::cerr << "      ERROR: Mismatch\n";
        ok = false;
      }
    }
  }
  else
  {
    std::cerr << "    ERROR: Result was null or not a string array\n";
    ok = false;
  }
  return ok;
}

} // anonymous namespace

int TestImplicitBackends(int vtkNotUsed(argc), char* vtkNotUsed(argv)[])
{
#if defined(_WIN32) || defined(_WIN64)
  SetConsoleOutputCP(CP_UTF8); // Treat strings printed to std::cout as UTF-8.
#endif

  std::array<double, 4> dbl_l2Norms{ 5, 13, 14.142135623730951, 1 };
  std::array<double, 4> dbl_l1Norms{ 7, 17, 20, 1 };
  std::array<double, 4> dbl_lInfNorms{ 4, 12, 10, 1 };
  bool ok = TestValueType<vtkDoubleArray>(dbl_l1Norms, dbl_l2Norms, dbl_lInfNorms);

  std::array<float, 4> flt_l2Norms{ 5, 13, 14.142135623730951, 1 };
  std::array<float, 4> flt_l1Norms{ 7, 17, 20, 1 };
  std::array<float, 4> flt_lInfNorms{ 4, 12, 10, 1 };
  ok &= TestValueType<vtkFloatArray>(flt_l1Norms, flt_l2Norms, flt_lInfNorms);

  std::array<vtkTypeUInt64, 4> ull_l2Norms{ 5, 13, 14, 1 };
  std::array<vtkTypeUInt64, 4> ull_l1Norms{ 7, 17, 20, 1 };
  std::array<vtkTypeUInt64, 4> ull_lInfNorms{ 4, 12, 10, 1 };
  ok &= TestValueType<vtkTypeUInt64Array>(ull_l1Norms, ull_l2Norms, ull_lInfNorms);

  std::array<char, 4> sc_l2Norms{ 5, 13, 14, 1 };
  std::array<char, 4> sc_l1Norms{ 7, 17, 20, 1 };
  std::array<char, 4> sc_lInfNorms{ 4, 12, 10, 1 };
  ok &= TestValueType<vtkCharArray>(sc_l1Norms, sc_l2Norms, sc_lInfNorms);

  ok &= TestNonDataArrayComponentExtraction();

  return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
