#include "vtkAvmeshReader.h"
#include "vtkMultiBlockDataSet.h"
#include "vtkUnstructuredGrid.h"
#include <vtkNew.h>
#include <vtkTestUtilities.h>

#define vtk_assert(x)                                                                              \
  do                                                                                               \
  {                                                                                                \
    if (!(x))                                                                                      \
    {                                                                                              \
      std::cerr << "On line " << __LINE__ << " ERROR: Condition FAILED!! : " << #x << std::endl;   \
      return EXIT_FAILURE;                                                                         \
    }                                                                                              \
  } while (false)

int TestAvmeshReader(int argc, char* argv[])
{
  char* fname = vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/vwing_hexle.avm");
  std::string vwing = fname ? fname : "";
  delete[] fname;

  std::cout << "Opening " << vwing << std::endl;
  vtkNew<vtkAvmeshReader> reader;
  reader->SetFileName(vwing.c_str());
  reader->Update();

  vtkMultiBlockDataSet* mb = reader->GetOutput();

  vtk_assert(mb->GetNumberOfBlocks() == 4);

  vtkUnstructuredGrid* flow = vtkUnstructuredGrid::SafeDownCast(mb->GetBlock(0));
  ;
  vtk_assert(flow->GetNumberOfPoints() == 16989);
  vtk_assert(flow->GetNumberOfCells() == 41146);

  vtkUnstructuredGrid* wing = vtkUnstructuredGrid::SafeDownCast(mb->GetBlock(1));
  vtk_assert(wing->GetNumberOfPoints() == 570);
  vtk_assert(wing->GetNumberOfCells() == 999);

  // TODO: check bounds and block names

  return EXIT_SUCCESS;
}
