#include "vtkAvmeshReader.h"

#define vtk_assert(x)                                                                              \
  do                                                                                               \
  {                                                                                                \
    if (!(x))                                                                                      \
    {                                                                                              \
      cerr << "On line " << __LINE__ << " ERROR: Condition FAILED!! : " << #x << endl;             \
      return EXIT_FAILURE;                                                                         \
    }                                                                                              \
  } while (false)

int TestAvmeshReader(int argc, char* argv[])
{
  char* fname = vtkTestUtilities::ExpandDataFileName(argc, argv, "Data/vwing_hexle.avm");
  std::string vwing = fname ? fname : "";
  delete[] fname;

  cout << "Opening " << vwing << endl;
  vtkNew<vtkAvmeshReader> reader;
  reader->SetFileName(vwing.c_str());
  reader->Update();

  vtkMultiBlockDataSet* mb = reader->GetOutput();

  int nblock = mb->GetNumberOfBlocks();
  vtk_assert(nblock == 4);

  flow = mb->GetBlock(0);
  vtk_assert(flow->GetNumberOfPoints() == 16989);
  vtk_assert(flow->GetNumberOfCells() == 41146);
  // TODO bounds

  wing = mb->GetBlock(1);
  vtk_assert(wing->GetNumberOfPoints() == 570);
  vtk_assert(wing->GetNumberOfCells() == 999);
  // TODO bounds

  return EXIT_SUCCESS;
}
