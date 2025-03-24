#include "vtk_pegtl.h"

#include VTK_PEGTL(pegtl/version.hpp)

// clang-format off
#if TAO_PEGTL_VERSION_MAJOR < 3
#include VTK_PEGTL(pegtl/contrib/tracer.hpp)
#else
#include VTK_PEGTL(pegtl/contrib/trace.hpp)
#endif
// clang-format on

#include <cstdlib>
#include <iostream>

int TestIncludePEGTL(int /*argc*/, char* /*argv*/[])
{
  std::cout << "PEGTL version: " << TAO_PEGTL_VERSION << std::endl;
  return EXIT_SUCCESS;
}
