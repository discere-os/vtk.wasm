# Enable SPDX generation
set(VTK_GENERATE_SPDX ON CACHE BOOL "")

# Add rpath entries for dependencies.
set(CMAKE_INSTALL_RPATH "/usr/local/lib64" CACHE STRING "")

set(VTK_MODULE_ENABLE_VTK_RenderingTk NO CACHE STRING "") # no tk until python 3.14 is available

include("${CMAKE_CURRENT_LIST_DIR}/configure_fedora_common.cmake")
