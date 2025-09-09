if (NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
  message(FATAL_ERROR
    "The VTK::WebAssemblyAsync module requires Emscripten compiler.")
endif ()

get_property(_vtk_webassemblyasync_public_deps GLOBAL
  PROPERTY "_vtk_module_VTK::WebAssemblyAsync_depends")
get_property(_vtk_webassemblyasync_optional_deps GLOBAL
  PROPERTY "_vtk_module_VTK::WebAssemblyAsync_optional_depends")

foreach (_vtk_serdes_module IN LISTS vtk_modules) # Comes from top-level CMakeLists.txt
  if (NOT TARGET "${_vtk_serdes_module}")
    continue ()
  endif ()
  _vtk_module_get_module_property("${_vtk_serdes_module}"
    PROPERTY  "include_marshal"
    VARIABLE  _vtk_serdes_module_include_marshal)
  if (NOT _vtk_serdes_module_include_marshal)
    continue ()
  endif ()
  if (NOT "${_vtk_serdes_module}" IN_LIST _vtk_webassemblyasync_optional_deps
      AND NOT "${_vtk_serdes_module}" IN_LIST _vtk_webassemblyasync_public_deps)
    message(FATAL_ERROR
      "${_vtk_serdes_module} has `INCLUDE_MARSHAL` but it is not a dependency of VTK::WebAssemblyAsync")
  endif ()
endforeach ()

vtk_module_add_serdes_wasm_package(
  ASYNC
  MODULE VTK::WebAssemblyAsync
  OUTPUT_NAME vtkWebAssemblyAsync
)
