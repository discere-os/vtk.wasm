if (NOT CMAKE_SYSTEM_NAME STREQUAL "Emscripten")
  message(FATAL_ERROR
    "The VTK::WebAssembly module requires Emscripten compiler.")
endif ()

get_property(_vtk_webassembly_public_deps GLOBAL
  PROPERTY "_vtk_module_VTK::WebAssembly_depends")
get_property(_vtk_webassembly_optional_deps GLOBAL
  PROPERTY "_vtk_module_VTK::WebAssembly_optional_depends")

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
  if (NOT "${_vtk_serdes_module}" IN_LIST _vtk_webassembly_optional_deps
      AND NOT "${_vtk_serdes_module}" IN_LIST _vtk_webassembly_public_deps
      AND NOT "${_vtk_serdes_module}" STREQUAL "VTK::RenderingWebGPU")
    message(FATAL_ERROR
      "${_vtk_serdes_module} has `INCLUDE_MARSHAL` but it is not a dependency of VTK::WebAssembly")
  endif ()
endforeach ()

vtk_module_add_serdes_wasm_package(
  MODULE VTK::WebAssembly
  OUTPUT_NAME vtkWebAssembly
  EXTRA_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/vtkWasmSceneManager.h
    ${CMAKE_CURRENT_SOURCE_DIR}/vtkWasmSceneManager.cxx
)
