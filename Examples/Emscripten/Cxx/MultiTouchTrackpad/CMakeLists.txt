cmake_minimum_required(VERSION 3.13)
project(MultiTouchTrackpad)

# -----------------------------------------------------------------------------
# EMSCRIPTEN only
# -----------------------------------------------------------------------------

if (NOT EMSCRIPTEN)
  message("Skipping example: This needs to run inside an Emscripten build environment")
  return ()
endif ()

# -----------------------------------------------------------------------------
# Handle VTK dependency
# -----------------------------------------------------------------------------

find_package(VTK
  COMPONENTS
    FiltersSources      # VTK pipeline
    InteractionStyle    # Mouse handling
    RenderingOpenGL2    # For Rendering
    RenderingUI         # For SDL2 Window
)

if (NOT VTK_FOUND)
  message("Skipping example: ${VTK_NOT_FOUND_MESSAGE}")
  return ()
endif ()

# -----------------------------------------------------------------------------
# Compile example code
# -----------------------------------------------------------------------------

add_executable(MultiTouchTrackpad MultiTouchTrackpad.cxx)
target_link_libraries(MultiTouchTrackpad PRIVATE ${VTK_LIBRARIES})

# -----------------------------------------------------------------------------
# Optimizations
# -----------------------------------------------------------------------------

set(emscripten_optimizations)
set(emscripten_debug_options)

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "Setting build type to 'Debug' as none was specified.")
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Choose the type of build." FORCE)
  # Set the possible values of build type for cmake-gui
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release"
    "MinSizeRel" "RelWithDebInfo")
endif()

if (CMAKE_BUILD_TYPE STREQUAL "Release")
  set(multitouchtrackpad_wasm_optimize "BEST")
  set(multitouchtrackpad_wasm_debuginfo "NONE")
elseif (CMAKE_BUILD_TYPE STREQUAL "MinSizeRel")
  set(multitouchtrackpad_wasm_optimize "SMALLEST_WITH_CLOSURE")
  set(multitouchtrackpad_wasm_debuginfo "NONE")
elseif (CMAKE_BUILD_TYPE STREQUAL "RelWithDebInfo")
  set(multitouchtrackpad_wasm_optimize "MORE")
  set(multitouchtrackpad_wasm_debuginfo "PROFILE")
elseif (CMAKE_BUILD_TYPE STREQUAL "Debug")
  set(multitouchtrackpad_wasm_optimize "NO_OPTIMIZATION")
  set(multitouchtrackpad_wasm_debuginfo "DEBUG_NATIVE")
endif ()
set(multitouchtrackpad_wasm_optimize_NO_OPTIMIZATION "-O0")
set(multitouchtrackpad_wasm_optimize_LITTLE "-O1")
set(multitouchtrackpad_wasm_optimize_MORE "-O2")
set(multitouchtrackpad_wasm_optimize_BEST "-O3")
set(multitouchtrackpad_wasm_optimize_SMALLEST "-Os")
set(multitouchtrackpad_wasm_optimize_SMALLEST_WITH_CLOSURE "-Oz")
set(multitouchtrackpad_wasm_optimize_SMALLEST_WITH_CLOSURE_link "--closure=1")

if (DEFINED "multitouchtrackpad_wasm_optimize_${multitouchtrackpad_wasm_optimize}")
  list(APPEND emscripten_optimizations
    ${multitouchtrackpad_wasm_optimize_${multitouchtrackpad_wasm_optimize}})
  list(APPEND emscripten_link_options
    ${multitouchtrackpad_wasm_optimize_${multitouchtrackpad_wasm_optimize}_link})
else ()
  message (FATAL_ERROR "Unrecognized value for multitouchtrackpad_wasm_optimize=${multitouchtrackpad_wasm_optimize}")
endif ()

set(multitouchtrackpad_wasm_debuginfo_NONE "-g0")
set(multitouchtrackpad_wasm_debuginfo_READABLE_JS "-g1")
set(multitouchtrackpad_wasm_debuginfo_PROFILE "-g2")
set(multitouchtrackpad_wasm_debuginfo_DEBUG_NATIVE "-g3")
set(multitouchtrackpad_wasm_debuginfo_DEBUG_NATIVE_link "-sASSERTIONS=1")
if (DEFINED "multitouchtrackpad_wasm_debuginfo_${multitouchtrackpad_wasm_debuginfo}")
  list(APPEND emscripten_debug_options
    ${multitouchtrackpad_wasm_debuginfo_${multitouchtrackpad_wasm_debuginfo}})
  list(APPEND emscripten_link_options
    ${multitouchtrackpad_wasm_debuginfo_${multitouchtrackpad_wasm_debuginfo}_link})
else ()
  message (FATAL_ERROR "Unrecognized value for multitouchtrackpad_wasm_debuginfo=${multitouchtrackpad_wasm_debuginfo}")
endif ()

target_compile_options(MultiTouchTrackpad
  PRIVATE
    ${emscripten_compile_options}
    ${emscripten_optimizations}
    ${emscripten_debug_options})
target_link_options(MultiTouchTrackpad
  PRIVATE
    ${emscripten_link_options}
    ${emscripten_optimizations}
    ${emscripten_debug_options})

# -----------------------------------------------------------------------------
# VTK modules initialization
# -----------------------------------------------------------------------------

vtk_module_autoinit(
  TARGETS  MultiTouchTrackpad
  MODULES  ${VTK_LIBRARIES}
)

# -----------------------------------------------------------------------------
# Copy HTML to build directory
# -----------------------------------------------------------------------------

add_custom_command(
  TARGET MultiTouchTrackpad
  POST_BUILD
  COMMAND
    ${CMAKE_COMMAND} -E copy_if_different
      "${CMAKE_CURRENT_SOURCE_DIR}/index.html"
      $<TARGET_FILE_DIR:MultiTouchTrackpad>
)
