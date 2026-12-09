cmake_minimum_required(VERSION 3.18)

project(sfs VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(SFS_ENABLE_HYPRE "Enable HYPRE BoomerAMG+PCG backend when available" ON)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(OpenMP REQUIRED)

set(SFS_HAS_HYPRE 0)
if(SFS_ENABLE_HYPRE)
  find_package(MPI QUIET)
  find_library(HYPRE_LIBRARY NAMES HYPRE)
  if(MPI_CXX_FOUND AND HYPRE_LIBRARY)
    add_library(sfs_hypre UNKNOWN IMPORTED GLOBAL)
    set_target_properties(sfs_hypre PROPERTIES IMPORTED_LOCATION "${HYPRE_LIBRARY}")
    set(SFS_HAS_HYPRE 1)
    message(STATUS "SFS: Enabled HYPRE BoomerAMG+PCG backend (${HYPRE_LIBRARY})")
  endif()
endif()

add_library(sfs STATIC
  src/sfs/core/Status.cpp
  src/sfs/core/Scene.cpp
  src/sfs/core/SceneBuilder.cpp
  src/sfs/internal/FlatBvh3D.cpp
  src/sfs/internal/OctreeCand3D.cpp
  src/sfs/fdm/TensorGrid.cpp
  src/sfs/fdm/LinearSolver3D.cpp
  src/sfs/fdm/FDM2DSolver.cpp
  src/sfs/fdm/FDM3DSolver.cpp
  src/sfs/frw/SpatialIndex.cpp
  src/sfs/frw/GreenTable.cpp
  src/sfs/frw/LayeredGreenTable.cpp
  src/sfs/frw/GaussianSurface.cpp
  src/sfs/frw/CompiledScene3D.cpp
  src/sfs/frw/FRW2DSolver.cpp
  src/sfs/frw/FRW3DSolver.cpp
)
add_library(sfs::sfs ALIAS sfs)

target_include_directories(sfs
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sfs
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sfs/frw
)

target_compile_definitions(sfs PUBLIC SFS_HAS_HYPRE=${SFS_HAS_HYPRE})

target_link_libraries(sfs PUBLIC
  Eigen3::Eigen
  OpenMP::OpenMP_CXX
)

if(SFS_HAS_HYPRE)
  target_link_libraries(sfs PUBLIC sfs_hypre MPI::MPI_CXX)
endif()
