cmake_minimum_required(VERSION 3.18)

project(sfs VERSION 0.2.0 LANGUAGES C CXX)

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
  find_library(HYPRE_LIBRARY
    NAMES HYPRE
    HINTS "${CMAKE_CURRENT_SOURCE_DIR}/third_party/lib"
  )
  if(MPI_CXX_FOUND AND HYPRE_LIBRARY)
    if(NOT TARGET sfs_hypre)
      add_library(sfs_hypre UNKNOWN IMPORTED GLOBAL)
      set_target_properties(sfs_hypre PROPERTIES IMPORTED_LOCATION "${HYPRE_LIBRARY}")
    endif()
    set(SFS_HAS_HYPRE 1)
    message(STATUS "SFS: Enabled HYPRE BoomerAMG+PCG backend (${HYPRE_LIBRARY})")
  endif()
endif()

add_library(sfs STATIC
  src/sfs/core/Status.cpp
  src/sfs/core/Config.cpp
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

# 开启位置无关代码 (-fPIC)，确保可安全链接进 ecc-tools 动态库与 Python 扩展模块
set_target_properties(sfs PROPERTIES
  POSITION_INDEPENDENT_CODE ON
)

target_include_directories(sfs
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sfs
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sfs/frw
)

# 将 HYPRE 与 MPI 严格限制在 PRIVATE 依赖范围，不污染宿主工程编译宏与头文件接口
target_compile_definitions(sfs PRIVATE SFS_HAS_HYPRE=${SFS_HAS_HYPRE})

target_link_libraries(sfs
  PUBLIC
    Eigen3::Eigen
    OpenMP::OpenMP_CXX
)

if(SFS_HAS_HYPRE)
  target_link_libraries(sfs PRIVATE sfs_hypre MPI::MPI_CXX)
endif()

# 当作为顶层独立仓库构建时，默认启用 CTest 回归套件与本地校验应用；作为子目录嵌入宿主工具时默认不编译
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
  option(SFS_BUILD_TESTS "Build SFS verification tests and benchmarks" ON)
  option(SFS_BUILD_APPS "Build SFS standalone apps (internal_checker, captab_builder)" ON)

  if(SFS_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
  endif()

  if(SFS_BUILD_APPS)
    add_subdirectory(apps/internal-chcker)
    add_subdirectory(apps/captab_builder)
  endif()
endif()
