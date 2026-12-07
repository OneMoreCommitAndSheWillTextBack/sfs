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
option(SFS_BUILD_APPS "Build local applications under apps/ if present" ON)
option(SFS_BUILD_TESTS "Build local test suite under tests/ if present" ON)

find_package(Eigen3 3.3 REQUIRED NO_MODULE)
find_package(OpenMP REQUIRED)

# 为本地 clangd 单独暴露 omp.h，避免与 GCC 私有 intrinsic 头文件冲突
execute_process(
  COMMAND ${CMAKE_CXX_COMPILER} -print-file-name=include/omp.h
  OUTPUT_VARIABLE SFS_GCC_OMP_HEADER
  OUTPUT_STRIP_TRAILING_WHITESPACE
)
if(EXISTS "${SFS_GCC_OMP_HEADER}")
  file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/clangd_include)
  file(CREATE_LINK "${SFS_GCC_OMP_HEADER}" "${CMAKE_CURRENT_BINARY_DIR}/clangd_include/omp.h" SYMBOLIC)
endif()

# 可选检测本地 HYPRE 静态库 + MPI（远程纯净克隆无 third_party 时自动回退至 Eigen ICCG）
set(SFS_HAS_HYPRE 0)
set(SFS_LOCAL_HYPRE "${CMAKE_CURRENT_SOURCE_DIR}/third_party/lib/libHYPRE.a")
if(SFS_ENABLE_HYPRE AND EXISTS "${SFS_LOCAL_HYPRE}")
  find_package(MPI QUIET)
  if(MPI_CXX_FOUND)
    add_library(sfs_hypre_prebuilt STATIC IMPORTED GLOBAL)
    set_target_properties(sfs_hypre_prebuilt PROPERTIES IMPORTED_LOCATION "${SFS_LOCAL_HYPRE}")
    set(SFS_HAS_HYPRE 1)
    message(STATUS "SFS: Enabled HYPRE BoomerAMG+PCG backend (${SFS_LOCAL_HYPRE})")
  endif()
endif()

# ============================================================================
# 核心静电场与随机游走场求解库: libsfs
# ============================================================================
add_library(sfs STATIC
  src/sfs/core/Scene.cpp
  src/sfs/fdm/TensorGrid.cpp
  src/sfs/fdm/LinearSolver3D.cpp
  src/sfs/fdm/FDM2DSolver.cpp
  src/sfs/fdm/FDM3DSolver.cpp
)
add_library(sfs::sfs ALIAS sfs)

target_include_directories(sfs
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/sfs
)

target_compile_definitions(sfs PUBLIC SFS_HAS_HYPRE=${SFS_HAS_HYPRE})

target_link_libraries(sfs PUBLIC
  Eigen3::Eigen
  OpenMP::OpenMP_CXX
)

if(SFS_HAS_HYPRE)
  target_link_libraries(sfs PUBLIC sfs_hypre_prebuilt MPI::MPI_CXX)
endif()

# ============================================================================
# 本地可选对拍基准库检测 & 本地 apps / tests 加载（均在 .gitignore 中，不入 Git 库）
# ============================================================================
set(SFS_HAS_REF_LIBFDM 0)
set(SFS_LOCAL_REF_FDM "${CMAKE_CURRENT_SOURCE_DIR}/third_party/lib/libfdm.a")
set(SFS_LOCAL_REF_HDR "${CMAKE_CURRENT_SOURCE_DIR}/apps/captab_builder/fdm")

if(SFS_HAS_HYPRE AND EXISTS "${SFS_LOCAL_REF_FDM}" AND EXISTS "${SFS_LOCAL_REF_HDR}/FDM2D.hpp")
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_INCLUDES "${SFS_LOCAL_REF_HDR}")
  set(CMAKE_REQUIRED_LIBRARIES
    "${SFS_LOCAL_REF_FDM}"
    "${SFS_LOCAL_HYPRE}"
    Eigen3::Eigen
    MPI::MPI_CXX
    OpenMP::OpenMP_CXX
  )
  check_cxx_source_compiles("
    #include \"FDM2D.hpp\"
    int main() { fdm::FDM2D s; return 0; }
  " SFS_CAN_LINK_REF_LIBFDM)
  unset(CMAKE_REQUIRED_INCLUDES)
  unset(CMAKE_REQUIRED_LIBRARIES)

  if(SFS_CAN_LINK_REF_LIBFDM)
    add_library(sfs_ref_fdm_prebuilt STATIC IMPORTED GLOBAL)
    set_target_properties(sfs_ref_fdm_prebuilt PROPERTIES IMPORTED_LOCATION "${SFS_LOCAL_REF_FDM}")
    target_link_libraries(sfs_ref_fdm_prebuilt INTERFACE sfs_hypre_prebuilt)
    set(SFS_HAS_REF_LIBFDM 1)
    message(STATUS "SFS: Local reference libfdm.a detected and link-compatible")
  endif()
endif()

if(SFS_BUILD_APPS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/apps/captab_builder/CMakeLists.txt")
  add_subdirectory(apps/captab_builder)
endif()

if(SFS_BUILD_TESTS AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/tests/CMakeLists.txt")
  add_subdirectory(tests)
endif()
