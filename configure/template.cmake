@PACKAGE_INIT@

include(CMakeFindDependencyMacro)

if(NOT TARGET OpenMP::OpenMP_Fortran)
  find_dependency(OpenMP COMPONENTS Fortran)
endif()

if(NOT TARGET linalg::linalg)
  find_dependency(linalg CONFIG)
endif()

if(NOT TARGET autodiff::autodiff)
  find_dependency(autodiff CONFIG)
endif()

if (NOT TARGET diffeq::diffeq)
  find_dependency(diffeq CONFIG)
endif()

if(NOT TARGET "@PROJECT_NAME@::@PROJECT_NAME@")
  include("${CMAKE_CURRENT_LIST_DIR}/@PROJECT_NAME@-targets.cmake")
endif()