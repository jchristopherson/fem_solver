@PACKAGE_INIT@

include(CMakeFindDependencyMacro)

if(NOT TARGET OpenMP::OpenMP_Fortran)
  find_dependency(OpenMP COMPONENTS Fortran)
endif()

if(NOT TARGET linalg::linalg)
  find_dependency(linalg 4.0.3 CONFIG)
endif()

if(NOT TARGET autodiff::autodiff)
  find_dependency(autodiff 1.1 CONFIG)
endif()

if (NOT TARGET diffeq::diffeq)
  find_dependency(diffeq 3.4.1 CONFIG)
endif()

if(NOT TARGET "@PROJECT_NAME@::@PROJECT_NAME@")
  include("${CMAKE_CURRENT_LIST_DIR}/@PROJECT_NAME@-targets.cmake")
endif()