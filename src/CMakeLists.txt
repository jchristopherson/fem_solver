# Locate the sources
add_subdirectory(application)
add_subdirectory(kernel)
add_subdirectory(physics)

set(dir ${CMAKE_CURRENT_SOURCE_DIR})
set(FEM_SOURCES
    ${dir}/fem_solver.f90
    ${FEM_APPLICATION_SOURCES}
    ${FEM_KERNEL_SOURCES}
    ${FEM_PHYSICS_SOURCES}
)

# Find OpenMP - Required
find_package(OpenMP REQUIRED COMPONENTS Fortran)

# Build
add_library(${PROJECT_NAME} ${FEM_SOURCES})
target_link_libraries(
    ${PROJECT_NAME}
    PUBLIC
    linalg::linalg
    autodiff::autodiff
    diffeq::diffeq
    OpenMP::OpenMP_Fortran
)
if (CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>)
    target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-fopenmp>)
elseif (CMAKE_Fortran_COMPILER_ID MATCHES "Intel|IntelLLVM")
    target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:-qopenmp>)
    target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:-qopenmp>)
    # Callbacks written by users also run on the default stack.
    target_compile_options(${PROJECT_NAME} INTERFACE $<$<COMPILE_LANG_AND_ID:Fortran,Intel,IntelLLVM>:-heap-arrays>)
elseif (MSVC)
    target_compile_options(${PROJECT_NAME} PUBLIC $<$<COMPILE_LANGUAGE:Fortran>:/openmp>)
    target_link_options(${PROJECT_NAME} PUBLIC $<$<LINK_LANGUAGE:Fortran>:/openmp>)
endif()
set_target_properties(
    ${PROJECT_NAME}
    PROPERTIES
    POSITION_INDEPENDENT_CODE ON
    WINDOWS_EXPORT_ALL_SYMBOLS ON
)

set(FEM_SOLVER_MOD_DIR ${CMAKE_CURRENT_BINARY_DIR}/mod_files/)
if (NOT EXISTS "${FEM_SOLVER_MOD_DIR}")
    file(MAKE_DIRECTORY "${FEM_SOLVER_MOD_DIR}")
endif()

set_target_properties(
    ${PROJECT_NAME} PROPERTIES
    Fortran_MODULE_DIRECTORY ${FEM_SOLVER_MOD_DIR}
)
target_include_directories(
    ${PROJECT_NAME} PUBLIC
    $<BUILD_INTERFACE:${FEM_SOLVER_MOD_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_MODULEDIR}>
)

install(
    TARGETS ${PROJECT_NAME}
    EXPORT ${PROJECT_NAME}-targets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
)
install(DIRECTORY ${FEM_SOLVER_MOD_DIR} DESTINATION ${CMAKE_INSTALL_MODULEDIR})
