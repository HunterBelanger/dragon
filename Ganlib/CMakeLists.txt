cmake_minimum_required(VERSION 3.26)
project(Ganlib LANGUAGES Fortran C)

set(GANLIB_MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)

add_library(Ganlib SHARED)
set_target_properties(Ganlib PROPERTIES Fortran_MODULE_DIRECTORY
                                        ${GANLIB_MODULE_DIR})
target_include_directories(Ganlib
                           PUBLIC $<BUILD_INTERFACE:${GANLIB_MODULE_DIR}>)
target_include_directories(
  Ganlib PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>)

if(DRAGON_USE_OMP)
  target_link_libraries(Ganlib PUBLIC OpenMP::OpenMP_Fortran)
endif()
if(DRAGON_USE_HDF5)
  target_compile_definitions(Ganlib PUBLIC HDF5_LIB)
  target_link_libraries(Ganlib PUBLIC hdf5::hdf5_fortran)
endif()
if(DRAGON_USE_MPI)
  target_link_libraries(Ganlib PUBLIC MPI::MPI_Fortran)
endif()

add_executable(ganlib src/GANMAIN.f90)
target_link_libraries(ganlib PUBLIC Ganlib)

install(TARGETS Ganlib ganlib EXPORT Dragon)

add_subdirectory(src)
