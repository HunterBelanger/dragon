cmake_minimum_required(VERSION 3.26)
project(Trivac LANGUAGES Fortran C)

set(TRIVAC_MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)

add_library(Trivac SHARED)
set_target_properties(Trivac PROPERTIES Fortran_MODULE_DIRECTORY
                                        ${TRIVAC_MODULE_DIR})
target_include_directories(Trivac
                           PUBLIC $<BUILD_INTERFACE:${TRIVAC_MODULE_DIR}>)
target_link_libraries(Trivac PUBLIC Ganlib)

if(DRAGON_USE_OMP)
  target_link_libraries(Trivac PUBLIC OpenMP::OpenMP_Fortran)
endif()
if(DRAGON_USE_HDF5)
  target_compile_definitions(Trivac PUBLIC HDF5_LIB)
  target_link_libraries(Trivac PUBLIC hdf5::hdf5_fortran)
endif()

add_executable(trivac src/TRIVAC.f90)
target_link_libraries(trivac PUBLIC Trivac Utilib)

install(TARGETS Trivac trivac EXPORT Dragon)

add_subdirectory(src)
