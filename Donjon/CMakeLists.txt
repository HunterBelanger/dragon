cmake_minimum_required(VERSION 3.26)
project(Donjon LANGUAGES Fortran C)

set(DONJON_MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)

add_library(Donjon SHARED)
set_target_properties(Donjon PROPERTIES Fortran_MODULE_DIRECTORY
                                        ${DONJON_MODULE_DIR})
target_include_directories(Donjon
                           PUBLIC $<BUILD_INTERFACE:${DONJON_MODULE_DIR}>)
target_link_libraries(Donjon PUBLIC Ganlib Utilib)

if(DRAGON_USE_OMP)
  target_link_libraries(Donjon PUBLIC OpenMP::OpenMP_Fortran)
endif()
if(DRAGON_USE_HDF5)
  target_compile_definitions(Donjon PUBLIC HDF5_LIB)
  target_link_libraries(Donjon PUBLIC hdf5::hdf5_fortran)
endif()

add_executable(donjon src/DONJON.f90)
target_link_libraries(donjon PUBLIC Donjon Dragon Trivac Ganlib Utilib)

install(TARGETS Donjon donjon EXPORT Dragon)

add_subdirectory(src)
