cmake_minimum_required(VERSION 3.26)
project(Dragon LANGUAGES Fortran C)

set(DRAGON_MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)

add_library(Dragon SHARED)
set_target_properties(Dragon PROPERTIES Fortran_MODULE_DIRECTORY
                                        ${DRAGON_MODULE_DIR})
target_include_directories(Dragon
                           PUBLIC $<BUILD_INTERFACE:${DRAGON_MODULE_DIR}>)
target_link_libraries(Dragon PUBLIC Ganlib)

if(DRAGON_USE_OMP)
  target_link_libraries(Dragon PUBLIC OpenMP::OpenMP_Fortran)
endif()
if(DRAGON_USE_HDF5)
  target_compile_definitions(Dragon PUBLIC HDF5_LIB)
  target_link_libraries(Dragon PUBLIC hdf5::hdf5_fortran)
endif()

add_executable(dragon src/DRAGON.f90)
target_link_libraries(dragon PUBLIC Dragon Trivac Ganlib Utilib)

install(TARGETS Dragon dragon EXPORT Dragon)

add_subdirectory(src)
