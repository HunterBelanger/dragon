cmake_minimum_required(VERSION 3.26)
project(Utilib LANGUAGES Fortran C)

add_library(Utilib SHARED)
set(UTILIB_MODULE_DIR ${CMAKE_CURRENT_BINARY_DIR}/modules)
set_target_properties(Utilib PROPERTIES Fortran_MODULE_DIRECTORY
                                        ${UTILIB_MODULE_DIR})
target_include_directories(Utilib
                           PUBLIC $<BUILD_INTERFACE:${UTILIB_MODULE_DIR}>)

if(DRAGON_USE_OMP)
  target_link_libraries(Utilib PUBLIC OpenMP::OpenMP_Fortran)
endif()

install(TARGETS Utilib EXPORT Dragon)

add_subdirectory(src)
