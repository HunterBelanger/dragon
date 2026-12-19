cmake_minimum_required(VERSION 3.26)
project(
  Dragon
  VERSION 5.1.0
  LANGUAGES Fortran C)

option(DRAGON_USE_OMP "Compile with OpenMP for shared memory parallelism" ON)
option(DRAGON_USE_HDF5 "Compile with HDF5 support" ON)
option(DRAGON_USE_MPI "Compile with MPI for distributed memory parallelism" OFF)
option(DRAGON_USE_PYTHON "Compile the Python API for Dragon components" OFF)

if(DRAGON_USE_OMP)
  find_package(OpenMP REQUIRED COMPONENTS Fortran C)
endif()

if(DRAGON_USE_HDF5)
  find_package(HDF5 REQUIRED COMPONENTS Fortran C)
endif()

if(DRAGON_USE_MPI)
  find_package(MPI REQUIRED COMPONENTS Fortran C)
endif()

set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

include(GNUInstallDirs)

add_subdirectory(Utilib)
add_subdirectory(Ganlib)
add_subdirectory(Trivac)
add_subdirectory(Dragon)
add_subdirectory(Donjon)

if(DRAGON_USE_PYTHON)
  add_subdirectory(PyGan)
endif()

configure_file("${CMAKE_CURRENT_SOURCE_DIR}/env_dragon.sh.in"
               "${CMAKE_CURRENT_BINARY_DIR}/env_dragon.sh" @ONLY)

install(FILES "${CMAKE_CURRENT_BINARY_DIR}/env_dragon.sh"
        DESTINATION ${CMAKE_INSTALL_PREFIX})
