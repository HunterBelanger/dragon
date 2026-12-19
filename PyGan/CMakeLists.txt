cmake_minimum_required(VERSION 3.26)
project(PyGan LANGUAGES Fortran C)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module NumPy)

set(DRAGON_PYTHON_INSTALL_DIR
    "${CMAKE_INSTALL_LIBDIR}/python${Python_VERSION_MAJOR}.${Python_VERSION_MINOR}/site-packages"
)

# These two variables are also used in the configure file (from the root cmake
# file) so we need to give them the parent scope.
set(DRAGON_PYTHON_INSTALL_DIR
    "${DRAGON_PYTHON_INSTALL_DIR}"
    PARENT_SCOPE)
set(DRAGON_PYTHON_CONFIG
    "export PYTHONPATH=\"$PWD/${DRAGON_PYTHON_INSTALL_DIR}:$PYTHONPATH\""
    PARENT_SCOPE)

python_add_library(lcm MODULE src/lcmmodule.c WITH_SOABI)
target_link_libraries(lcm PUBLIC Ganlib Python::NumPy)
target_include_directories(
  lcm PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>)

python_add_library(lifo MODULE src/lifomodule.c WITH_SOABI)
target_link_libraries(lifo PUBLIC Ganlib Python::NumPy)
target_include_directories(
  lifo PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>)

python_add_library(cle2000 MODULE src/cle2000module.c WITH_SOABI)
target_compile_definitions(cle2000 PRIVATE __donjon__)
target_link_libraries(cle2000 PUBLIC Donjon Dragon Trivac Ganlib Utilib
                                     Python::NumPy)
target_include_directories(
  cle2000 PRIVATE $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>)

install(
  TARGETS lcm lifo cle2000
  EXPORT Dragon
  LIBRARY DESTINATION ${DRAGON_PYTHON_INSTALL_DIR})
