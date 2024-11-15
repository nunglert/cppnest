# python/bindings/CMakeLists.txt
execute_process(COMMAND python -c "from sysconfig import get_paths; print(get_paths()['include'])" OUTPUT_VARIABLE Python3_INCLUDE_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
execute_process(COMMAND which python OUTPUT_VARIABLE Python3_EXECUTABLE OUTPUT_STRIP_TRAILING_WHITESPACE)
execute_process(COMMAND python -c "from sysconfig import get_paths; print(get_paths()['stdlib'])" OUTPUT_VARIABLE Python3_LIBRARY OUTPUT_STRIP_TRAILING_WHITESPACE)
include_directories(${Python3_INCLUDE_DIR})
find_package(Python3 REQUIRED)

execute_process(COMMAND python -m pybind11 --cmakedir OUTPUT_VARIABLE PYBIND_PREFIX OUTPUT_STRIP_TRAILING_WHITESPACE)
set(pybind11_DIR ${PYBIND_PREFIX})

find_package(pybind11 REQUIRED)

add_library(pybind_analyse MODULE pybind_analyse.cpp)
target_link_libraries(pybind_analyse PRIVATE pybind11::module OpenMP::OpenMP_CXX)
set_target_properties(pybind_analyse PROPERTIES PREFIX "${PYTHON_MODULE_PREFIX}" SUFFIX "${PYTHON_MODULE_EXTENSION}")
target_compile_options(pybind_analyse PUBLIC ${OpenMP_CXX_FLAGS})