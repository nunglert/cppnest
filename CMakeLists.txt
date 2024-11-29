cmake_minimum_required(VERSION 3.12)

# define project metadata

    project(TOY_NESTED_SAMPLING LANGUAGES CXX
                    DESCRIPTION "Nested sampling code for atomistic systems")

# setting required language standard

    set(CMAKE_CXX_STANDARD 17)
    set(CMAKE_CXX_STANDARD_REQUIRED True)

# enable export of compile commands to compile_commands.json

    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# enable system includes for each source compiled with the CXX language

    set(CMAKE_CXX_STANDARD_INCLUDE_DIRECTORIES ${CMAKE_CXX_IMPLICIT_INCLUDE_DIRECTORIES})

# add strict compile options (warnings become errors; respecting the language standard)

    if(MSVC)
        add_compile_options(-W4 -WX)
    elseif(UNIX)
        add_compile_options(-Wall -Werror -pedantic)
    endif()


# Set the default build type to Debug
    if(NOT CMAKE_BUILD_TYPE)
        set(CMAKE_BUILD_TYPE Debug CACHE STRING "Choose the type of build (Debug, Release, etc.)" FORCE)
    endif()
    message(STATUS "Building type: ${CMAKE_BUILD_TYPE}")


# configure CMAKE_BUILD_TYPE=DEBUG to use AddressSanitizer (ASAN) for supported compilers
    option(ENABLE_ASAN "Enable AddressSanitizer" ON)
    
    if(ENABLE_ASAN)
        set(FLAG "-fsanitize=address")
        include(CheckCXXCompilerFlag)
        set(CMAKE_REQUIRED_FLAGS ${FLAG})
        unset(COMPILER_SUPPORTS_ASAN)
        check_cxx_compiler_flag(${FLAG} COMPILER_SUPPORTS_ASAN)

        if (COMPILER_SUPPORTS_ASAN)
            set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG_INIT} ${FLAG}" CACHE STRING "" FORCE)
            set(CMAKE_EXE_LINKER_FLAGS_DEBUG "${CMAKE_EXE_LINKER_FLAGS_DEBUG_INIT} ${FLAG}" CACHE STRING "" FORCE)
            set(CMAKE_SHARED_LINKER_FLAGS_DEBUG "${CMAKE_SHARED_LINKER_FLAGS_DEBUG_INIT} ${FLAG}" CACHE STRING "" FORCE)
        endif()
    endif()


    # Check if the build type is Debug
    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        # Set compiler flags for Debug mode
        set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -O0 -g")
    endif()

    # set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g")

# find math library and link to all targets as default
    
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        link_libraries(${MATH_LIBRARY})
    endif()

    set(THREADS_PREFER_PTHREAD_FLAG ON)
    find_package(Threads REQUIRED)

# enable CTest

    enable_testing()

# including targets
    include_directories(${CMAKE_SOURCE_DIR}/src)
    # add_compile_options(
    #     $<$<CXX_COMPILER_ID:GNU>:-Wno-unused-variable>
    #     $<$<CXX_COMPILER_ID:Clang>:-Wno-unused-variable>
    #     $<$<CXX_COMPILER_ID:MSVC>:/wd4101>
    # )
    find_package(OpenMP REQUIRED)

    # Find MPI package
    find_package(MPI REQUIRED)
    include_directories(${MPI_INCLUDE_PATH})

    # find_library(CLERI_LIBRARY NAMES cleri REQUIRED)
    # find_library(PCRE2_LIBRARY NAMES pcre2-8 REQUIRED)
    # if (CLERI_LIBRARY)
    #     message(STATUS "Library found at: ${CLERI_LIBRARY}")
    # else()
    #     message(FATAL_ERROR "Library ${CLERI_LIBRARY} not found!")
    # endif()

    # if (PCRE2_LIBRARY)
    #     message(STATUS "Library found at: ${PCRE2_LIBRARY}")
    # else()
    #     message(FATAL_ERROR "Library ${PCRE2_LIBRARY} not found!")
    # endif()

    # find_path(CLERI_INCLUDE_DIRS cleri/cleri.h REQUIRED)
    # include_directories(${CLERI_INCLUDE_DIRS})
    # Find the include directory for Valgrind
    # find_path(VALGRIND_INCLUDE_DIR NAMES valgrind/valgrind.h HINTS /opt/ohpc/pub/utils/valgrind/3.15.0/include)

    include_directories(/opt/ohpc/pub/utils/valgrind/3.15.0/include)
    # find_library(VALGRIND_LIBRARY NAMES valgrind HINTS /opt/ohpc/pub/utils/valgrind/3.15.0/lib)
    # if (VALGRIND_INCLUDE_DIR AND VALGRIND_LIBRARY)
    #     message(STATUS "Found Valgrind")
    #     include_directories(${VALGRIND_INCLUDE_DIR})
    #     target_link_libraries(your_target_name ${VALGRIND_LIBRARY})
    # else()
    #     message(FATAL_ERROR "Could not find Valgrind")
    # endif()
    
    include_directories(${CMAKE_SOURCE_DIR}/include/eigen)
    include_directories(${CMAKE_SOURCE_DIR}/include/argparse)
    # include_directories(${CMAKE_SOURCE_DIR}/include/matplotlib-cpp)
    
    include_directories(${CMAKE_SOURCE_DIR}/include/extxyz/libextxyz)
    include_directories(/usr/include)

    # include_directories(${CLERI_INCLUDE_DIRS})

    # find_package(LAMMPS REQUIRED)
    set(LAMMPS_DIR /home/nunglert/code/lammps-mace/lammps/build)
    find_library(LAMMPS_LIB lammps PATHS ${LAMMPS_DIR} NO_DEFAULT_PATH REQUIRED)
    include_directories(/home/nunglert/code/lammps-mace/lammps/src)

    # if(LAMMPS_LIB)
    #     message(STATUS "Found LAMMPS library: ${LAMMPS_LIB}")
    # else()
    #     message(FATAL_ERROR "LAMMPS library not found in ${LAMMPS_DIR}. Please check the path and try again.")
    # endif()

    # find_package(PythonLibs REQUIRED)
    # include_directories(${PYTHON_INCLUDE_DIRS})
    # execute_process(COMMAND python3 -c "import numpy; print(numpy.get_include())" OUTPUT_VARIABLE NUMPY_INCLUDE_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
    # include_directories(${NUMPY_INCLUDE_DIR})

    
    # execute_process(COMMAND python3 -c "import pybind11; print(pybind11.get_include())" OUTPUT_VARIABLE PYBIND_INCLUDE_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
    # include_directories(${PYBIND_INCLUDE_DIR})

    # find_package(fmt REQUIRED)

    add_subdirectory(src)
    add_subdirectory(experiments)
    add_subdirectory(test)
    # add_subdirectory(python/bindings)

# wrap library for use in different languages
    option(BUILD_PYTHON "Build python module" ON)
    if(BUILD_PYTHON)
        add_subdirectory(python/bindings)
    endif()

# build documentation (requires doxygen)

    option(BUILD_DOC "Build documentation" OFF)
    if(BUILD_DOC)
        add_subdirectory(doxygen)
    endif()

    
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-error=maybe-uninitialized")
# Debug in Release mode
    
    # set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -g")