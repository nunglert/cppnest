cmake_minimum_required(VERSION 3.12)

# define project metadata

    project(TOY_NESTED_SAMPLING LANGUAGES CXX
                    DESCRIPTION "experiments")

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
    # Add directories for include files
    include_directories(
        ${CMAKE_SOURCE_DIR}/src/main
        ${CMAKE_SOURCE_DIR}/src/core
        ${CMAKE_SOURCE_DIR}/src/postprocess
        ${CMAKE_SOURCE_DIR}/src/toy
    )
    find_package(OpenMP REQUIRED)

    # Find MPI package
    find_package(MPI REQUIRED)
    include_directories(${MPI_INCLUDE_PATH})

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
    
    include_directories(${CMAKE_SOURCE_DIR}/include/extxyz/libextxyz)
    include_directories(/usr/include)

    # LAMMPS support (optional)
    option(USE_LAMMPS "Enable LAMMPS integration" OFF)
    if(USE_LAMMPS)
        set(LAMMPS_DIR "" CACHE PATH "Path to LAMMPS build directory")
        find_library(LAMMPS_LIB lammps PATHS ${LAMMPS_DIR} NO_DEFAULT_PATH)
        if(LAMMPS_LIB)
            message(STATUS "Found LAMMPS: ${LAMMPS_LIB}")
            include_directories(${LAMMPS_DIR}/../src)
            add_compile_definitions(USE_LAMMPS)
        else()
            message(WARNING "USE_LAMMPS is ON but LAMMPS library not found at ${LAMMPS_DIR}")
            set(USE_LAMMPS OFF)
        endif()
    else()
        message(STATUS "LAMMPS support disabled")
        set(LAMMPS_LIB "")
    endif()

    add_subdirectory(src)
    add_subdirectory(test)
    # add_subdirectory(python/bindings)

# wrap library for use in different languages
    option(BUILD_PYTHON "Build python module" ON)
    if(BUILD_PYTHON)
        add_subdirectory(python/cppnest/bindings)
    endif()

# build documentation (requires doxygen)

    option(BUILD_DOC "Build documentation" OFF)
    if(BUILD_DOC)
        add_subdirectory(doxygen)
    endif()

    
# set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wno-error=maybe-uninitialized")
# Debug in Release mode
    
    # set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -g")