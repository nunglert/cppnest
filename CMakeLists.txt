cmake_minimum_required(VERSION 3.12)

# define project metadata

    project(TOY_NESTED_SAMPLING LANGUAGES CXX
                    DESCRIPTION "experimens")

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

# configure CMAKE_BUILD_TYPE=DEBUG to use AddressSanitizer (ASAN) for supported compilers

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

# find math library and link to all targets as default
    
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        link_libraries(${MATH_LIBRARY})
    endif()

    set(THREADS_PREFER_PTHREAD_FLAG ON)
    find_package(Threads REQUIRED)

    # set(HIGHFIVE_FIND_HDF5 On)
    # find_package(HighFive REQUIRED)
    
    # set(CMAKE_PREFIX_PATH {CMAKE_CURRENT_SOURCE_DIR}/dump/hdf5-v1.14.0)
    # find_package(HDF5 REQUIRED)
    # add_library(HighFive INTERFACE)
    # # target_link_libraries(HighFive)
    # target_include_directories(HighFive INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/external/HighFive/include)

# enable CTest

    enable_testing()

# including targets
    # add_compile_options(
    #     $<$<CXX_COMPILER_ID:GNU>:-Wno-unused-variable>
    #     $<$<CXX_COMPILER_ID:Clang>:-Wno-unused-variable>
    #     $<$<CXX_COMPILER_ID:MSVC>:/wd4101>
    # )

    include_directories(${CMAKE_SOURCE_DIR}/include/eigen)
    include_directories(${CMAKE_SOURCE_DIR}/include/argparse)
    include_directories(${CMAKE_SOURCE_DIR}/include/matplotlib)
    # include_directories(${CMAKE_SOURCE_DIR}/external/HighFive/include/highfive)

    
    find_package(PythonInterp)
    find_package(PythonLibs REQUIRED)
    include_directories(${PYTHON_INCLUDE_DIRS})
    execute_process(COMMAND python3 -c "import numpy; print(numpy.get_include())" OUTPUT_VARIABLE NUMPY_INCLUDE_DIR OUTPUT_STRIP_TRAILING_WHITESPACE)
    include_directories(${NUMPY_INCLUDE_DIR})


    # You might want to turn off Boost support:
    # if(NOT DEFINED HIGHFIVE_USE_BOOST)
    #     set(HIGHFIVE_USE_BOOST Off)
    # endif()
    # # set(HIGHFIVE_FIND_HDF5 Off)
    # add_subdirectory(external/HighFive)


    add_subdirectory(src)
    add_subdirectory(experiments)
    add_subdirectory(test)

# build documentation (requires doxygen)

    option(BUILD_DOC "Build documentation" OFF)
    if(BUILD_DOC)
        add_subdirectory(doxygen)
    endif()

# Debug in Release mode

    set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -g")