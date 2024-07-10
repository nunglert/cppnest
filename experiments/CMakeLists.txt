cmake_minimum_required(VERSION 3.12)

# libraries

    add_library(Library SHARED)
    target_sources(Library PRIVATE Library.cpp)
    target_sources(Library PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/Library.hpp)

    # set(SOURCEDIR "/home/nico/code/AdvancedCpp/exercises/ex11/ex11/")    
    # add_library(Widget SHARED)
    # target_include_directories(Widget PRIVATE ${SOURCEDIR})
    # target_sources(Widget PRIVATE ${SOURCEDIR}/Widget.cpp)
    # target_sources(Widget PUBLIC ${SOURCEDIR}/Widget.hpp)

# executables

    add_executable(exp exp.cpp)
    target_link_libraries(exp Library Threads::Threads)

# tests

    # add_executable(testA Widget.testA.cpp)
    # target_link_libraries(testA Widget)
    # add_test(NAME testA COMMAND testA)

    # add_executable(testB Widget.testB.cpp)
    # target_link_libraries(testB Widget)
    # add_test(NAME testB COMMAND testB)

    # add_executable(testC Widget.testC.cpp)
    # target_link_libraries(testC Widget)
    # add_test(NAME testC COMMAND testC)    
