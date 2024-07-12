cmake_minimum_required(VERSION 3.12)

# libraries
    
    # add_library(Vector SHARED)
    # target_sources(Vector PRIVATE Vector.cpp)
    # target_sources(Vector PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/Vector.hpp)

# tests
    find_package(PythonLibs REQUIRED)
    include_directories(${PYTHON_INCLUDE_DIRS})

    # add_executable(testA testA.cpp)
    # target_link_libraries(testA NestedSampling)
    # add_test(NAME testA COMMAND testA)
    # target_link_libraries(testA ${PYTHON_LIBRARIES})

    add_executable(NestedSampling.testA NestedSampling.testA.cpp)
    target_link_libraries(NestedSampling.testA NestedSampling)
    add_test(NAME NestedSampling.testA COMMAND NestedSampling.testA)
    target_link_libraries(NestedSampling.testA ${PYTHON_LIBRARIES})
    
    add_executable(test_ReplicaExchange test_ReplicaExchange.cpp)
    target_link_libraries(test_ReplicaExchange ReplicaExchange)
    add_test(NAME test_ReplicaExchange COMMAND test_ReplicaExchange)
    target_link_libraries(test_ReplicaExchange ${PYTHON_LIBRARIES})

    add_executable(test_utils test_utils.cpp)
    target_link_libraries(test_utils utils)
    add_test(NAME test_utils COMMAND test_utils)
    target_link_libraries(test_utils ${PYTHON_LIBRARIES})
    
    # add_executable(test_ParallelizationExample test_ParallelizationExample.cpp)
    # target_link_libraries(test_ParallelizationExample ParallelizationExample)
    # add_test(NAME test_ParallelizationExample COMMAND test_ParallelizationExample)
    # target_link_libraries(test_ParallelizationExample ${PYTHON_LIBRARIES})

    # add_executable(testB Vector.testB.cpp)
    # target_link_libraries(testB Vector)
    # add_test(NAME testB COMMAND testB)

    # add_executable(testC Vector.testC.cpp)
    # target_link_libraries(testC Vector)
    # add_test(NAME testC COMMAND testC)    

