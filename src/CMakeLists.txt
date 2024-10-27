cmake_minimum_required(VERSION 3.12)

# libraries

    add_library(NestedSampling INTERFACE)
    target_include_directories(NestedSampling INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(NestedSampler INTERFACE)
    target_include_directories(NestedSampler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    target_link_libraries(NestedSampler INTERFACE Threads::Threads)

    add_library(ReplicaNestedSampler INTERFACE)
    target_include_directories(ReplicaNestedSampler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    target_link_libraries(ReplicaNestedSampler INTERFACE Threads::Threads)

    add_library(MCMCHandler INTERFACE)
    target_include_directories(MCMCHandler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(MCMoves INTERFACE)
    target_include_directories(MCMoves INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(StructureUtils INTERFACE)
    target_include_directories(StructureUtils INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(WalkerInitialization INTERFACE)
    target_include_directories(WalkerInitialization INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(StructureOutput INTERFACE)
    target_include_directories(StructureOutput INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}) 

    add_library(Logger INTERFACE)
    target_include_directories(Logger INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(RNG INTERFACE)
    target_include_directories(RNG INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    
    add_library(ReplicaExchange INTERFACE)
    target_include_directories(ReplicaExchange INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
    target_link_libraries(ReplicaExchange INTERFACE Threads::Threads)
    
    add_library(ParallelizationExample INTERFACE)
    target_include_directories(ParallelizationExample INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})

    add_library(utils INTERFACE)
    target_include_directories(utils INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})

    # add_library(NestedSampling SHARED)
    # target_sources(NestedSampling PRIVATE NestedSampling.hpp)
    # target_sources(NestedSampling PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/NestedSampling.hpp)

    # set(SOURCEDIR "/home/nico/code/AdvancedCpp/exercises/ex11/ex11/")    
    # add_library(Widget SHARED)
    # target_include_directories(Widget PRIVATE ${SOURCEDIR})
    # target_sources(Widget PRIVATE ${SOURCEDIR}/Widget.cpp)
    # target_sources(Widget PUBLIC ${SOURCEDIR}/Widget.hpp)

# executables
    add_executable(run run.cpp)
    target_link_libraries(run ReplicaExchange Threads::Threads)

    add_executable(run_jagla run_jagla.cpp)
    target_link_libraries(run_jagla NestedSampler Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(run_jagla PUBLIC ${OpenMP_CXX_FLAGS})
    
    add_executable(run_jagla_replicas run_jagla_replicas.cpp)
    target_link_libraries(run_jagla_replicas ReplicaNestedSampler Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(run_jagla_replicas PUBLIC ${OpenMP_CXX_FLAGS})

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
