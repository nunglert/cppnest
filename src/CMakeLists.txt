cmake_minimum_required(VERSION 3.12)

# libraries

    ######## TOY NESTED SAMPLING 


    # add_library(NestedSampling INTERFACE)
    # target_include_directories(NestedSampling INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    # add_library(ReplicaExchange INTERFACE)
    # target_include_directories(ReplicaExchange INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})
    # target_link_libraries(ReplicaExchange INTERFACE Threads::Threads)
    
    # add_library(ParallelizationExample INTERFACE)
    # target_include_directories(ParallelizationExample INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})

    # add_library(utils INTERFACE)
    # target_include_directories(utils INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})

    # add_executable(run run.cpp)
    # target_link_libraries(run ReplicaExchange Threads::Threads)

    ######## REAL 3D NESTED SAMPLING 

    add_library(NestedSampler INTERFACE)
    target_include_directories(NestedSampler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    target_link_libraries(NestedSampler INTERFACE Threads::Threads)

    add_library(ReplicaNestedSampler INTERFACE)
    target_include_directories(ReplicaNestedSampler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    target_link_libraries(ReplicaNestedSampler INTERFACE Threads::Threads)

    add_library(MPIHandler INTERFACE)
    target_include_directories(MPIHandler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    target_link_libraries(MPIHandler INTERFACE ${MPI_LIBRARIES})

    # add_library(ReplicaNestedSamplerMPI SHARED ReplicaNestedSamplerMPI.hpp)  # Use STATIC or SHARED
    # target_include_directories(ReplicaNestedSamplerMPI PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
    # target_link_libraries(ReplicaNestedSamplerMPI ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)

    add_library(MCMCHandler INTERFACE)
    target_include_directories(MCMCHandler INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(argparse_setup INTERFACE)
    target_include_directories(argparse_setup INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(MCMoves INTERFACE)
    target_include_directories(MCMoves INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(StructureUtils INTERFACE)
    target_include_directories(StructureUtils INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(PrintUtils INTERFACE)
    target_include_directories(PrintUtils INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(WalkerInitialization INTERFACE)
    target_include_directories(WalkerInitialization INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(StructureOutput INTERFACE)
    target_include_directories(StructureOutput INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}) 

    add_library(Logger INTERFACE)
    target_include_directories(Logger INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(RNG INTERFACE)
    target_include_directories(RNG INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  

    add_library(DebugNS INTERFACE)
    target_include_directories(DebugNS INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    
    add_library(ReplicaExchange INTERFACE)
    target_include_directories(ReplicaExchange INTERFACE ${CMAKE_CURRENT_SOURCE_DIR})  
    
    add_library(Analyse INTERFACE)
    target_include_directories(Analyse INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}) 
    
    add_library(LammpsWrapper INTERFACE)
    target_include_directories(LammpsWrapper INTERFACE ${CMAKE_CURRENT_SOURCE_DIR} ${MPI_LIBRARIES} ${LAMMPS_LIB}) 
    

    # executables
    add_executable(run_jagla run_jagla.cpp)
    target_link_libraries(run_jagla NestedSampler Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(run_jagla PUBLIC ${OpenMP_CXX_FLAGS} ${LAMMPS_LIB})
    
    add_executable(run_jagla_replicas run_jagla_replicas.cpp)
    target_link_libraries(run_jagla_replicas ReplicaNestedSampler Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(run_jagla_replicas PUBLIC ${OpenMP_CXX_FLAGS} ${LAMMPS_LIB})

    add_executable(run_jagla_replicas_MPI run_jagla_replicas_MPI.cpp)
    target_link_libraries(run_jagla_replicas_MPI ${MPI_LIBRARIES} OpenMP::OpenMP_CXX ${LAMMPS_LIB})

    add_executable(run_analyse run_analyse.cpp)
    add_test(NAME run_analyse COMMAND run_analyse)
    target_link_libraries(run_analyse ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)
    target_compile_options(run_analyse PUBLIC ${OpenMP_CXX_FLAGS})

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
