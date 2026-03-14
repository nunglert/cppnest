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

    ###########################################################################
    # core
    set(CORE_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/core)

    add_library(NestedSampler INTERFACE)
    target_include_directories(NestedSampler INTERFACE ${CORE_SOURCE_DIR})  

    add_library(ReplicaNestedSampler INTERFACE)
    target_include_directories(ReplicaNestedSampler INTERFACE ${CORE_SOURCE_DIR})  

    add_library(NestedSamplerRejection INTERFACE)
    target_include_directories(NestedSamplerRejection INTERFACE ${CORE_SOURCE_DIR})  

    add_library(ReplicaNestedSamplerRejection INTERFACE)
    target_include_directories(ReplicaNestedSamplerRejection INTERFACE ${CORE_SOURCE_DIR})  

    add_library(MCMCHandler INTERFACE)
    target_include_directories(MCMCHandler INTERFACE ${CORE_SOURCE_DIR})  

    add_library(argparse_setup INTERFACE)
    target_include_directories(argparse_setup INTERFACE ${CORE_SOURCE_DIR})  

    add_library(MCMoves INTERFACE)
    target_include_directories(MCMoves INTERFACE ${CORE_SOURCE_DIR})  

    add_library(StructureUtils INTERFACE)
    target_include_directories(StructureUtils INTERFACE ${CORE_SOURCE_DIR})  

    add_library(PrintUtils INTERFACE)
    target_include_directories(PrintUtils INTERFACE ${CORE_SOURCE_DIR})  

    add_library(WalkerInitialization INTERFACE)
    target_include_directories(WalkerInitialization INTERFACE ${CORE_SOURCE_DIR})  

    add_library(StructureOutput INTERFACE)
    target_include_directories(StructureOutput INTERFACE ${CORE_SOURCE_DIR}) 

    add_library(WalkerConfig INTERFACE)
    target_include_directories(WalkerConfig INTERFACE ${CORE_SOURCE_DIR}) 

    add_library(Logger INTERFACE)
    target_include_directories(Logger INTERFACE ${CORE_SOURCE_DIR})  

    add_library(RNG INTERFACE)
    target_include_directories(RNG INTERFACE ${CORE_SOURCE_DIR})  

    add_library(DebugNS INTERFACE)
    target_include_directories(DebugNS INTERFACE ${CORE_SOURCE_DIR})  
    
    add_library(ReplicaExchange INTERFACE)
    target_include_directories(ReplicaExchange INTERFACE ${CORE_SOURCE_DIR})  

    add_library(LammpsWrapper INTERFACE)
    target_include_directories(LammpsWrapper INTERFACE ${CORE_SOURCE_DIR} ${MPI_LIBRARIES} ${LAMMPS_LIB}) 

    add_library(MPIHandler INTERFACE)
    target_include_directories(MPIHandler INTERFACE ${CORE_SOURCE_DIR})  
    target_link_libraries(MPIHandler INTERFACE ${MPI_LIBRARIES})

    
    ###########################################################################
    # postprocess
    set(POSTPROC_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/postprocess)
    add_library(Analyse INTERFACE)
    target_include_directories(Analyse INTERFACE ${POSTPROC_SOURCE_DIR}) 
    

    ###########################################################################
    # main
    set(MAIN_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/main)
    add_executable(run_jagla ${MAIN_SRC_DIR}/run_jagla.cpp)
    target_link_libraries(run_jagla NestedSampler Threads::Threads OpenMP::OpenMP_CXX ${LAMMPS_LIB} ${MPI_LIBRARIES})
    # target_compile_options(run_jagla PUBLIC ${OpenMP_CXX_FLAGS} ${LAMMPS_LIB})
    
    # add_executable(run_jagla_replicas ${MAIN_SRC_DIR}/run_jagla_replicas.cpp)
    # target_link_libraries(run_jagla_replicas ReplicaNestedSampler Threads::Threads OpenMP::OpenMP_CXX)
    # target_compile_options(run_jagla_replicas PUBLIC ${OpenMP_CXX_FLAGS} ${LAMMPS_LIB})

    add_executable(run_jagla_replicas_MPI ${MAIN_SRC_DIR}/run_jagla_replicas_MPI.cpp)
    target_link_libraries(run_jagla_replicas_MPI ${MPI_LIBRARIES} OpenMP::OpenMP_CXX ${LAMMPS_LIB})

    add_executable(run_rejection_replicas_MPI ${MAIN_SRC_DIR}/run_rejection_replicas_MPI.cpp)
    target_link_libraries(run_rejection_replicas_MPI ${MPI_LIBRARIES} OpenMP::OpenMP_CXX ${LAMMPS_LIB})

    add_executable(run_analyse ${MAIN_SRC_DIR}/run_analyse.cpp)
    add_test(NAME run_analyse COMMAND run_analyse)
    target_link_libraries(run_analyse ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)
    target_compile_options(run_analyse PUBLIC ${OpenMP_CXX_FLAGS})

    ###########################################################################
    # toy
    set(TOY_SRC_DIR ${CMAKE_CURRENT_SOURCE_DIR}/toy)
    add_library(utils INTERFACE)
    target_include_directories(utils INTERFACE ${TOY_SRC_DIR})  

    add_executable(plot_toy ${TOY_SRC_DIR}/plot_toy.cpp)
    target_link_libraries(plot_toy)