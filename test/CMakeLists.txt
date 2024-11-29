cmake_minimum_required(VERSION 3.12)


# libraries
    
    # add_library(Vector SHARED)
    # target_sources(Vector PRIVATE Vector.cpp)
    # target_sources(Vector PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/Vector.hpp)

# tests
    # find_package(PythonLibs REQUIRED)
    # include_directories(${PYTHON_INCLUDE_DIRS} ${CMAKE_SOURCE_DIR}/src)

    # add_executable(testA testA.cpp)
    # target_link_libraries(testA NestedSampling)
    # add_test(NAME testA COMMAND testA)
    # target_link_libraries(testA ${PYTHON_LIBRARIES})

    # add_executable(test_stuff test_stuff.cpp)
    # target_link_libraries(test_stuff NestedSampling)
    # add_test(NAME test_stuff COMMAND test_stuff)
    # target_link_libraries(test_stuff NestedSampling ${PYTHON_LIBRARIES} OpenMP::OpenMP_CXX)
    # target_compile_options(test_stuff PUBLIC ${OpenMP_CXX_FLAGS})



    ######## TOY NESTED SAMPLING 

    # add_executable(test_test test_test.cpp)
    # target_link_libraries(test_test NestedSampling)
    # add_test(NAME test_test COMMAND test_test)
    # target_link_libraries(test_test ${PYTHON_LIBRARIES} dl)
    # target_link_libraries(test_test NestedSampling ${CLERI_LIBRARY} ${PCRE2_LIBRARY} dl)

    # add_executable(test_ReplicaExchange test_ReplicaExchange.cpp)
    # target_link_libraries(test_ReplicaExchange ReplicaExchange)
    # add_test(NAME test_ReplicaExchange COMMAND test_ReplicaExchange)
    # target_link_libraries(test_ReplicaExchange ${PYTHON_LIBRARIES})
    
    # add_executable(test_ParallelizationExample test_ParallelizationExample.cpp)
    # target_link_libraries(test_ParallelizationExample ParallelizationExample)
    # add_test(NAME test_ParallelizationExample COMMAND test_ParallelizationExample)
    # target_link_libraries(test_ParallelizationExample ${PYTHON_LIBRARIES})

    # add_executable(NestedSampling.testA NestedSampling.testA.cpp)
    # target_link_libraries(NestedSampling.testA NestedSampling)
    # add_test(NAME NestedSampling.testA COMMAND NestedSampling.testA)
    # target_link_libraries(NestedSampling.testA ${PYTHON_LIBRARIES})
    

    ######## REAL 3D NESTED SAMPLING 

    add_executable(test_NestedSampler test_NestedSampler.cpp)
    add_test(NAME test_NestedSampler COMMAND test_NestedSampler)
    target_link_libraries(test_NestedSampler NestedSampler ${PYTHON_LIBRARIES} Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(test_NestedSampler PUBLIC ${OpenMP_CXX_FLAGS})
    
    add_executable(test_ReplicaNestedSampler test_ReplicaNestedSampler.cpp)
    add_test(NAME test_ReplicaNestedSampler COMMAND test_ReplicaNestedSampler)
    target_link_libraries(test_ReplicaNestedSampler NestedSampler ${PYTHON_LIBRARIES} Threads::Threads OpenMP::OpenMP_CXX)
    target_compile_options(test_ReplicaNestedSampler PUBLIC ${OpenMP_CXX_FLAGS})

    add_executable(test_WalkerInitialization test_WalkerInitialization.cpp)
    add_test(NAME test_WalkerInitialization COMMAND test_WalkerInitialization)
    target_link_libraries(test_WalkerInitialization ${PYTHON_LIBRARIES})
    
    add_executable(test_StructureUtils test_StructureUtils.cpp)
    add_test(NAME test_StructureUtils COMMAND test_StructureUtils)
    target_link_libraries(test_StructureUtils ${PYTHON_LIBRARIES})
    
    add_executable(test_PrintUtils test_PrintUtils.cpp)
    add_test(NAME test_PrintUtils COMMAND test_PrintUtils)
    target_link_libraries(test_PrintUtils ${PYTHON_LIBRARIES})
    
    add_executable(test_StructureOutput test_StructureOutput.cpp)
    add_test(NAME test_StructureOutput COMMAND test_StructureOutput)
    target_link_libraries(test_StructureOutput ${PYTHON_LIBRARIES})

    add_executable(test_MCMoves test_MCMoves.cpp)
    add_test(NAME test_MCMoves COMMAND test_MCMoves)
    target_link_libraries(test_MCMoves ${PYTHON_LIBRARIES})

    add_executable(test_MCMCHandler test_MCMCHandler.cpp)
    add_test(NAME test_MCMCHandler COMMAND test_MCMCHandler)
    target_link_libraries(test_MCMCHandler ${PYTHON_LIBRARIES} OpenMP::OpenMP_CXX)

    add_executable(test_RNG test_RNG.cpp)
    add_test(NAME test_RNG COMMAND test_RNG)
    target_link_libraries(test_RNG ${PYTHON_LIBRARIES})

    add_executable(test_Logger test_Logger.cpp)
    target_link_libraries(test_Logger Logger ${PYTHON_LIBRARIES})
    add_test(NAME test_Logger COMMAND test_Logger)

    add_executable(test_InteractionModel test_InteractionModel.cpp)
    add_test(NAME test_InteractionModel COMMAND test_InteractionModel)
    target_link_libraries(test_InteractionModel ${PYTHON_LIBRARIES})

    add_executable(test_DebugNS test_DebugNS.cpp)
    add_test(NAME test_DebugNS COMMAND test_DebugNS)
    target_link_libraries(test_DebugNS ${PYTHON_LIBRARIES})

    add_executable(test_ReplicaExchange test_ReplicaExchange.cpp)
    add_test(NAME test_ReplicaExchange COMMAND test_ReplicaExchange)
    target_link_libraries(test_ReplicaExchange ${PYTHON_LIBRARIES})

    add_executable(test_hybrid test_hybrid.cpp)
    add_test(NAME test_hybrid COMMAND test_hybrid)
    target_link_libraries(test_hybrid  ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)

    add_executable(test_MPIHandler test_MPIHandler.cpp)
    add_test(NAME test_MPIHandler COMMAND test_MPIHandler)
    target_link_libraries(test_MPIHandler  ${MPI_LIBRARIES})

    add_executable(test_Analyse test_Analyse.cpp)
    add_test(NAME test_Analyse COMMAND test_Analyse)
    target_link_libraries(test_Analyse  ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)

    add_executable(test_LammpsWrapper test_LammpsWrapper.cpp)
    add_test(NAME test_LammpsWrapper COMMAND test_LammpsWrapper)
    target_link_libraries(test_LammpsWrapper ${MPI_LIBRARIES} ${LAMMPS_LIB} OpenMP::OpenMP_CXX)
    target_compile_options(test_LammpsWrapper PUBLIC ${OpenMP_CXX_FLAGS})
    
    # add_executable(testB Vector.testB.cpp)
    # target_link_libraries(testB Vector)
    # add_test(NAME testB COMMAND testB)

    # add_executable(testC Vector.testC.cpp)
    # target_link_libraries(testC Vector)
    # add_test(NAME testC COMMAND testC)    

