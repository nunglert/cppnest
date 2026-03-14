cmake_minimum_required(VERSION 3.12)

# tests

    add_executable(test_NestedSampler test_NestedSampler.cpp)
    add_test(NAME test_NestedSampler COMMAND test_NestedSampler)
    target_link_libraries(test_NestedSampler OpenMP::OpenMP_CXX)
    target_compile_options(test_NestedSampler PUBLIC ${OpenMP_CXX_FLAGS})
    
    add_executable(test_ReplicaNestedSampler test_ReplicaNestedSampler.cpp)
    add_test(NAME test_ReplicaNestedSampler COMMAND test_ReplicaNestedSampler)
    target_link_libraries(test_ReplicaNestedSampler OpenMP::OpenMP_CXX)
    target_compile_options(test_ReplicaNestedSampler PUBLIC ${OpenMP_CXX_FLAGS})

    add_executable(test_WalkerInitialization test_WalkerInitialization.cpp)
    add_test(NAME test_WalkerInitialization COMMAND test_WalkerInitialization)
    
    add_executable(test_StructureUtils test_StructureUtils.cpp)
    add_test(NAME test_StructureUtils COMMAND test_StructureUtils)

    add_executable(test_WalkerConfig test_WalkerConfig.cpp)
    add_test(NAME test_WalkerConfig COMMAND test_WalkerConfig)
    
    add_executable(test_PrintUtils test_PrintUtils.cpp)
    add_test(NAME test_PrintUtils COMMAND test_PrintUtils)
    
    add_executable(test_StructureOutput test_StructureOutput.cpp)
    add_test(NAME test_StructureOutput COMMAND test_StructureOutput)

    add_executable(test_MCMoves test_MCMoves.cpp)
    add_test(NAME test_MCMoves COMMAND test_MCMoves)

    add_executable(test_MCMCHandler test_MCMCHandler.cpp)
    add_test(NAME test_MCMCHandler COMMAND test_MCMCHandler)
    target_link_libraries(test_MCMCHandler OpenMP::OpenMP_CXX)

    add_executable(test_RNG test_RNG.cpp)
    add_test(NAME test_RNG COMMAND test_RNG)

    add_executable(test_Logger test_Logger.cpp)
    add_test(NAME test_Logger COMMAND test_Logger)

    add_executable(test_InteractionModel test_InteractionModel.cpp)
    add_test(NAME test_InteractionModel COMMAND test_InteractionModel)

    add_executable(test_DebugNS test_DebugNS.cpp)
    add_test(NAME test_DebugNS COMMAND test_DebugNS)

    add_executable(test_ReplicaExchange test_ReplicaExchange.cpp)
    add_test(NAME test_ReplicaExchange COMMAND test_ReplicaExchange)

    add_executable(test_hybrid test_hybrid.cpp)
    target_link_libraries(test_hybrid  ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)
    # add_test(NAME test_hybrid COMMAND test_hybrid)

    add_executable(test_MPIHandler test_MPIHandler.cpp)
    target_link_libraries(test_MPIHandler  ${MPI_LIBRARIES})
    # add_test(NAME test_MPIHandler COMMAND test_MPIHandler)

    add_executable(test_Analyse test_Analyse.cpp)
    target_link_libraries(test_Analyse  ${MPI_LIBRARIES} OpenMP::OpenMP_CXX)
    # add_test(NAME test_Analyse COMMAND test_Analyse)

    if(USE_LAMMPS)
        add_executable(test_LammpsWrapper test_LammpsWrapper.cpp)
        target_link_libraries(test_LammpsWrapper ${MPI_LIBRARIES} ${LAMMPS_LIB})
        # add_test(NAME test_LammpsWrapper COMMAND test_LammpsWrapper)
    endif()
    