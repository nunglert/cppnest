#include <mpi.h>
#include <iostream>
#include <vector>
#include <cassert>
#include "MPIHandler.hpp"
#include "StructureUtils.hpp"
// #include "WalkerConfig.hpp"

using namespace std;

void runMPIHandlerTests() {
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Number of atoms and walkers for testing
    int n_atoms = 5;  // Small number for a simple test
    int n_walkers = 3;
    int walker_data_size = (3 * n_atoms + 9 + 2);  // Example size; adjust to your serialization scheme

    // Instantiate the MPIHandler
    MPIHandler mpiHandler(mpi_rank, mpi_size, n_atoms, n_walkers, walker_data_size);

    // Create a local set of walkers with unique values per rank
    std::vector<WalkerConfig> local_walkers;
    for (int i = 0; i < n_walkers; ++i) {
        WalkerConfig walker(n_atoms);
        local_walkers.push_back(walker);
    }

    // Test gather functionality
    auto global_walker_pools = mpiHandler.gatherWalkers(local_walkers);

    // On the root process, check that the collected walker pool contains the 
    // local walker pool of rank 0 correctly
    if (mpi_rank == 0) {
        std::cout << "Gathered Walkers on Root Process:" << std::endl;
        for (size_t j = 0; j < global_walker_pools[mpi_rank].size(); ++j) {
            const auto& walker = global_walker_pools[mpi_rank][j];
            assert(local_walkers[j] == walker);
            if (local_walkers[j] != walker) {
                throw runtime_error("Walker mismatch in global collected data!");
            }
        }
        std::cout << "Gather test passed!" << std::endl;
    }

    std::vector<WalkerConfig> local_walkers_after;
    mpiHandler.scatterWalkers(global_walker_pools, local_walkers_after);

    std::cout << "Scattered Walkers on Process " << mpi_rank << ":" << std::endl;
    for (int i = 0; i < n_walkers; ++i) {
        assert(local_walkers[i] == local_walkers_after[i]);
        if (local_walkers[i] != local_walkers_after[i]) {
            throw runtime_error("Walker mismatch in redistributed data!");
        }
    }
    std::cout << "Scatter test passed on process " << mpi_rank << "!" << std::endl;

    // Test gathering emax values
    double local_emax = mpi_rank + 1.0;  // Example emax value, unique per process
    std::vector<double> all_Emax = mpiHandler.gatherEmax(local_emax);

    if (mpi_rank == 0) {
        // On the root process, check that all emax values are collected correctly
        std::cout << "Gathered emax values: ";
        for (int i = 0; i < mpi_size; ++i) {
            std::cout << all_Emax[i] << " ";
            // Assert that the gathered emax values match expected values
            assert(all_Emax[i] == i + 1.0);
            if (all_Emax[i] != i + 1.0) {
                throw runtime_error("Mismatch in collected Emax!");
            }
        }
        std::cout << "\nEmax gather test passed!" << std::endl;
    }
}

int main(int argc, char** argv) {
    // Initialize MPI
    MPI_Init(&argc, &argv);

    try {
        runMPIHandlerTests();
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Finalize MPI
    MPI_Finalize();
    return 0;
}
