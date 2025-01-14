#ifndef MPIHANDLER_HPP
#define MPIHANDLER_HPP

#include <mpi.h>
#include <vector>
#include "WalkerConfig.hpp"
#include "StructureUtils.hpp"

class MPIHandler {
private:
    int mpi_rank_;
    int mpi_size_;
    int n_atoms_;
    int n_walkers_;
    int walker_data_size_;
    std::vector<int> all_data_sizes;
    std::vector<int> displacements;

public:
    MPIHandler(
        int rank, 
        int size, 
        int n_atoms, 
        int n_walkers, 
        int walker_data_size
    )
    : 
    mpi_rank_(rank), 
    mpi_size_(size), 
    n_atoms_(n_atoms), 
    n_walkers_(n_walkers), 
    walker_data_size_(walker_data_size),
    all_data_sizes(size),
    displacements(size, 0)
    {

    }

    // Function to gather walker data from all processes
    std::vector<std::vector<WalkerConfig>> gatherWalkers(std::vector<WalkerConfig>& local_walkers) {
        // Serialize local walker pool
        std::vector<double> flat_local_data;
        for (const auto& walker : local_walkers) {
            std::vector<double> serialized = walker.serialize();
            flat_local_data.insert(flat_local_data.end(), serialized.begin(), serialized.end());
        }

        // Gather data sizes from all processes
        int local_data_size = flat_local_data.size();
        // std::vector<int> all_data_sizes(mpi_size_);
        MPI_Gather(
            &local_data_size, 
            1, 
            MPI_INT, 
            all_data_sizes.data(), 
            1, 
            MPI_INT, 
            0, 
            MPI_COMM_WORLD
        );

        // Compute displacements and total size
        // std::vector<int> displacements(mpi_size_, 0);
        int total_data_size = 0;
        if (mpi_rank_ == 0) {
            for (int i = 0; i < mpi_size_; ++i) {
                displacements[i] = total_data_size;
                total_data_size += all_data_sizes[i];
            }
        }

        // Gather all serialized walker data into the root process
        std::vector<double> flat_global_data(total_data_size);
        MPI_Gatherv(
            flat_local_data.data(), 
            local_data_size, 
            MPI_DOUBLE,
            flat_global_data.data(), 
            all_data_sizes.data(), 
            displacements.data(),
            MPI_DOUBLE, 
            0, 
            MPI_COMM_WORLD
        );

        // Deserialize data into global walker pools on the root process
        std::vector<std::vector<WalkerConfig>> global_walker_pools;
        if (mpi_rank_ == 0) {
            int index = 0;
            for (int i = 0; i < mpi_size_; ++i) {
                std::vector<WalkerConfig> pool;
                for (int j = 0; j < all_data_sizes[i] / walker_data_size_; ++j) {
                    WalkerConfig walker(n_atoms_);
                    std::vector<double> data_segment(
                        flat_global_data.begin() + index,
                        flat_global_data.begin() + index + walker_data_size_
                    );
                    walker.deserialize(data_segment, n_atoms_);
                    pool.push_back(walker);
                    index += walker_data_size_;
                }
                global_walker_pools.push_back(pool);
            }
        }
        return global_walker_pools;
    }

    // Function to scatter walker data back to all processes
    void scatterWalkers(
        std::vector<std::vector<WalkerConfig>>& global_walker_pools,
        std::vector<WalkerConfig>& local_walkers
    ) {
        std::vector<double> flat_global_data;
        if (mpi_rank_ == 0) {
            // Serialize global walker pools
            for (const auto& pool : global_walker_pools) {
                for (const auto& walker : pool) {
                    std::vector<double> serialized = walker.serialize();
                    flat_global_data.insert(flat_global_data.end(), serialized.begin(), serialized.end());
                }
            }
        }

        // Broadcast the total size of the data
        int total_data_size = flat_global_data.size();
        MPI_Bcast(
            &total_data_size, 
            1, 
            MPI_INT, 
            0, 
            MPI_COMM_WORLD
        );

        // Scatter the modified walker data to all processes
        int local_data_size = total_data_size / mpi_size_;  // Assuming even distribution
        std::vector<double> flat_local_data_recv(local_data_size);
        MPI_Scatterv(
            flat_global_data.data(), 
            all_data_sizes.data(), 
            displacements.data(),
            MPI_DOUBLE, 
            flat_local_data_recv.data(), 
            local_data_size, 
            MPI_DOUBLE, 
            0, 
            MPI_COMM_WORLD
        );

        // Deserialize the data back into local walker pool
        local_walkers.clear();
        int index = 0;
        for (int j = 0; j < n_walkers_; ++j) {
            WalkerConfig walker(n_atoms_);
            std::vector<double> walker_data_slice(
                flat_local_data_recv.begin() + index,
                flat_local_data_recv.begin() + index + walker_data_size_
            );
            walker.deserialize(walker_data_slice, n_atoms_);
            local_walkers.push_back(walker);
            index += walker_data_size_;
        }
    }

    // Function to gather emax values from all processes
    std::vector<double> gatherEmax(double local_emax) {
        std::vector<double> all_Emax(mpi_size_);
        MPI_Allgather(
            &local_emax, 
            1, 
            MPI_DOUBLE, 
            all_Emax.data(), 
            1, 
            MPI_DOUBLE, 
            MPI_COMM_WORLD
        );
        return all_Emax;
    }
};

#endif // MPIHANDLER_HPP
