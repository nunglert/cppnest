#ifndef MPIHandler_HPP
#define MPIHandler_HPP

#include <mpi.h>
#include <vector>
#include "StructureUtils.hpp"

class MPIHandler {
public:
    MPIHandler(int mpi_rank, int mpi_size, int walker_data_size, int n_atoms)
        : mpi_rank_(mpi_rank), mpi_size_(mpi_size), walker_data_size_(walker_data_size), n_atoms_(n_atoms) {}

    std::vector<std::vector<WalkerConfig>> gatherWalkers(
        const std::vector<std::vector<WalkerConfig>>& local_walkers
    ) {
        // Serialize local walkers
        std::vector<double> flat_local_data;
        for (const auto& pool : local_walkers) {
            for (const auto& walker : pool) {
                auto serialized = walker.serialize();
                flat_local_data.insert(flat_local_data.end(), serialized.begin(), serialized.end());
            }
        }

        // Gather all serialized data sizes
        int local_data_size = flat_local_data.size();
        std::vector<int> all_data_sizes(mpi_size_);
        MPI_Gather(&local_data_size, 1, MPI_INT, all_data_sizes.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

        // Compute displacements and total size for gathering
        std::vector<int> displacements(mpi_size_, 0);
        int total_data_size = 0;
        if (mpi_rank_ == 0) {
            for (int i = 0; i < mpi_size_; ++i) {
                displacements[i] = total_data_size;
                total_data_size += all_data_sizes[i];
            }
        }

        // Gather all serialized walker data into the root process
        std::vector<double> flat_global_data(total_data_size);
        MPI_Gatherv(flat_local_data.data(), local_data_size, MPI_DOUBLE,
                    flat_global_data.data(), all_data_sizes.data(), displacements.data(),
                    MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Deserialize the data on the root process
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

    void redistributeWalkers(std::vector<std::vector<WalkerConfig>>& global_walkers, std::vector<std::vector<WalkerConfig>>& local_walkers) {
        // Serialize global walker pools on the root process
        std::vector<double> flat_global_data;
        if (mpi_rank_ == 0) {
            for (const auto& pool : global_walkers) {
                for (const auto& walker : pool) {
                    auto serialized = walker.serialize();
                    flat_global_data.insert(flat_global_data.end(), serialized.begin(), serialized.end());
                }
            }
        }

        // Broadcast the total size of the data
        int total_data_size = flat_global_data.size();
        MPI_Bcast(&total_data_size, 1, MPI_INT, 0, MPI_COMM_WORLD);

        // Scatter the modified walker data to all processes
        std::vector<double> flat_local_data_recv(total_data_size / mpi_size_);
        MPI_Scatterv(flat_global_data.data(), nullptr, nullptr, MPI_DOUBLE,
                     flat_local_data_recv.data(), flat_local_data_recv.size(), MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Deserialize the data back into local walker pools
        local_walkers.clear();
        int index = 0;
        for (auto& pool : local_walkers) {
            for (int j = 0; j < pool.size(); ++j) {
                WalkerConfig walker(n_atoms_);
                std::vector<double> walker_data_slice(
                    flat_local_data_recv.begin() + index,
                    flat_local_data_recv.begin() + index + walker_data_size_
                );
                walker.deserialize(walker_data_slice, n_atoms_);
                pool.push_back(walker);
                index += walker_data_size_;
            }
        }
    }

private:
    int mpi_rank_;
    int mpi_size_;
    int walker_data_size_;
    int n_atoms_;
};

#endif // MPIHandler_HPP
