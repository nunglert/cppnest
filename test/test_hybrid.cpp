#include <Eigen/Dense>
#include <mpi.h>
#include <omp.h>
#include <vector>
#include <iostream>
#include <random>
#include <chrono>  // For timing
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"

using namespace std;
using namespace std::chrono;  // Use the chrono namespace for convenience

class Simulation {
public:
    vector<WalkerConfig> walkers;  // Vector of WalkerConfig objects

    // Constructor that initializes a vector of WalkerConfig objects
    Simulation(int num_walkers, int num_atoms_per_walker) {
        for (int i = 0; i < num_walkers; ++i) {
            walkers.emplace_back(num_atoms_per_walker);
        }
    }

    // Method to run one iteration of MCMC random walks with heavy computations
    void run_iteration() {
        std::random_device rd;
        std::mt19937 gen(rd());
        std::uniform_real_distribution<double> dis(-1.0, 1.0);

        // Heavy computation: Loop over each WalkerConfig
        #pragma omp parallel for
        for (size_t w = 0; w < walkers.size(); ++w) {
            for (int i = 0; i < walkers[w].positions.rows(); ++i) {
                // Random walk updates
                for (int j = 0; j < walkers[w].positions.cols(); ++j) {
                    walkers[w].positions(i, j) += dis(gen);
                }

                // Heavy computation: Matrix multiplication
                Eigen::Matrix3d A = Eigen::Matrix3d::Random();
                Eigen::Matrix3d B = Eigen::Matrix3d::Random();
                Eigen::Matrix3d C = A * B;

                // Apply a transformation to the position vector using the computed matrix
                Eigen::Vector3d pos = walkers[w].positions.row(i).transpose();
                pos = C * pos;
                walkers[w].positions.row(i) = pos.transpose();
            }
        }
    }
};

class ParallelSimulation {
public:
    vector<Simulation> simulations;
    int mpi_rank, mpi_size;

    ParallelSimulation(int num_simulations, int num_walkers_per_sim, int num_atoms_per_walker)
        : simulations(num_simulations, Simulation(num_walkers_per_sim, num_atoms_per_walker)) {
        MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
        MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);
    }

    void run_all_iterations() {
        // Timer for the MCMC iteration
        auto start_time = high_resolution_clock::now();

        // Step 1: Run one iteration for each Simulation object
        for (auto& sim : simulations) {
            sim.run_iteration();
        }

        auto end_time = high_resolution_clock::now();
        double iteration_duration = duration_cast<duration<double>>(end_time - start_time).count();
        cout << "Finished run_iteration on rank " << mpi_rank
             << " in " << iteration_duration << " seconds." << endl;

        // Timer for the MPI communication
        start_time = high_resolution_clock::now();

        // Collect all WalkerConfig objects from all simulations
        vector<WalkerConfig> local_walkers;
        for (const auto& sim : simulations) {
            for (const auto& walker : sim.walkers) {
                local_walkers.push_back(walker);
            }
        }

        // Serialize all WalkerConfig objects for MPI communication
        vector<double> local_data;
        for (const auto& walker : local_walkers) {
            auto serialized = walker.serialize();
            local_data.insert(local_data.end(), serialized.begin(), serialized.end());
        }

        // Determine the total data size for communication
        int local_size = local_data.size();
        int global_size;
        MPI_Allreduce(&local_size, &global_size, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

        // Gather all serialized data to the root process
        vector<double> gathered_data(global_size);
        MPI_Gather(local_data.data(), local_size, MPI_DOUBLE,
                   gathered_data.data(), local_size, MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Perform operations on the gathered data (only on the root process)
        if (mpi_rank == 0) {
            // Example operation: modify the data in some way
            for (auto& value : gathered_data) {
                value += 1.0;
            }
        }

        // Scatter the modified data back to all processes
        MPI_Scatter(gathered_data.data(), local_size, MPI_DOUBLE,
                    local_data.data(), local_size, MPI_DOUBLE, 0, MPI_COMM_WORLD);

        // Timer for the communication part
        end_time = high_resolution_clock::now();
        double communication_duration = duration_cast<duration<double>>(end_time - start_time).count();
        cout << "Finished MPI communication on rank " << mpi_rank
             << " in " << communication_duration << " seconds." << endl;

        // Deserialize the data back into WalkerConfig objects
        int num_atoms_per_walker = simulations[0].walkers[0].positions.rows();
        int index = 0;
        for (auto& sim : simulations) {
            for (auto& walker : sim.walkers) {
                vector<double> serialized_data(local_data.begin() + index,
                                               local_data.begin() + index + walker.serialize().size());
                walker.deserialize(serialized_data, num_atoms_per_walker);
                index += serialized_data.size();
            }
        }

        cout << "Modified walkers on rank " << mpi_rank << endl;
    }
};

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int num_simulations = 4;           // Number of simulation objects
    int num_walkers_per_sim = 100;      // Number of walkers per simulation
    int num_atoms_per_walker = 100;    // Number of atoms per walker (increase this for more workload)
    ParallelSimulation parallelSim(num_simulations, num_walkers_per_sim, num_atoms_per_walker);

    parallelSim.run_all_iterations();

    MPI_Finalize();
    return 0;
}
