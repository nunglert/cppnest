#ifndef ReplicaNestedSampler_HPP
#define ReplicaNestedSampler_HPP

#include "NestedSamplerRejection.hpp"
#include "ReplicaExchange.hpp"
#include "MPIHandler.hpp"
#include <filesystem>
#include <iostream>
#include <chrono>
#include <memory>
#include <vector>
#include <omp.h>
#include <mpi.h>

namespace fs = std::filesystem;


class RejectionReplicaNestedSamplerMPI {

public:
    bool debug;
    fs::path working_dir_;
    std::shared_ptr<Logger> out;
    int num_samplers_;                   // Number of NestedSampler instances
    int max_iterations_;                 // Maximum number of iterations per sampler
    std::unique_ptr<RejectionNestedSampler> sampler_ = nullptr;
    fs::path output_directory_;          // Path to the output directory
    std::shared_ptr<RNG> main_rng_; 
    std::unique_ptr<ReplicaExchange> exchange_handler;
    std::unique_ptr<MPIHandler> mpi_handler;
    int mpi_rank_, mpi_size_;            // MPI rank and size
    const int n_atoms;
    const int n_walkers;
    const int walker_data_size;
    const int num_exchange_cycles;
    const int swap_pool_size;
    const int swap_interval;

    // Constructor for RejectionReplicaNestedSamplerMPI (toy model only)
    RejectionReplicaNestedSamplerMPI(
        bool debug,
        std::string working_dir,
        std::string log_file,
        int rng_seed,
        int max_iterations,

        std::shared_ptr<InteractionModelBase> model,

        std::vector<double> pressures,
        double min_volume_per_atom,
        double max_volume_per_atom,
        int n_walkers,
        int n_parallel,
        double init_min_volume_per_atom,
        double init_max_volume_per_atom,

        bool volume_flat_V_prior,

        int traj_interval,
        int snapshot_interval,
        bool append_walkers,

        int num_exchange_cycles,
        int swap_pool_size,
        int swap_interval,

        int max_rejection
    ) 
        : 
        debug(debug),
        working_dir_(working_dir),
        out(
            std::make_shared<Logger>((log_file == "") ? "" : working_dir_ / fs::path(log_file))
        ),
        max_iterations_(max_iterations),
        n_atoms(2),
        n_walkers(n_walkers),
        walker_data_size(3 * 2 + 9 + 2),
        num_exchange_cycles(num_exchange_cycles),
        swap_pool_size(swap_pool_size),
        swap_interval(swap_interval)
    {
        if (swap_pool_size > n_walkers) {
            throw std::runtime_error("swap_pool can not be larger than n_walkers!");
        }

        // Set up the output directory
        setup_output_directory();

        // Initialize MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank_);
        MPI_Comm_size(MPI_COMM_WORLD, &mpi_size_);

        if (static_cast<int>(pressures.size()) != mpi_size_) {
            std::ostringstream oss;
            oss << "Supporting only one NestedSampler per mpi process! "
                << "Requested processes (pressures): " << pressures.size() 
                << ", available MPI processes: " << mpi_size_;
            throw std::runtime_error(oss.str());
        }

        num_samplers_ = pressures.size();

        int i = mpi_rank_;
        double pressure = pressures[i];
        int seed = rng_seed + i; // TODO: properly handle RNG here

        // Construct unique filenames for each simulation
        std::string out_file = "ns." + std::to_string(i) + ".out";
        std::string traj_file = "ns." + std::to_string(i) + ".traj";
        std::string walker_file = "ns." + std::to_string(i) + ".walkers";
        std::string energies_file = "ns." + std::to_string(i) + ".energies";
        std::string debug_file = "ns." + std::to_string(i) + ".debug";

        main_rng_ = std::make_shared<RNG>(seed);

        exchange_handler = std::make_unique<ReplicaExchange>(
            out,
            pressures.size(),
            (swap_pool_size < 0) ? n_walkers : swap_pool_size,
            num_exchange_cycles,
            main_rng_,
            pressures
        );

        mpi_handler = std::make_unique<MPIHandler>(
            mpi_rank_,
            mpi_size_,
            n_atoms,
            (swap_pool_size < 0) ? n_walkers : swap_pool_size,
            walker_data_size
        );

        // Initialize each NestedSampler
        sampler_ = std::make_unique<RejectionNestedSampler>(
            debug,
            output_directory_,
            out_file,
            traj_file,
            walker_file,
            energies_file,
            debug_file,

            model,

            pressure,
            seed,
            min_volume_per_atom,
            max_volume_per_atom,
            n_walkers,
            n_parallel,
            init_min_volume_per_atom,
            init_max_volume_per_atom,

            volume_flat_V_prior,

            traj_interval,
            snapshot_interval,
            append_walkers,

            max_rejection
        );
        *out << "Initialized NestedSampler index " << i << newline; 

        sampler_->initializeWalkers();
    }

    void run_all() {

        if (mpi_rank_ == 0) *out << "Starting replica-exchange NS run" << newline;

        double total_iteration_time = 0.0;
        double total_communication_time = 0.0;

        for (int i_ns_step = 0; i_ns_step < max_iterations_; ++i_ns_step) {

            // Perform the MCMC random walks
            auto iteration_start = std::chrono::high_resolution_clock::now();
            
            sampler_->nsIteration();
            
            auto iteration_end = std::chrono::high_resolution_clock::now();
            auto iteration_time = std::chrono::duration<double>(iteration_end - iteration_start).count();
            total_iteration_time += iteration_time;

            if (mpi_rank_ == 0) {
                *out << "iteration time: " << iteration_time << " seconds" << newline;
            }

            if (i_ns_step % swap_interval == 0 && num_exchange_cycles > 0) {

                // Collect all walkers in root process
                auto communication_start = std::chrono::high_resolution_clock::now();

                std::vector<WalkerConfig> local_walker_pool;
                local_walker_pool = sampler_->get_walkers(); 

                std::vector<int> transfer_indices;
                std::vector<WalkerConfig> walkers_to_transfer;       
                if (swap_pool_size > 0) {
                    main_rng_->selectRandomSubset(
                        local_walker_pool, 
                        walkers_to_transfer, 
                        swap_pool_size, 
                        transfer_indices
                    );
                } else {
                    walkers_to_transfer = local_walker_pool;
                }


                std::vector<std::vector<WalkerConfig>> global_walker_pools = mpi_handler->gatherWalkers(walkers_to_transfer);

                auto all_Emax = mpi_handler->gatherEmax(sampler_->emax_);

                // Perform replica exchange on the root process
                if (mpi_rank_ == 0) {
                    exchange_handler->doPressureSwapStep(global_walker_pools, all_Emax);
                }

                // Redistribute all walkers
                mpi_handler->scatterWalkers(global_walker_pools, walkers_to_transfer);

                // Update the samplers with the new pool of walkers
                if (swap_pool_size > 0) {
                    // cout << transfer_indices.size() << "  " 
                    //      << walkers_to_transfer.size() << "  " 
                    //      << local_walker_pool.size() << endl;
                    for (size_t i = 0; i < transfer_indices.size(); ++i) {
                        local_walker_pool[transfer_indices[i]] = walkers_to_transfer[i];
                    }
                } else {
                    local_walker_pool = walkers_to_transfer;
                }

                sampler_->walkers_ = local_walker_pool;

                // End timing the communication
                auto communication_end = std::chrono::high_resolution_clock::now();
                auto communication_time = std::chrono::duration<double>(communication_end - communication_start).count();
                total_communication_time += communication_time;
                
                if (mpi_rank_ == 0) {
                    *out << "communication time: " << communication_time << " seconds" << newline;
                    exchange_handler->printAcceptanceRates(debug);
                    if (debug) exchange_handler->printSwapAttemptStats();
                    out->flush();
                }
            }
            
            int global_converged = 0;
            int local_converged = sampler_->checkConvergence();
            MPI_Allreduce(
                &local_converged, &global_converged, 1, MPI_INT, MPI_LAND, MPI_COMM_WORLD
            );
            if (global_converged) {
                *out << "... Energies are converged for all runs." << newline;
                break;
            }
        }

        if (mpi_rank_ == 0) {
            *out << "All NestedSampler instances completed." << newline;
            *out << "Total iteration time: " << total_iteration_time << " seconds" << newline;
            *out << "Total communication time: " << total_communication_time << " seconds" << newline;
        }
    }

private:
    // Set up the output directory
    void setup_output_directory() {
        output_directory_ = working_dir_ / "output_data";
        if (!fs::exists(output_directory_)) {
            fs::create_directories(output_directory_);
            if (mpi_rank_ == 0) {
                *out << "Created output directory: " << output_directory_ << newline;
            }
        } else if (mpi_rank_ == 0) {
            *out << "Using existing output directory: " << output_directory_ << newline;
        }
    }
};


#endif // ReplicaNestedSampler_HPP