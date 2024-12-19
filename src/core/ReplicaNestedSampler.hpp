#ifndef ReplicaNestedSampler_HPP
#define ReplicaNestedSampler_HPP

#include "NestedSampler.hpp"
#include "NestedSamplerRejection.hpp"
#include "NestedSamplerMCMC.hpp"
#include "ReplicaNestedSampler.hpp"
#include "ReplicaExchange.hpp"
#include "MPIHandler.hpp"
#include <filesystem>
#include <iostream>
#include <chrono>
#include <memory>
#include <vector>
#include <omp.h>
#include <mpi.h>

using namespace std;
namespace fs = filesystem;

class ReplicaNestedSampler {

public:
    string working_dir; 
    shared_ptr<Logger> out;
    int num_samplers_;                   // Number of NestedSampler instances
    int max_iterations_;                 // Maximum number of iterations per sampler
    std::vector<NestedSamplerBase> samplers_;  // Vector of NestedSampler instances
    fs::path output_directory_;          // Path to the output directory
    std::shared_ptr<RNG> rng_; 
    ReplicaExchange exchange_handler; 
    
    // Constructor for ReplicaNestedSampler
    ReplicaNestedSampler(
        bool debug,
        string log_file,
        string working_dir,
        int rng_seed,
        int max_iterations,

        shared_ptr<InteractionModelBase> interaction_model,

        int walklength,
        vector<double> pressures,
        double step_adjust_factor,
        double n_samples_per_move_type,
        double min_volume_per_atom,
        double max_volume_per_atom,
        int n_walkers,
        int n_atoms,
        int n_parallel,
        double init_min_distance,
        double init_min_volume_per_atom,
        double init_max_volume_per_atom,
        std::string init_mode,
        double cell_min_aspect_ratio,

        // VolumeStepDriver parameters
        int volume_ncalls,
        double volume_step_size,
        double volume_step_size_max,
        double volume_min_rate,
        double volume_max_rate,
        bool volume_flat_V_prior,
        // SweepStepDriver parameters
        int sweep_ncalls,
        double sweep_step_size,
        double sweep_step_size_max,
        double sweep_min_rate,
        double sweep_max_rate,
        // StretchStepDriver parameters
        int stretch_ncalls,
        double stretch_step_size,
        double stretch_step_size_max,
        double stretch_min_rate,
        double stretch_max_rate,
        // ShearStepDriver parameters
        int shear_ncalls,
        double shear_step_size,
        double shear_step_size_max,
        double shear_min_rate,
        double shear_max_rate,
        // ToyStepDriver parameters
        int toy_atom_ncalls,
        int toy_volume_ncalls,        

        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        int traj_interval,
        int snapshot_interval,
        bool append_walkers,

        int num_exchange_cycles,
        
        std::string potential_model
    ) 
        :
        working_dir(working_dir),
        out(
            make_shared<Logger>((log_file == "") ? "" : working_dir / fs::path(log_file))
        ),
        max_iterations_(max_iterations), 
        exchange_handler(
            out,
            pressures.size(),
            n_walkers,
            num_exchange_cycles,
            make_shared<RNG>(rng_seed),
            pressures
        )
    {   
        num_samplers_ = pressures.size();

        int requested_cores = n_parallel * num_samplers_;
        int max_threads = std::thread::hardware_concurrency();
        if (requested_cores <= max_threads) {
            omp_set_num_threads(requested_cores);
        } else {
            std::ostringstream oss;
            oss << "Error: Not enough OpenMP threads available! "
                << "Available threads: " << max_threads 
                << ", Required threads: " << requested_cores;
            throw runtime_error(oss.str());
        }

        // Set up the output directory
        setup_output_directory();

        // Initialize NestedSampler instances with different pressures and seeds
        for (int i = 0; i < num_samplers_; ++i) {
            double pressure = pressures[i];  // Unique pressure for each sampler
            int seed = rng_seed + i;  // TODO: make this properly

            // Construct unique filenames for each simulation
            std::string out_file = "ns." + std::to_string(i) + ".out";
            std::string traj_file = "ns." + std::to_string(i) + ".traj";
            std::string walker_file = "ns." + std::to_string(i) + ".walkers";
            std::string energies_file = "ns." + std::to_string(i) + ".energies";
            std::string debug_file = "ns." + std::to_string(i) + ".debug";

            // Initialize each NestedSampler with unique parameters
            samplers_.emplace_back(
                debug,
                output_directory_,
                out_file,
                traj_file,
                walker_file,
                energies_file,
                debug_file,

                interaction_model,

                walklength,
                pressure,
                step_adjust_factor,
                n_samples_per_move_type,
                seed,
                min_volume_per_atom,
                max_volume_per_atom,
                n_walkers,
                n_atoms,
                n_parallel,
                init_min_distance,
                init_min_volume_per_atom,
                init_max_volume_per_atom,
                init_mode,
                cell_min_aspect_ratio,

                // SweepStepDriver parameters
                sweep_ncalls,
                sweep_step_size,
                sweep_step_size_max,
                sweep_min_rate,
                sweep_max_rate,
                // VolumeStepDriver parameters
                volume_ncalls,
                volume_step_size,
                volume_step_size_max,
                volume_min_rate,
                volume_max_rate,
                volume_flat_V_prior,
                // StretchStepDriver parameters
                stretch_ncalls,
                stretch_step_size,
                stretch_step_size_max,
                stretch_min_rate,
                stretch_max_rate,
                // ShearStepDriver parameters
                shear_ncalls,
                shear_step_size,
                shear_step_size_max,
                shear_min_rate,
                shear_max_rate,
                // ToyStepDriver parameters
                toy_atom_ncalls,
                toy_volume_ncalls, 

                adjust_stepsize_interval,
                monitor_accrates_interval,
                traj_interval,
                snapshot_interval,
                append_walkers,

                potential_model
            );
        }

        for (int i = 0; i < num_samplers_; ++i) {
            samplers_[i].initializeWalkers();
        }
    }

    // Function to run all NestedSampler simulations in parallel
    void run_all() {
        
        for (int i_ns_step = 0; i_ns_step < max_iterations_; i_ns_step++) {

            // Perform the MCMC random walks
            #pragma omp parallel for num_threads(num_samplers_)
            for (int i = 0; i < num_samplers_; ++i) {
                auto local_sampler = std::move(samplers_[i]);
                local_sampler.nsIteration();
                samplers_[i] = std::move(local_sampler);
            }


            // Perform the replica-exchange steps
            std::vector<std::vector<WalkerConfig>> walker_pools;
            std::vector<double> all_Emax;
            for (int i = 0; i < num_samplers_; ++i) {
                walker_pools.push_back(
                    std::move(samplers_[i].get_walkers())
                );
                all_Emax.push_back(samplers_[i].emax_);
            }

            exchange_handler.doPressureSwapStep(walker_pools, all_Emax);

            for (int i = 0; i < num_samplers_; ++i) {
                samplers_[i].walkers_= std::move(walker_pools[i]);
            }
            exchange_handler.printAcceptanceRates();

        }
        std::cout << "All NestedSampler instances completed." << std::endl;
    }

private:

    // Set up the output directory
    void setup_output_directory() {
        // Determine the output directory path relative to the current working directory
        output_directory_ = fs::path(working_dir) / "output_data";

        // Create the directory if it doesn't exist
        if (!fs::exists(output_directory_)) {
            fs::create_directories(output_directory_);
            std::cout << "Created output directory: " << output_directory_ << std::endl;
        } else {
            std::cout << "Using existing output directory: " << output_directory_ << std::endl;
        }
    }
};



class ReplicaNestedSamplerMPI {

public:
    bool debug;
    fs::path working_dir_;
    shared_ptr<Logger> out;
    int num_samplers_;                   // Number of NestedSampler instances
    int max_iterations_;                 // Maximum number of iterations per sampler
    unique_ptr<NestedSampler> sampler_;  // Vector of NestedSampler instances
    fs::path output_directory_;          // Path to the output directory
    std::shared_ptr<RNG> main_rng_; 
    unique_ptr<ReplicaExchange> exchange_handler; 
    unique_ptr<MPIHandler> mpi_handler; 
    int mpi_rank_, mpi_size_;            // MPI rank and size
    const int n_atoms;
    const int n_walkers;
    const int walker_data_size;
    const int num_exchange_cycles;
    const int swap_pool_size;
    const int swap_interval;

    // Constructor for ReplicaNestedSamplerMPI
    ReplicaNestedSamplerMPI(
        bool debug,
        string working_dir,
        string log_file,
        int rng_seed,
        int max_iterations,

        shared_ptr<InteractionModelBase> model,

        int walklength,
        vector<double> pressures,
        double step_adjust_factor,
        double n_samples_per_move_type,
        double min_volume_per_atom,
        double max_volume_per_atom,
        int n_walkers,
        int n_atoms,
        int n_parallel,
        double init_min_distance,
        double init_min_volume_per_atom,
        double init_max_volume_per_atom,
        std::string init_mode,
        double cell_min_aspect_ratio,

        // SweepStepDriver parameters
        int sweep_ncalls,
        double sweep_step_size,
        double sweep_step_size_max,
        double sweep_min_rate,
        double sweep_max_rate,

        // VolumeStepDriver parameters
        int volume_ncalls,
        double volume_step_size,
        double volume_step_size_max,
        double volume_min_rate,
        double volume_max_rate,
        bool volume_flat_V_prior,
        
        // StretchStepDriver parameters
        int stretch_ncalls,
        double stretch_step_size,
        double stretch_step_size_max,
        double stretch_min_rate,
        double stretch_max_rate,

        // ShearStepDriver parameters
        int shear_ncalls,
        double shear_step_size,
        double shear_step_size_max,
        double shear_min_rate,
        double shear_max_rate,
        
        // ToyStepDriver parameters
        int toy_atom_ncalls,
        int toy_volume_ncalls,

        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        int traj_interval,
        int snapshot_interval,
        bool append_walkers,

        int num_exchange_cycles,
        int swap_pool_size,
        int swap_interval,

        std::string potential_model

    ) 
        : 
        debug(debug),
        working_dir_(working_dir),
        out(
            make_shared<Logger>((log_file == "") ? "" : working_dir_ / fs::path(log_file))
        ),
        max_iterations_(max_iterations), 
        n_atoms(n_atoms),
        n_walkers(n_walkers),
        walker_data_size(3 * n_atoms + 9 + 2),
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
            throw runtime_error(oss.str());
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

        main_rng_ = make_shared<RNG>(seed);

        exchange_handler = make_unique<ReplicaExchange>(
            out,
            pressures.size(),
            (swap_pool_size < 0) ? n_walkers : swap_pool_size,
            num_exchange_cycles,
            main_rng_,
            pressures
        );

        mpi_handler = make_unique<MPIHandler>(
            mpi_rank_,
            mpi_size_,
            n_atoms,
            (swap_pool_size < 0) ? n_walkers : swap_pool_size,
            walker_data_size
        );

        if (mc == "rejection") {
            sampler_ = make_unique<RejectionNestedSampler>(

            )
        } else if (mc == "mcmc") {
            // Initialize each NestedSampler
            sampler_ = make_unique<NestedSampler>(
                debug,
                output_directory_,
                out_file,
                traj_file,
                walker_file,
                energies_file,
                debug_file,

                model,

                walklength,
                pressure,
                step_adjust_factor,
                n_samples_per_move_type,
                seed,
                min_volume_per_atom,
                max_volume_per_atom,
                n_walkers,
                n_atoms,
                n_parallel,
                init_min_distance,
                init_min_volume_per_atom,
                init_max_volume_per_atom,
                init_mode,
                cell_min_aspect_ratio,

                // SweepStepDriver parameters
                sweep_ncalls,
                sweep_step_size,
                sweep_step_size_max,
                sweep_min_rate,
                sweep_max_rate,
                // VolumeStepDriver parameters
                volume_ncalls,
                volume_step_size,
                volume_step_size_max,
                volume_min_rate,
                volume_max_rate,
                volume_flat_V_prior,
                // StretchStepDriver parameters
                stretch_ncalls,
                stretch_step_size,
                stretch_step_size_max,
                stretch_min_rate,
                stretch_max_rate,
                // ShearStepDriver parameters
                shear_ncalls,
                shear_step_size,
                shear_step_size_max,
                shear_min_rate,
                shear_max_rate,
                // ToyStepDriver parameters
                toy_atom_ncalls,
                toy_volume_ncalls,

                adjust_stepsize_interval,
                monitor_accrates_interval,
                traj_interval,
                snapshot_interval,
                append_walkers,

                potential_model
            );
        }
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