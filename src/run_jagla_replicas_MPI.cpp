#include "NestedSampler.hpp"
#include "ReplicaExchange.hpp"
#include <filesystem>
#include <iostream>
#include <chrono>
#include <memory>
#include <vector>
#include <mpi.h>
#include <iostream>
#include <filesystem>
#include <string>
#include "argparse_setup.hpp" // Include the Argparse header
#include "RNG.hpp"
#include <valgrind/callgrind.h>

using namespace std;
namespace fs = filesystem;

class ReplicaNestedSamplerMPI {

public:
    int num_samplers_;                   // Number of NestedSampler instances
    int max_iterations_;                 // Maximum number of iterations per sampler
    std::vector<NestedSampler> samplers_;  // Vector of NestedSampler instances
    fs::path output_directory_;          // Path to the output directory
    std::shared_ptr<RNG> rng_; 
    ReplicaExchange exchange_handler; 
    string working_dir; 
    int mpi_rank_, mpi_size_;            // MPI rank and size
    const int n_atoms;
    const int n_walkers;
    const int walker_data_size;

    // Constructor for ReplicaNestedSamplerMPI
    ReplicaNestedSamplerMPI(
        bool debug,
        string working_dir,
        int rng_seed,
        int max_iterations,
        int walklength,
        vector<double> pressures,
        double step_adjust_factor,
        double n_samples_per_move_type,
        double min_volume_per_atom,
        double max_volume_per_atom,
        unsigned int n_walkers,
        unsigned int n_atoms,
        int n_parallel,
        double min_distance,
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

        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        int traj_interval,
        int snapshot_interval,

        int num_exchange_cycles
    ) 
        : max_iterations_(max_iterations), 
        exchange_handler(
            pressures.size(),
            n_walkers,
            num_exchange_cycles,
            make_shared<RNG>(rng_seed),
            pressures
        ),
        working_dir(working_dir),
        n_atoms(n_atoms),
        n_walkers(n_walkers),
        walker_data_size(3 * n_atoms + 9 + 2)
    {
        // Set up the output directory
        setup_output_directory();

        // Initialize MPI
        MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank_);
        MPI_Comm_size(MPI_COMM_WORLD, &mpi_size_);

        num_samplers_ = pressures.size();

        // Divide samplers among MPI processes
        int samplers_per_process = num_samplers_ / mpi_size_;
        int remainder = num_samplers_ % mpi_size_;
        int start_index = mpi_rank_ * samplers_per_process + min(mpi_rank_, remainder);
        int end_index = start_index + samplers_per_process + (mpi_rank_ < remainder ? 1 : 0);

        // Initialize NestedSampler instances for this MPI process
        for (int i = start_index; i < end_index; ++i) {
            double pressure = pressures[i];
            unsigned int seed = rng_seed + i;

            // Construct unique filenames for each simulation
            std::string out_file = "ns." + std::to_string(i) + ".out";
            std::string traj_file = "ns." + std::to_string(i) + ".traj";
            std::string walker_file = "ns." + std::to_string(i) + ".walkers";
            std::string energies_file = "ns." + std::to_string(i) + ".energies";
            std::string debug_file = "ns." + std::to_string(i) + ".debug";

            // Initialize each NestedSampler
            samplers_.emplace_back(
                debug,
                output_directory_,
                out_file,
                traj_file,
                walker_file,
                energies_file,
                debug_file,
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
                min_distance,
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

                adjust_stepsize_interval,
                monitor_accrates_interval,
                traj_interval,
                snapshot_interval
            );
            cout << "Initialized NestedSampler index " << i << endl; 
        }

        for (auto& sampler : samplers_) {
            sampler.initializeWalkers();
        }

        
    }

    // Function to run all NestedSampler simulations using MPI
    void run_all() {

        cout << "Starting replica-exchange NS run" << endl;

        double total_iteration_time = 0.0;
        double total_communication_time = 0.0;

        for (int i_ns_step = 0; i_ns_step < max_iterations_; ++i_ns_step) {
            // Perform the MCMC random walks

            auto iteration_start = std::chrono::high_resolution_clock::now();
            for (auto& sampler : samplers_) {
                sampler.nsIteration();
            }
            auto iteration_end = std::chrono::high_resolution_clock::now();
            auto iteration_time = std::chrono::duration<double>(iteration_end - iteration_start).count();
            total_iteration_time += iteration_time;

            // Start timing the communication
            auto communication_start = std::chrono::high_resolution_clock::now();

            // Collect all WalkerConfig objects from all simulations
            std::vector<std::vector<WalkerConfig>> local_walker_pools;
            for (auto& sampler : samplers_) {
                local_walker_pools.push_back(sampler.get_walkers());
            }

            // Serialize local walker pools
            std::vector<double> flat_local_data;
            for (const auto& pool : local_walker_pools) {
                for (const auto& walker : pool) {
                    std::vector<double> serialized = walker.serialize();
                    flat_local_data.insert(flat_local_data.end(), serialized.begin(), serialized.end());
                }
            }

            // Gather serialized data sizes from all processes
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

            // Perform replica exchange on the root process
            std::vector<std::vector<WalkerConfig>> global_walker_pools;
            if (mpi_rank_ == 0) {
                // Deserialize the data into global walker pools
                int index = 0;
                for (int i = 0; i < mpi_size_; ++i) {
                    std::vector<WalkerConfig> pool;
                    for (int j = 0; j < all_data_sizes[i] / walker_data_size; ++j) {
                        WalkerConfig walker(n_atoms);
                        walker.deserialize(flat_global_data, n_atoms);
                        pool.push_back(walker);
                        index += walker_data_size;
                    }
                    global_walker_pools.push_back(pool);
                }

                // Perform the replica exchange using the exchange_handler
                std::vector<double> Emax; // Collect Emax values from samplers for each replica
                for (auto& sampler : samplers_) {
                    Emax.push_back(sampler.emax_); // Assumes getEmax() returns the Emax for a sampler
                }
                exchange_handler.doPressureSwapStep(global_walker_pools, Emax);
            }

            // Serialize global walker pools for redistribution
            if (mpi_rank_ == 0) {
                flat_global_data.clear();
                for (const auto& pool : global_walker_pools) {
                    for (const auto& walker : pool) {
                        std::vector<double> serialized = walker.serialize();
                        flat_global_data.insert(flat_global_data.end(), serialized.begin(), serialized.end());
                    }
                }
            }

            // Broadcast the total size of the data to all processes
            MPI_Bcast(&total_data_size, 1, MPI_INT, 0, MPI_COMM_WORLD);

            // Scatter the modified walker data to all processes
            std::vector<double> flat_local_data_recv(local_data_size);
            MPI_Scatterv(flat_global_data.data(), all_data_sizes.data(), displacements.data(),
                        MPI_DOUBLE, flat_local_data_recv.data(), local_data_size, MPI_DOUBLE, 0, MPI_COMM_WORLD);

            // Deserialize the data back into local walker pools
            local_walker_pools.clear();
            int index = 0;
            for (size_t i = 0; i < samplers_.size(); ++i) {
                std::vector<WalkerConfig> pool;
                for (int j = 0; j < n_walkers; ++j) {
                    WalkerConfig walker(n_atoms);
                    walker.deserialize(flat_local_data_recv, n_atoms);
                    pool.push_back(walker);
                    index += walker_data_size;
                }
                samplers_[i].walkers_ = pool; // Assumes set_walkers() updates the walkers in a sampler
            }

            // End timing the communication
            auto communication_end = std::chrono::high_resolution_clock::now();
            auto communication_time = std::chrono::duration<double>(communication_end - communication_start).count();
            total_communication_time += communication_time;

            if (mpi_rank_ == 0) {
                std::cout << "iteration time: " << iteration_time << " seconds" << std::endl;
                std::cout << "communication time: " << communication_time << " seconds" << std::endl;
                exchange_handler.printAcceptanceRates();
            }

        }

        if (mpi_rank_ == 0) {
            std::cout << "All NestedSampler instances completed." << std::endl;
            std::cout << "Total iteration time: " << total_iteration_time << " seconds" << std::endl;
            std::cout << "Total communication time: " << total_communication_time << " seconds" << std::endl;
        }
    }

private:
    // Set up the output directory
    void setup_output_directory() {
        output_directory_ = fs::path(working_dir) / "output_data";
        if (!fs::exists(output_directory_)) {
            fs::create_directories(output_directory_);
            if (mpi_rank_ == 0) {
                std::cout << "Created output directory: " << output_directory_ << std::endl;
            }
        } else if (mpi_rank_ == 0) {
            std::cout << "Using existing output directory: " << output_directory_ << std::endl;
        }
    }
};


int main(int argc, char* argv[]) {
    // Initialize MPI
    MPI_Init(&argc, &argv);

    // Get the MPI rank and size
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Initialize argument parser
    argparse::ArgumentParser program("NestedSampler Runner");
    setupArgumentParser(program);

    try {
        // Parse the arguments
        program.parse_args(argc, argv);
    }
    catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }


    // Extract arguments
    bool debug = program.get<bool>("--debug");
    std::string working_dir = program.get<std::string>("--working_dir");
    int walklength = program.get<int>("--walklength");
    std::vector<double> pressures = parse_pressures(program.get<std::string>("--pressures"));
    double step_adjust_factor = program.get<double>("--step_adjust_factor");
    int n_samples_per_move_type = program.get<int>("--n_samples_per_move_type");
    unsigned int rng_seed = program.get<unsigned int>("--rng_seed");
    double min_volume_per_atom = program.get<double>("--min_volume_per_atom");
    double max_volume_per_atom = program.get<double>("--max_volume_per_atom");

    // unsigned int n_replicas = program.get<unsigned int>("--n_replicas");
    unsigned int n_walkers = program.get<unsigned int>("--n_walkers");
    unsigned int n_atoms = program.get<unsigned int>("--n_atoms");
    unsigned int n_parallel = program.get<unsigned int>("--n_parallel");
    double min_distance = program.get<double>("--min_distance");
    double cell_min_aspect_ratio = program.get<double>("--cell_min_aspect_ratio");

    // VolumeStepDriver parameters
    double volume_ncalls = program.get<int>("--volume_ncalls");
    double volume_step_size = program.get<double>("--volume_step_size");
    double volume_step_size_max = program.get<double>("--volume_step_size_max");
    double volume_min_rate = program.get<double>("--volume_min_rate");
    double volume_max_rate = program.get<double>("--volume_max_rate");
    bool volume_flat_V_prior = program.get<bool>("--volume_flat_V_prior");

    // StretchStepDriver parameters
    double stretch_ncalls = program.get<int>("--stretch_ncalls");
    double stretch_step_size = program.get<double>("--stretch_step_size");
    double stretch_step_size_max = program.get<double>("--stretch_step_size_max");
    double stretch_min_rate = program.get<double>("--stretch_min_rate");
    double stretch_max_rate = program.get<double>("--stretch_max_rate");

    // ShearStepDriver parameters
    double shear_ncalls = program.get<int>("--shear_ncalls");
    double shear_step_size = program.get<double>("--shear_step_size");
    double shear_step_size_max = program.get<double>("--shear_step_size_max");
    double shear_min_rate = program.get<double>("--shear_min_rate");
    double shear_max_rate = program.get<double>("--stretch_max_rate");

    // SweepStepDriver parameters
    double sweep_ncalls = program.get<int>("--sweep_ncalls");
    double sweep_step_size = program.get<double>("--sweep_step_size");
    double sweep_step_size_max = program.get<double>("--sweep_step_size_max");
    double sweep_min_rate = program.get<double>("--sweep_min_rate");
    double sweep_max_rate = program.get<double>("--sweep_max_rate");

    int n_iterations = program.get<int>("--n_iterations");
    int adjust_stepsize_interval = program.get<int>("--adjust_stepsize_interval");
    int monitor_accrates_interval = program.get<int>("--monitor_accrates_interval");
    int traj_interval = program.get<int>("--traj_interval");
    int snapshot_interval = program.get<int>("--snapshot_interval");
    int num_exchange_cycles = program.get<int>("--num_exchange_cycles");
    
    // Initialize NestedSampler with parsed arguments
    try {
        ReplicaNestedSamplerMPI sampler(
            debug,
            working_dir,
            rng_seed,
            // n_replicas,
            n_iterations,
            walklength,
            pressures,
            step_adjust_factor,
            n_samples_per_move_type,
            min_volume_per_atom,
            max_volume_per_atom,
            n_walkers,
            n_atoms,
            n_parallel,
            min_distance,
            cell_min_aspect_ratio,

            sweep_ncalls,
            sweep_step_size,
            sweep_step_size_max,
            sweep_min_rate,
            sweep_max_rate,
            
            volume_ncalls,
            volume_step_size,
            volume_step_size_max,
            volume_min_rate,
            volume_max_rate,
            volume_flat_V_prior,

            stretch_ncalls,
            stretch_step_size,
            stretch_step_size_max,
            stretch_min_rate,
            stretch_max_rate,

            shear_ncalls,
            shear_step_size,
            shear_step_size_max,
            shear_min_rate,
            shear_max_rate,

            adjust_stepsize_interval,
            monitor_accrates_interval,
            traj_interval,
            snapshot_interval,

            num_exchange_cycles
        );

        sampler.run_all();
    } catch (const std::exception& e) {
        if (mpi_rank == 0) {
            std::cerr << "Error initializing NestedSampler: " << e.what() << std::endl;
        }
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (mpi_rank == 0) {
        std::cout << "Nested sampling completed successfully!" << std::endl;
    }

    // Finalize MPI
    MPI_Finalize();
    return 0;
}


