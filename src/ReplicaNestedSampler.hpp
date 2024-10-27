#ifndef ReplicaNestedSampler_HPP
#define ReplicaNestedSampler_HPP

#include <filesystem>
#include "NestedSampler.hpp"
#include <iostream>
#include <chrono>
#include <memory>
#include <vector>
#include <omp.h>

using namespace std;
namespace fs = filesystem;

class ReplicaNestedSampler {

public:
    int num_samplers_;                   // Number of NestedSampler instances
    int max_iterations_;                 // Maximum number of iterations per sampler
    std::vector<unique_ptr<NestedSampler>> samplers_;  // Vector of NestedSampler instances
    fs::path output_directory_;          // Path to the output directory
    
    // Constructor for ReplicaNestedSampler
    ReplicaNestedSampler(
        int num_samplers,
        int max_iterations,
        int walklength,
        double base_pressure,
        double pressure_increment,
        double step_adjust_factor,
        double n_samples_per_move_type,
        double min_volume_per_atom,
        double max_volume_per_atom,
        unsigned int n_walkers,
        unsigned int n_atoms,
        unsigned int n_parallel,
        double min_distance,
        double volume_ncalls,
        double volume_step_size,
        double volume_step_size_max,
        double volume_min_rate,
        double volume_max_rate,
        bool volume_flat_V_prior,
        double sweep_ncalls,
        double sweep_step_size,
        double sweep_step_size_max,
        double sweep_min_rate,
        double sweep_max_rate,
        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        bool snapshot_interval
    ) 
        : num_samplers_(num_samplers), max_iterations_(max_iterations) 
    {   
        unsigned int requested_cores = n_parallel * num_samplers;
        unsigned int max_threads = std::thread::hardware_concurrency();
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
            double pressure = base_pressure + i * pressure_increment;  // Unique pressure for each sampler
            unsigned int rng_seed = 42 + i;  // Unique RNG seed for each sampler

            // Construct unique filenames for each simulation
            std::string out_file = "ns_" + std::to_string(i) + ".out";
            std::string traj_file = "traj_" + std::to_string(i) + ".dat";
            std::string walker_file = "walkers_" + std::to_string(i) + ".dat";
            std::string energies_file = "energies_" + std::to_string(i) + ".dat";

            // Initialize each NestedSampler with unique parameters
            samplers_.emplace_back(std::make_unique<NestedSampler>(
                output_directory_,
                out_file,
                traj_file,
                walker_file,
                energies_file,
                walklength,
                pressure,
                step_adjust_factor,
                n_samples_per_move_type,
                rng_seed,
                min_volume_per_atom,
                max_volume_per_atom,
                n_walkers,
                n_atoms,
                n_parallel,
                min_distance,
                volume_ncalls,
                volume_step_size,
                volume_step_size_max,
                volume_min_rate,
                volume_max_rate,
                volume_flat_V_prior,
                sweep_ncalls,
                sweep_step_size,
                sweep_step_size_max,
                sweep_min_rate,
                sweep_max_rate,
                adjust_stepsize_interval,
                monitor_accrates_interval,
                snapshot_interval
            ));
        }

        for (int i = 0; i < num_samplers_; ++i) {
            samplers_[i]->initializeWalkers();
        }
    }

    // Function to run all NestedSampler simulations in parallel
    void run_all() {

        for (int i_ns_step = 0; i_ns_step < max_iterations_; i_ns_step++) {
            #pragma omp parallel for num_threads(num_samplers_)
            for (int i = 0; i < num_samplers_; ++i) {
                auto start = std::chrono::high_resolution_clock::now();
                samplers_[i]->nsIteration();
                auto end = std::chrono::high_resolution_clock::now();
                std::chrono::duration<double> duration = end - start;
                std::cout   << "Running NestedSampler instance " 
                            << i << " took " << duration.count()
                            << std::endl;
            }
        }
        std::cout << "All NestedSampler instances completed." << std::endl;
    }

private:

    // Set up the output directory
    void setup_output_directory() {
        // Determine the output directory path relative to the current working directory
        output_directory_ = fs::current_path() / "output_data";

        // Create the directory if it doesn't exist
        if (!fs::exists(output_directory_)) {
            fs::create_directories(output_directory_);
            std::cout << "Created output directory: " << output_directory_ << std::endl;
        } else {
            std::cout << "Using existing output directory: " << output_directory_ << std::endl;
        }
    }
};

#endif // ReplicaNestedSampler_HPP