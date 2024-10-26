#ifndef NESTED_SAMPLER_HPP
#define NESTED_SAMPLER_HPP

#include <memory>
#include <iostream>
#include <fstream>
#include <vector>
#include <Eigen/Dense>
#include <thread>
#include <mutex>
#include "MCMCHandler.hpp"
#include "StructureOutput.hpp"
#include "InteractionModel.hpp"
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "MCMoves.hpp"
#include "WalkerInitialization.hpp"

class NestedSampler {
private:
    std::shared_ptr<RNG> rng_;                   // Random number generator
    std::shared_ptr<JaglaModel> jagla_model_;   // Interaction model (JaglaModel)
    std::shared_ptr<StructureOutput> structure_output_; // Structure output handler
    std::shared_ptr<EnergiesFileHandler> energies_output_; // Structure output handler
    MCMCHandler mcmc_handler_;                   // MCMC handler
    StepsizeHandler stepsize_handler_;           // Step size handler
    InitializeWalkers walker_initializer_;       // Walker initializer

    std::vector<WalkerConfig> walkers_;          // List of walkers (configurations)
    std::vector<double> walker_energies_;        // Energies of walkers
    // std::vector<WalkerConfig> samples_;          // Collected samples for analysis
    std::vector<double> sample_energies_;        // Energies of collected samples

    int n_walkers;
    int n_atoms;
    int n_parallel;
    double emax_;                                // Maximum energy in the current iteration
    int iterations_ = 0;                         // Iteration counter
    int adjust_stepsize_interval_ = 100;         // Interval to adjust stepsizes
    int monitor_accrates_interval_ = 10;         // Interval to adjust stepsizes
    double min_distance_;

    std::mutex walker_mutex;

public:
    // Constructor for NestedSampler
    NestedSampler(
        const std::string& traj_file, // For StructureOutput
        const std::string& energies_file, // For StructureOutput
        int walklength,                     // For MCMCHandler
        double pressure,                    // For JaglaModel
        int step_adjust_factor,             // For StepsizeHandler
        unsigned int rng_seed,              // For RNG
        double min_volume_per_atom,
        double max_volume_per_atom,
        int n_walkers,                     
        int n_atoms,
        double min_distance,                // Minimum allowed distance between atoms
        // VolumeStepDriver parameters
        double volume_ncalls,
        double volume_step_size,
        double volume_step_size_max,
        double volume_min_rate,
        double volume_max_rate,
        bool volume_flat_V_prior,
        // SweepStepDriver parameters
        double sweep_ncalls,
        double sweep_step_size,
        double sweep_step_size_max,
        double sweep_min_rate,
        double sweep_max_rate
    )
    : 
    rng_(std::make_shared<RNG>(rng_seed)),
    jagla_model_(std::make_shared<JaglaModel>(pressure)),
    structure_output_(std::make_shared<StructureOutput>(traj_file)),
    energies_output_(
        std::make_shared<EnergiesFileHandler>(
            energies_file,
            n_walkers,
            1,
            n_atoms,
            volume_flat_V_prior
        )
    ),
    mcmc_handler_(*rng_, walklength),
    stepsize_handler_(*rng_, step_adjust_factor),
    walker_initializer_(*rng_, max_volume_per_atom, min_distance),
    n_walkers(n_walkers),
    n_atoms(n_atoms),
    min_distance_(min_distance)
    {
        // Initialize VolumeStepDriver
        auto volume_step = std::make_shared<VolumeStepDriver>(
            jagla_model_,                  // Interaction model
            volume_ncalls,
            volume_step_size,
            volume_step_size_max,
            volume_min_rate,
            volume_max_rate,
            *rng_,                         // RNG
            volume_flat_V_prior,
            min_volume_per_atom,
            max_volume_per_atom
        );

        // Initialize SweepStepDriver
        auto sweep_step = std::make_shared<SweepStepDriver>(
            jagla_model_,                  // Interaction model
            sweep_ncalls,
            sweep_step_size,
            sweep_step_size_max,
            sweep_min_rate,
            sweep_max_rate,
            *rng_,                         // RNG
            n_atoms
        );

        // Register steps with MCMCHandler
        mcmc_handler_.register_move(volume_step);
        mcmc_handler_.register_move(sweep_step);
        mcmc_handler_.initialize();

        // Initialize the random walker configurations
        walkers_.clear();
        walker_energies_.clear();
    }

    // Method to initialize walkers using InitializeWalkers
    void initializeWalkers() {
        walkers_.clear();
        walker_energies_.clear();

        // Initialize random walkers
        for (int i = 0; i < n_walkers; ++i) {
            auto walker = walker_initializer_.generate_walker(n_atoms);
            jagla_model_->eval_energy(walker);
            if (isinf(walker.energy)) {
                structure_output_->saveWalkerConfig(walker, "failed_init.txt");
                throw runtime_error("Inf energy in initialization!");
            }
            walkers_.push_back(walker);
            walker_energies_.push_back(walker.energy);
        }

        // Determine initial Emax
        emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());
    }

    // // Perform an iteration of nested sampling
    // void nsIteration() {
    //     // Identify the walker with the highest energy (worst walker)
    //     if (iterations_ % monitor_accrates_interval_ == 0) {
    //         mcmc_handler_.print_acc_rates();
    //     }
    //     // Adjust stepsizes if necessary
    //     if (iterations_ % adjust_stepsize_interval_ == 0) {
    //         adjustStepSizes();
    //     }

    //     auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
    //     int worst_index = std::distance(walker_energies_.begin(), max_energy_it);
    //     double worst_energy = *max_energy_it;

    //     // Store the worst walker for sampling
    //     // samples_.push_back(walkers_[worst_index]);
    //     sample_energies_.push_back(worst_energy);

    //     // Save the worst walker to the output file
    //     structure_output_->saveWalkerConfig(walkers_[worst_index]);
    //     energies_output_->writeIterationData(
    //         iterations_, worst_energy, walkers_[worst_index].volume
    //     );

    //     // Clone another walker to replace the worst one
    //     int clone_index = rng_->random_int(0, walkers_.size() - 1);
    //     WalkerConfig walker_to_walk = walkers_[clone_index];

    //     // Perform the random walk
    //     bool success = mcmc_handler_.perform_random_walk(walker_to_walk, worst_energy);
    //     if (!success) {
    //         structure_output_->saveWalkerConfig(walker_to_walk, "failed_random_walk.txt");
    //         throw runtime_error("Inf energy in random walk!");
    //     }

    //     auto en = walker_to_walk.energy;
    //     jagla_model_->eval_energy(walker_to_walk);
    //     if (not (walker_to_walk.energy - en < 1.e-8)) {
    //         [[maybe_unused]] auto lel = isinf(en);
    //         throw runtime_error("Energy not conserved!");
    //     }
        

    //     // Replace the worst walker with the modified walker
    //     walkers_[worst_index] = walker_to_walk;
    //     walker_energies_[worst_index] = walker_to_walk.energy;

    //     // Update Emax
    //     emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());

    //     // Increment the iteration count
    //     iterations_++;
    // }

    void NestedSampler::nsIteration() {
        // Identify the walker with the highest energy (worst walker)
        if (iterations_ % monitor_accrates_interval_ == 0) {
            mcmc_handler_.print_acc_rates();
        }
        // Adjust stepsizes if necessary
        if (iterations_ % adjust_stepsize_interval_ == 0) {
            adjustStepSizes();
        }

        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        int worst_index = std::distance(walker_energies_.begin(), max_energy_it);
        double worst_energy = *max_energy_it;

        // Store the worst walker for sampling
        sample_energies_.push_back(worst_energy);

        // Save the worst walker to the output file
        structure_output_->saveWalkerConfig(walkers_[worst_index]);
        energies_output_->writeIterationData(iterations_, worst_energy, walkers_[worst_index].volume);

        // Clone another walker to replace the worst one
        int clone_index;
        do {
            clone_index = rng_->random_int(0, walkers_.size() - 1);
        } while (clone_index == worst_index);
        vector<int> walk_indices;
        for (int i; i < n_parallel; i++) {
            while (clone_index == worst_index) {
                clone_index = rng_->random_int(0, walkers_.size() - 1);
            }
        }

        // int clone_index = rng_->random_int(0, walkers_.size() - 1);
        WalkerConfig walker_to_walk = walkers_[clone_index];

        // Function to handle a single walk in a thread
        auto walk_function = [&](WalkerConfig& local_walker, double local_emax) {
            bool success = mcmc_handler_.perform_random_walk(local_walker, local_emax);
            if (!success) {
                structure_output_->saveWalkerConfig(local_walker, "failed_random_walk.txt");
                throw runtime_error("Inf energy in random walk!");
            }

            std::lock_guard<std::mutex> guard(walker_mutex);
            double en = local_walker.energy;
            jagla_model_->eval_energy(local_walker);
            if (not (local_walker.energy - en < 1.e-8)) {
                throw runtime_error("Energy not conserved!");
            }
        };

        // Launch parallel walks for each walker
        std::vector<std::thread> threads;
        for (int i = 0; i < n_walkers; ++i) {
            if (i == worst_index) continue;  // Skip the worst walker to be replaced

            threads.emplace_back(
                walk_function, 
                std::ref(walkers_[i]), 
                worst_energy
            );
        }

        // Wait for all threads to complete
        for (auto& thread : threads) {
            if (thread.joinable()) {
                thread.join();
            }
        }

        // Replace the worst walker with the modified walker
        walkers_[worst_index] = walker_to_walk;
        walker_energies_[worst_index] = walker_to_walk.energy;

        // Update Emax
        emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());

        // Increment the iteration count
        iterations_++;
    }

    // Function to adjust stepsizes based on acceptance rates
    void adjustStepSizes() {
        std::cout << "... Adjusting stepsizes" << std::endl;

        // Loop through all registered moves and adjust their step sizes
        for (const auto& move : mcmc_handler_.get_moves()) {
            stepsize_handler_.full_auto_adjust(move, walkers_, emax_);
            // auto acc_rate = move->calculate_acceptance_rate();
            // stepsize_handler_.adjust(move, acc_rate);
        }
    }

    // Check if convergence is achieved
    bool checkConvergence(double tolerance = 1e-6) {
        if (sample_energies_.size() < 100) {
            return false; // Not enough samples for convergence check
        }

        // Calculate the mean of the last 100 energies
        double sum = std::accumulate(sample_energies_.end() - 100, sample_energies_.end(), 0.0);
        double mean = sum / 100.0;

        // Convergence criteria
        return std::abs(sample_energies_.back() - mean) < tolerance;
    }

    // Run the nested sampling process
    void run(int max_iterations) {
        cout << "... Initializing walkers" << endl;
        initializeWalkers(); 

        cout << "... Starting nested sampling loop" << endl;
        for (int i = 0; i < max_iterations; ++i) {
            nsIteration();

            if (i > 100 && checkConvergence()) {
                std::cout << "Convergence reached after " << i << " iterations." << std::endl;
                break;
            }
        }

        std::cout << "Nested sampling completed." << std::endl;
    }

    // const std::vector<WalkerConfig>& get_samples() const {
    //     return samples_;
    // }

    const std::vector<WalkerConfig>& get_walkers() const {
        return walkers_;
    }
};

#endif // NESTED_SAMPLER_HPP
