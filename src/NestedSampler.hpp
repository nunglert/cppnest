#ifndef NESTED_SAMPLER_HPP
#define NESTED_SAMPLER_HPP

#include <memory>
#include <iostream>
#include <fstream>
#include <vector>
#include <Eigen/Dense>
#include "StructureOutput.hpp"
#include "MCMCHandler.hpp"
#include "InteractionModel.hpp"
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "MCMoves.hpp"

class NestedSampler {
private:
    std::shared_ptr<RNG> rng_;                   // Random number generator
    std::shared_ptr<JaglaModel> jagla_model_;   // Interaction model (JaglaModel)
    std::shared_ptr<StructureOutput> structure_output_; // Structure output handler
    MCMCHandler mcmc_handler_;                   // MCMC handler
    StepsizeHandler stepsize_handler_;           // Step size handler

    std::vector<WalkerConfig> walkers_;          // List of walkers (configurations)
    std::vector<double> walker_energies_;        // Energies of walkers
    std::vector<WalkerConfig> samples_;          // Collected samples for analysis
    std::vector<double> sample_energies_;        // Energies of collected samples

    int n_atoms;
    double emax_;                                // Maximum energy in the current iteration
    int iterations_ = 0;                         // Iteration counter
    int adjust_stepsize_interval_ = 100;         // Interval to adjust stepsizes

public:
    // Constructor for NestedSampler
    NestedSampler(
        const std::string& output_filename, // For StructureOutput
        int walklength,                     // For MCMCHandler
        double pressure,                    // For JaglaModel
        int step_adjust_factor,             // For StepsizeHandler
        unsigned int rng_seed,              // For RNG

        double min_volume_per_atom,
        double max_volume_per_atom,
        int n_atoms,


        // VolumeStepDriver parameters
        double volume_step_size,
        double volume_step_size_max,
        double volume_min_rate,
        double volume_max_rate,
        bool volume_flat_V_prior,

        // SweepStepDriver parameters
        double sweep_step_size,
        double sweep_step_size_max,
        double sweep_min_rate,
        double sweep_max_rate
    )
        : rng_(std::make_shared<RNG>(rng_seed)),
          jagla_model_(std::make_shared<JaglaModel>(pressure)),
          structure_output_(std::make_shared<StructureOutput>(output_filename)),
          mcmc_handler_(walklength, *rng_),
          stepsize_handler_(step_adjust_factor),
          n_atoms(n_atoms)
    {
        // Initialize VolumeStepDriver
        auto volume_step = std::make_shared<VolumeStepDriver>(
            jagla_model_,                  // Interaction model
            1,                             // Number of calls (default to 1, you can adjust as needed)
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
            1,                             // Number of calls (default to 1, you can adjust as needed)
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

        // Initialize the random walker configurations
        walkers_.clear();
        walker_energies_.clear();
    }

    // Method to initialize walkers
    void initializeWalkers(
        int n_walkers, 
        const Eigen::MatrixXd& initial_positions, 
        const Eigen::Matrix3d& initial_cell
    ) {
        walkers_.clear();
        walker_energies_.clear();

        Eigen::DiagonalMatrix<double, 3> intial_cell(1., 1., 1.);

        // Initialize random walkers
        for (int i = 0; i < n_walkers; ++i) {
            double energy = evaluateEnergy(initial_positions, initial_cell);
            WalkerConfig walker(initial_positions, initial_cell, energy);
            walkers_.push_back(walker);
            walker_energies_.push_back(energy);
        }

        // Determine initial Emax
        emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());
    }

    // Perform an iteration of nested sampling
    void nsIteration() {
        // Identify the walker with the highest energy (worst walker)
        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        int worst_index = std::distance(walker_energies_.begin(), max_energy_it);
        double worst_energy = *max_energy_it;

        // Store the worst walker for sampling
        samples_.push_back(walkers_[worst_index]);
        sample_energies_.push_back(worst_energy);

        // Clone another walker to replace the worst one
        int clone_index = rng_->random_int(0, walkers_.size() - 1);
        WalkerConfig walker_to_walk = walkers_[clone_index];

        // Adjust stepsizes if necessary
        if (iterations_ % adjust_stepsize_interval_ == 0) {
            adjustStepSizes();
        }

        // Perform the random walk
        mcmc_handler_.perform_random_walk(walker_to_walk, worst_energy);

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
        // Adjust stepsizes for volume and atom moves
        std::cout << "... Adjusting stepsizes" << std::endl;
        mcmc_handler_.initialize();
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
        for (int i = 0; i < max_iterations; ++i) {
            nsIteration();

            if (i > 100 && checkConvergence()) {
                std::cout << "Convergence reached after " << i << " iterations." << std::endl;
                break;
            }
        }

        std::cout << "Nested sampling completed." << std::endl;
    }

    // Helper function to evaluate energy using the interaction model
    double evaluateEnergy(const Eigen::MatrixXd& positions, const Eigen::Matrix3d& cell) {
        WalkerConfig walker(positions, cell, 0.0);
        jagla_model_->eval_energy(walker);
        return walker.energy;
    }
};

#endif // NESTED_SAMPLER_HPP
