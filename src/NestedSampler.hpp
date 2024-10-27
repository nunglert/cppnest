#ifndef NESTED_SAMPLER_HPP
#define NESTED_SAMPLER_HPP

#include <filesystem>
#include <memory>
#include <iostream>
#include <fstream>
#include <vector>
#include <Eigen/Dense>
#include <thread>
#include <mutex>
#include <omp.h>
#include "MCMCHandler.hpp"
#include "StructureOutput.hpp"
#include "InteractionModel.hpp"
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "MCMoves.hpp"
#include "WalkerInitialization.hpp"
#include "Logger.hpp"

namespace fs = std::filesystem;


class NestedSampler {
private:
    fs::path working_dir_;
    Logger out;
    string walker_file;
    std::shared_ptr<StructureOutput> structure_output_; // Structure output handler
    std::shared_ptr<EnergiesFileHandler> energies_output_; // Structure output handler
    std::shared_ptr<RNG> rng_;                   // Random number generator
    std::shared_ptr<JaglaModel> jagla_model_;   // Interaction model (JaglaModel)
    std::vector<MCMCHandler> handlers_;
    StepsizeHandler stepsize_handler_;           // Step size handler
    InitializeWalkers walker_initializer_;       // Walker initializer

    std::vector<WalkerConfig> walkers_;          // List of walkers (configurations)
    std::vector<double> walker_energies_;        // Energies of walkers
    std::vector<double> sample_energies_;        // Energies of collected samples

    int n_walkers;
    int n_atoms;
    int n_parallel;
    double emax_;                                // Maximum energy in the current iteration
    double min_distance_;
    double cell_min_aspect_ratio_;

    int adjust_stepsize_interval_;         // Interval to adjust stepsizes
    int monitor_accrates_interval_;         // Interval to adjust stepsizes
    int snapshot_interval_;         // Interval to adjust stepsizes

    int iterations_ = 0;                         // Iteration counter

    std::mutex walker_mutex;

public:
    // Constructor for NestedSampler
    NestedSampler(
        string working_dir,
        const string& out_file,
        const string& traj_file, 
        const string& walker_file, 
        const string& energies_file, 
        int walklength,                     
        double pressure,                    
        double step_adjust_factor,             
        double n_samples_per_move_type,             
        unsigned int rng_seed,              
        double min_volume_per_atom,
        double max_volume_per_atom,
        unsigned int n_walkers,                     
        unsigned int n_atoms,
        unsigned int n_parallel,
        double min_distance,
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

        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        int snapshot_interval
    )
    : 
    working_dir_(working_dir),
    out(working_dir_ / fs::path(out_file)),
    walker_file(walker_file),
    structure_output_(
        std::make_shared<StructureOutput>(
            working_dir_ / fs::path(traj_file)
        )
    ),
    energies_output_(
        std::make_shared<EnergiesFileHandler>(
            working_dir_ / fs::path(energies_file),
            n_walkers,
            1,
            n_atoms,
            volume_flat_V_prior
        )
    ),
    rng_(std::make_shared<RNG>(rng_seed)),
    jagla_model_(std::make_shared<JaglaModel>(pressure)),
    stepsize_handler_(out, *rng_, step_adjust_factor, n_samples_per_move_type),
    walker_initializer_(*rng_, max_volume_per_atom, min_distance),
    n_walkers(n_walkers),
    n_atoms(n_atoms),
    n_parallel(n_parallel),
    min_distance_(min_distance),
    adjust_stepsize_interval_(adjust_stepsize_interval),
    monitor_accrates_interval_(monitor_accrates_interval),
    snapshot_interval_(snapshot_interval)
    {   
        if (n_parallel > std::thread::hardware_concurrency()) {
            throw runtime_error("Can not have more paralell walks than available cores!");
        }

        // Initialize each MCMCHandler with distinct parameters
        for (unsigned int i = 0; i < n_parallel; ++i) {
            
            // auto sub_rng = std::make_shared<RNG>(rng_->split());
            auto sub_rng = rng_->split();
            MCMCHandler handler(
                move(sub_rng),
                walklength,
                n_parallel
            );

            if (sweep_ncalls > 0) {
                auto sweep_step = std::make_shared<SweepStepDriver>(
                    jagla_model_,
                    sweep_ncalls,
                    sweep_step_size,
                    sweep_step_size_max,
                    sweep_min_rate,
                    sweep_max_rate,
                    *rng_,
                    n_atoms
                );
                handler.register_move(sweep_step);
            }

            if (volume_ncalls > 0) {
                auto volume_step = std::make_shared<VolumeStepDriver>(
                    jagla_model_,
                    volume_ncalls,
                    volume_step_size,
                    volume_step_size_max,
                    volume_min_rate,
                    volume_max_rate,
                    *rng_,
                    volume_flat_V_prior,
                    min_volume_per_atom,
                    max_volume_per_atom
                );
                handler.register_move(volume_step);
            }

            if (stretch_ncalls > 0) {
                auto stretch_step = std::make_shared<StretchStepDriver>(
                    jagla_model_,
                    volume_step_size,
                    volume_step_size,
                    volume_step_size_max,
                    volume_min_rate,
                    volume_max_rate,
                    *rng_,
                    cell_min_aspect_ratio
                );
                handler.register_move(stretch_step);
            }

            if (shear_ncalls > 0) {
                auto shear_step = std::make_shared<ShearStepDriver>(
                    jagla_model_,
                    volume_step_size,
                    volume_step_size,
                    volume_step_size_max,
                    volume_min_rate,
                    volume_max_rate,
                    *rng_,
                    cell_min_aspect_ratio
                );
                handler.register_move(shear_step);
            }

            // Register steps with the handler
            handler.initialize();

            // Add this handler to the vector
            handlers_.push_back(std::move(handler));

        }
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

    void nsIteration() {
        // Update Emax
        emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());
        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        int worst_index = std::distance(walker_energies_.begin(), max_energy_it);
        double worst_energy = *max_energy_it;

        // Store the worst walker for sampling
        sample_energies_.push_back(worst_energy);

        if (iterations_ % monitor_accrates_interval_ == 0) {
            print_acc_rates();
        }
        if (iterations_ % adjust_stepsize_interval_ == 0) {
            adjustStepSizes();
        }
        if (iterations_ % snapshot_interval_ == 0) {
            structure_output_->saveWalkerConfigs(walkers_, walker_file);
        }

        // Save the worst walker to the output file
        structure_output_->saveWalkerConfig(walkers_[worst_index]);
        energies_output_->writeIterationData(iterations_, worst_energy, walkers_[worst_index].volume);

        vector<int> walk_indices;
        for (int i = 0; i < n_parallel; i++) {
            while (true) {
                auto clone_index = rng_->random_int(0, walkers_.size() - 1);
                if (clone_index != worst_index) {
                    walk_indices.push_back(clone_index);
                    break;
                };
            }
        }

        // Use first sampled index as source for clone, copy its configuration
        // to culled index. Delete the clone source index from walk_indices
        // and add the culled ind (where now the cloned config sits)
        WalkerConfig walker_to_walk = walkers_[walk_indices[0]];
        walk_indices.erase(walk_indices.begin());
        walkers_[worst_index] = walker_to_walk;
        walker_energies_[worst_index] = walker_to_walk.energy;
        walk_indices.push_back(worst_index);

        // Parallelize the random walks with OpenMP
        #pragma omp parallel for num_threads(n_parallel)
        for (int i = 0; i < n_parallel; ++i) {
            handlers_[i].perform_random_walk(walkers_[i], emax_);
        }

        out.flush();
        iterations_++;
    }

    void print_acc_rates() {
        const int column_width = 15; // Set column width for alignment

        // Print the names of the step types
        out << "Step Types: ";
        for (const auto& driver : handlers_[0].step_drivers) {
            out << std::setw(column_width) << driver->get_name();
        }
        out << newline;

        VectorXd total_rates(handlers_[0].num_steps);
        total_rates.setZero();
        for (const auto& handler : handlers_) {
            total_rates += handler.compute_acc_rates();
        }
        total_rates /= n_parallel;

        // Print the acceptance rates
        out << "Acc. Rates: ";
        out << std::fixed << std::setprecision(4);
        for (double rate : total_rates) {
            out << std::setw(column_width) << rate;
        }
        out << newline;
    }

    // Function to adjust stepsizes based on acceptance rates
    void adjustStepSizes() {
        out << "... Adjusting stepsizes" << newline;

        auto num_steps = handlers_[0].num_steps;
        // Compute average step sizes from parallel MCMCHandlers
        VectorXd avg_step_sizes(num_steps);
        avg_step_sizes.setZero();
        for (const auto& handler : handlers_) {
            avg_step_sizes += handler.get_step_sizes();
        }

        // Setting average step sizes to first MCMCHandler, which is used for 
        // setting step sizes
        avg_step_sizes /= n_parallel;
        auto moves = handlers_[0].get_moves();
        for (int i = 0; i < num_steps; i++) {
            moves[i]->step_size = avg_step_sizes[i];
        }

        // Loop through all registered moves and adjust their step sizes
        for (const auto& move : handlers_[0].get_moves()) {
            stepsize_handler_.full_auto_adjust(move, walkers_, emax_);
        }

        for (const auto& handler : handlers_) {
            auto hmoves = handler.get_moves();
            for (int i = 0; i < num_steps; i++) {
                hmoves[i]->step_size = moves[i]->step_size;
            }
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
        out << "... Initializing walkers" << newline;
        initializeWalkers(); 

        out << "... Starting nested sampling loop" << newline;
        for (int i = 0; i < max_iterations; ++i) {
            // nsIteration_serial();
            nsIteration();

            if (i > 100 && checkConvergence()) {
                out << "Convergence reached after " << i << " iterations." << newline;
                break;
            }
        }

        out << "Nested sampling completed." << newline;
    }

    const std::vector<WalkerConfig>& get_walkers() const {
        return walkers_;
    }
};

#endif // NESTED_SAMPLER_HPP
