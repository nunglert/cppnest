#ifndef NESTED_SAMPLER_REJECTION_HPP
#define NESTED_SAMPLER_REJECTION_HPP

#include <filesystem>
#include <memory>
#include <iostream>
#include <fstream>
#include <vector>
#include <iomanip>
#include <chrono>
#include <sstream>
#include <ctime>
#include <Eigen/Dense>
#include <thread>
#include <mutex>
#include <omp.h>
#include "MCMCHandler.hpp"
#include "StructureOutput.hpp"
#include "InteractionModel.hpp"
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"
#include "MCMoves.hpp"
#include "PrintUtils.hpp"
#include "WalkerInitialization.hpp"
#include "Logger.hpp"
#include "DebugNS.hpp"
#include "NSUtils.hpp"
#include "utils.hpp"

namespace fs = std::filesystem;

class RejectionNestedSampler {
public:
    fs::path working_dir_;
    std::shared_ptr<Logger> out;
    std::string walker_file;
    std::shared_ptr<StructureOutput> structure_output_; // Structure output handler
    std::shared_ptr<EnergiesFileHandler> energies_output_; // Structure output handler
    std::shared_ptr<RNG> rng_;                   // Random number generator
    std::shared_ptr<LikelihoodModel> model_;   // Interaction model (JaglaModel)
    std::vector<RejectionSamplerHandler> handlers_;
    std::unique_ptr<InitializeWalkersBase> walker_initializer_;       // Walker initializer

    std::vector<WalkerConfig> walkers_;          // List of walkers (configurations)
    std::vector<double> walker_energies_;        // Energies of walkers
    std::vector<double> sample_energies_;        // Energies of collected samples

    int n_walkers;
    int n_atoms;
    int n_parallel;
    double emax_;                                // Maximum energy in the current iteration

    int traj_interval_;
    int snapshot_interval_;
    int append_walkers_;

    int iterations_ = 0;                         // Iteration counter

    bool debug;
    std::string potential_model;
    std::unique_ptr<DebugNS> debugger = nullptr;

    int worst_index;
    double e_max_prev = std::numeric_limits<double>::infinity();

public:
    // Constructor for RejectionNestedSampler (toy model only)
    RejectionNestedSampler(
        bool debug,
        std::string working_dir,
        const std::string& out_file,
        const std::string& traj_file,
        const std::string& walker_file,
        const std::string& energies_file,
        const std::string& debug_file,

        std::shared_ptr<InteractionModelBase> interaction_model,

        double pressure,
        unsigned int rng_seed,
        double min_volume_per_atom,
        double max_volume_per_atom,
        unsigned int n_walkers,
        unsigned int n_parallel,

        double init_min_volume_per_atom,
        double init_max_volume_per_atom,

        bool volume_flat_V_prior,

        int traj_interval,
        int snapshot_interval,
        int append_walkers,

        int max_rejection
    )
    :
    working_dir_(working_dir),
    out(
        std::make_shared<Logger>(
            out_file.empty() ? out_file : (working_dir_ / fs::path(out_file)).string()
        )
    ),
    walker_file(working_dir_ / fs::path(walker_file)),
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
    model_(
        std::make_shared<LikelihoodModel>(
            interaction_model,
            pressure,
            "NPT"
        )
    ),
    n_walkers(n_walkers),
    n_atoms(2),
    n_parallel(n_parallel),
    traj_interval_(traj_interval),
    snapshot_interval_(snapshot_interval),
    append_walkers_(append_walkers),
    debug(debug),
    potential_model("Toy")
    {
        *out << "Starting rejection nested sampling at: " << getCurrentTimestamp() << newline;
        *out << format_arg("working_dir", working_dir) << newline;
        *out << format_arg("pressure", pressure) << newline;
        *out << format_arg("rng_seed", rng_seed) << newline;
        *out << format_arg("min_volume_per_atom", min_volume_per_atom) << newline;
        *out << format_arg("max_volume_per_atom", max_volume_per_atom) << newline;
        *out << format_arg("n_walkers", n_walkers) << newline;
        *out << format_arg("n_atoms", n_atoms) << newline;
        *out << format_arg("n_parallel", n_parallel) << newline;
        *out << format_arg("init_min_volume_per_atom", init_min_volume_per_atom) << newline;
        *out << format_arg("init_max_volume_per_atom", init_max_volume_per_atom) << newline;
        *out << format_arg("max_rejection", max_rejection) << newline;
        *out << format_arg("traj_interval", traj_interval) << newline;
        *out << format_arg("snapshot_interval", snapshot_interval) << newline;
        *out << format_arg("debug", debug) << newline;
        *out << newline;
        out->flush();

        if (n_parallel > std::thread::hardware_concurrency()) {
            throw std::runtime_error("Can not have more paralell walks than available cores!");
        }

        walker_initializer_ = std::make_unique<ToyInitializeWalkers>(
            *rng_,
            init_min_volume_per_atom,
            init_max_volume_per_atom
        );

        std::string mc = "mcmc";
        // Initialize each MCMCHandler with distinct parameters
        for (unsigned int i = 0; i < n_parallel; ++i) {
            
            auto sub_rng_ptr = std::make_shared<RNG>(rng_->split());

            auto rej_handler = std::make_unique<RejectionSampler>(
                model_,
                sub_rng_ptr,
                min_volume_per_atom,
                max_volume_per_atom,
                max_rejection
            );

            RejectionSamplerHandler rw_handler(
                out,
                std::move(rej_handler)
            );

            handlers_.push_back(std::move(rw_handler));
        }
    }

    // Move constructor
    RejectionNestedSampler(RejectionNestedSampler&& other) noexcept
        : working_dir_(std::move(other.working_dir_)),
          out(std::move(other.out)),
          walker_file(std::move(other.walker_file)),
          structure_output_(std::move(other.structure_output_)),
          energies_output_(std::move(other.energies_output_)),
          rng_(std::move(other.rng_)),
          model_(std::move(other.model_)),
          walker_initializer_(std::move(other.walker_initializer_)),
          walkers_(std::move(other.walkers_)),
          walker_energies_(std::move(other.walker_energies_)),
          sample_energies_(std::move(other.sample_energies_)),
          n_walkers(other.n_walkers),
          n_atoms(other.n_atoms),
          n_parallel(other.n_parallel),
          emax_(other.emax_),
          traj_interval_(other.traj_interval_),
          snapshot_interval_(other.snapshot_interval_),
          iterations_(other.iterations_),
          debug(other.debug),
          debugger(std::move(other.debugger)),
          worst_index(other.worst_index),
          e_max_prev(other.e_max_prev)
    {
        // Ensure mutex is not moved since it's not movable
    }

    // Move assignment operator
    RejectionNestedSampler& operator=(RejectionNestedSampler&& other) noexcept {
        if (this != &other) {
            // Transfer ownership from 'other' to 'this'
            debug = other.debug;
            working_dir_ = std::move(other.working_dir_);
            out = std::move(other.out);
            walker_file = std::move(other.walker_file);
            structure_output_ = std::move(other.structure_output_);
            energies_output_ = std::move(other.energies_output_);
            rng_ = std::move(other.rng_);
            model_ = std::move(other.model_);
            walker_initializer_ = std::move(other.walker_initializer_);
            walkers_ = std::move(other.walkers_);
            walker_energies_ = std::move(other.walker_energies_);
            sample_energies_ = std::move(other.sample_energies_);
            n_walkers = other.n_walkers;
            n_atoms = other.n_atoms;
            n_parallel = other.n_parallel;
            emax_ = other.emax_;
            traj_interval_ = other.traj_interval_;
            snapshot_interval_ = other.snapshot_interval_;
            iterations_ = other.iterations_;
            debugger = std::move(other.debugger);
            worst_index = other.worst_index;
            e_max_prev = other.e_max_prev;

        }
        return *this;
    }

    // Method to initialize walkers using InitializeWalkers
    void initializeWalkers() {
        walkers_.clear();
        walker_energies_.clear();

        // Initialize random walkers
        for (int i = 0; i < n_walkers; ++i) {
            auto walker = walker_initializer_->generate_walker(n_atoms);
            // TODO: dirty fix to get proper volumes. 
            // Works only if cell is initialized to cubic
            if (potential_model == "Toy") { 
                walker.cell(1,1) = 1;
                walker.cell(2,2) = 1;
            }
            model_->eval_energy(walker);
            if (isinf(walker.energy)) {
                structure_output_->saveWalkerConfig(walker, "failed_init.txt");
                throw std::runtime_error("Inf energy in initialization!");
            }
            walkers_.push_back(walker);
            walker_energies_.push_back(walker.energy);
        }

        // Determine initial Emax
        emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());
        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        worst_index = std::distance(walker_energies_.begin(), max_energy_it);
    }

    void nsIteration() {
        walker_energies_ = extractWalkerEnergies(walkers_);
        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        worst_index = std::distance(walker_energies_.begin(), max_energy_it);
        e_max_prev = emax_;
        emax_ = *max_energy_it;

        if (emax_ >= e_max_prev) {
            if (iterations_ > 0) {
                std::ostringstream oss;
                if (emax_ > e_max_prev) {
                    oss << "New Emax above previous Emax in iteration " 
                        << iterations_; 
                    out->flush();
                    if (debug) {
                        debugger->flush();
                    }
                    throw std::runtime_error(oss.str());
                }

                oss << "WARNING: Emax not decreasing in iteration " 
                    << iterations_; 
                *out << oss.str() << newline;
            }
        }

        // Store the worst walker for sampling
        sample_energies_.push_back(emax_);

        if (iterations_ % snapshot_interval_ == 0) {
            structure_output_->saveWalkerConfigs(
                walkers_, walker_file, append_walkers_
            );
        }
        if (iterations_ % traj_interval_ == 0) {
            structure_output_->saveWalkerConfig(walkers_[worst_index]);
        }

        energies_output_->writeIterationData(iterations_, emax_, walkers_[worst_index].volume);

        auto walk_indices = rng_->get_walk_targets(
            n_parallel, worst_index, n_walkers
        );

        // Use first sampled index as source for clone, copy its configuration
        // to culled index. Delete the clone source index from walk_indices
        // and add the culled ind (where now the cloned config sits)
        WalkerConfig walker_to_walk = walkers_[walk_indices[0]];
        walk_indices.erase(walk_indices.begin());
        walkers_[worst_index] = walker_to_walk;
        // walker_energies_[worst_index] = walker_to_walk.energy;
        walk_indices.push_back(worst_index);

        std::vector<double> walk_timings(n_parallel, 0);
        #pragma omp parallel for num_threads(n_parallel) // KEK
        for (int i = 0; i < n_parallel; ++i) {

            auto walk_idx = walk_indices[i];
            auto local_walker = walkers_[walk_idx];
            walkers_[walk_idx] = handlers_[i].rej_handler->run(
                emax_
            );
        }

        out->flush();
        iterations_++;
    }


    // Check if convergence is achieved
    int checkConvergence(double tolerance = 1e-6) {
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
        *out << "... Initializing walkers" << newline;
        initializeWalkers(); 

        *out << "... Starting nested sampling loop" << newline;
        for (int i = 0; i < max_iterations; ++i) {
            // nsIteration_serial();
            nsIteration();

            if (i > 100 && checkConvergence()) {
                *out << "Convergence reached after " << i << " iterations." << newline;
                break;
            }
        }

        *out << "Finished nested sampling at: " << getCurrentTimestamp() << newline;

    }

    const std::vector<WalkerConfig>& get_walkers() const {
        return walkers_;
    }
};

#endif // NESTED_SAMPLER_REJECTION_HPP