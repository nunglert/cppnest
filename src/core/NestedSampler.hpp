#ifndef NESTED_SAMPLER_HPP
#define NESTED_SAMPLER_HPP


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
#include "NestedSampler.hpp"
#include "MCMCHandler.hpp"
#include "StructureOutput.hpp"
#include "InteractionModel.hpp"
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "MCMoves.hpp"
#include "PrintUtils.hpp"
#include "WalkerInitialization.hpp"
#include "Logger.hpp"
#include "DebugNS.hpp"
#include "utils.hpp"
namespace fs = std::filesystem;

// Base class for nested samplers
class NestedSamplerBase {
protected:
    fs::path working_dir_;
    std::shared_ptr<Logger> out;
    string walker_file;
    std::shared_ptr<StructureOutput> structure_output_; // Structure output handler
    std::shared_ptr<EnergiesFileHandler> energies_output_; // Structure output handler
    std::shared_ptr<RNG> rng_;                   // Random number generator
    std::shared_ptr<LikelihoodModel> model_;   // Interaction model (JaglaModel)
    // std::vector<MCMCHandler> mcmc_handlers_;
    // std::vector<StepsizeHandler> ss_handlers_;
    std::vector<RandomWalkHandler> handlers_;
    std::unique_ptr<InitializeWalkersBase> walker_initializer_;       // Walker initializer

    std::vector<WalkerConfig> walkers_;          // List of walkers (configurations)
    std::vector<double> walker_energies_;        // Energies of walkers
    std::vector<double> sample_energies_;        // Energies of collected samples

    int n_walkers;
    int n_atoms;
    int n_parallel;
    double emax_;                                // Maximum energy in the current iteration
    double cell_min_aspect_ratio_;

    int adjust_stepsize_interval_;         // Interval to adjust stepsizes
    int monitor_accrates_interval_;         // Interval to adjust stepsizes
    int traj_interval_;         // Interval to adjust stepsizes
    int snapshot_interval_;         // Interval to adjust stepsizes
    int append_walkers_;         // Interval to adjust stepsizes

    int iterations_ = 0;                         // Iteration counter

    bool debug;
    std::string potential_model;
    unique_ptr<DebugNS> debugger = nullptr;

    int worst_index;
    double e_max_prev = numeric_limits<double>::infinity();

public:
    // Constructor
    NestedSamplerBase(
        bool debug,
        string working_dir,
        const string& out_file,
        const string& traj_file, 
        const string& walker_file, 
        const string& energies_file, 
        const string& debug_file, 

        std::shared_ptr<InteractionModelBase> interaction_model,
        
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

        double init_min_distance,
        double init_min_volume_per_atom,
        double init_max_volume_per_atom,
        std::string init_mode,
        double cell_min_aspect_ratio,
        bool volume_flat_V_prior,

        int adjust_stepsize_interval,
        int monitor_accrates_interval,
        int traj_interval,
        int snapshot_interval,
        int append_walkers,
        
        std::string potential_model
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
    n_atoms(n_atoms),
    n_parallel(n_parallel),
    adjust_stepsize_interval_(adjust_stepsize_interval),
    monitor_accrates_interval_(monitor_accrates_interval),
    traj_interval_(traj_interval),
    snapshot_interval_(snapshot_interval),
    append_walkers_(append_walkers),
    debug(debug),
    potential_model(potential_model)
    {

    }

    virtual ~NestedSamplerBase() = default;

    // Initialize walkers
    virtual void initializeWalkers() {
        walkers_.clear();
        walker_energies_.clear();

        for (int i = 0; i < n_walkers; ++i) {
            WalkerConfig walker = walker_initializer_->generate_walker(n_atoms);
            walkers_.push_back(walker);
            walker_energies_.push_back(walker.energy);
        }

        *out << "Walkers initialized.\n";
    }

    // Perform a single iteration of nested sampling
    virtual void nsIteration() = 0;

    // Run the nested sampling process
    virtual void run(int max_iterations) {
        *out << "Starting nested sampling...\n";
        initializeWalkers();

        for (int i = 0; i < max_iterations; ++i) {
            nsIteration();
            iterations_++;
        }

        *out << "Nested sampling completed.\n";
    }

    // Get walkers
    const std::vector<WalkerConfig>& getWalkers() const {
        return walkers_;
    }

    // Utility for logging current state
    void logState() {
        *out << "Iteration: " << iterations_ << "\n";
        *out << "Number of Walkers: " << walkers_.size() << "\n";
    }
};

#endif // NESTED_SAMPLER_HPP