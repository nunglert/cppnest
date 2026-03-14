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
#include "MCMCHandler.hpp"
#include "StructureOutput.hpp"
#include "WalkerConfig.hpp"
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

std::string getCurrentTimestamp() {
    auto now = std::chrono::system_clock::now();  // Get current time
    std::time_t current_time = std::chrono::system_clock::to_time_t(now);  // Convert to time_t
    std::tm* local_time = std::localtime(&current_time);  // Convert to local time

    std::ostringstream oss;
    oss << std::put_time(local_time, "%Y-%m-%d %H:%M:%S");  // Format: YYYY-MM-DD HH:MM:SS
    return oss.str();
}


template<typename T>
std::string format_arg(const std::string& name, const T& val) {
    std::ostringstream oss;
    oss << std::left << std::setw(30) << name 
        << std::left << std::setw(30) << val;
    return oss.str();
}


std::vector<double> extractWalkerEnergies(const std::vector<WalkerConfig>& walkers) {
    std::vector<double> walker_energies(walkers.size());
    std::transform(walkers.begin(), walkers.end(), walker_energies.begin(),
                   [](const WalkerConfig& walker) { return walker.energy; });

    return walker_energies;
}

class NestedSampler {
public:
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
    // Constructor for NestedSampler
    NestedSampler(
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
        *out << "Starting nested sampling at: " << getCurrentTimestamp() << newline;
        *out << format_arg("working_dir", working_dir) << newline;
        *out << format_arg("out_file", out_file) << newline;
        *out << format_arg("traj_file", traj_file) << newline;
        *out << format_arg("walker_file", walker_file) << newline;
        *out << format_arg("energies_file", energies_file) << newline;
        *out << format_arg("walklength", walklength) << newline;
        *out << format_arg("pressure", pressure) << newline;
        *out << format_arg("step_adjust_factor", step_adjust_factor) << newline;
        *out << format_arg("n_samples_per_move_type", n_samples_per_move_type) << newline;
        *out << format_arg("rng_seed", rng_seed) << newline;
        *out << format_arg("min_volume_per_atom", min_volume_per_atom) << newline;
        *out << format_arg("max_volume_per_atom", max_volume_per_atom) << newline;
        *out << format_arg("n_walkers", n_walkers) << newline;
        *out << format_arg("n_atoms", n_atoms) << newline;
        *out << format_arg("n_parallel", n_parallel) << newline;
        *out << format_arg("init_min_distance", init_min_distance) << newline;
        *out << format_arg("init_min_volume_per_atom", init_min_volume_per_atom) << newline;
        *out << format_arg("init_max_volume_per_atom", init_max_volume_per_atom) << newline;
        *out << format_arg("init_mode", init_mode) << newline;
        *out << format_arg("cell_min_aspect_ratio", cell_min_aspect_ratio) << newline;

        *out << format_arg("sweep_ncalls", sweep_ncalls) << newline;
        *out << format_arg("sweep_step_size", sweep_step_size) << newline;
        *out << format_arg("sweep_step_size_max", sweep_step_size_max) << newline;
        *out << format_arg("sweep_min_rate", sweep_min_rate) << newline;
        *out << format_arg("sweep_max_rate", sweep_max_rate) << newline;

        *out << format_arg("volume_ncalls", volume_ncalls) << newline;
        *out << format_arg("volume_step_size", volume_step_size) << newline;
        *out << format_arg("volume_step_size_max", volume_step_size_max) << newline;
        *out << format_arg("volume_min_rate", volume_min_rate) << newline;
        *out << format_arg("volume_max_rate", volume_max_rate) << newline;
        *out << format_arg("volume_flat_V_prior", volume_flat_V_prior) << newline;

        *out << format_arg("stretch_ncalls", stretch_ncalls) << newline;
        *out << format_arg("stretch_step_size", stretch_step_size) << newline;
        *out << format_arg("stretch_step_size_max", stretch_step_size_max) << newline;
        *out << format_arg("stretch_min_rate", stretch_min_rate) << newline;
        *out << format_arg("stretch_max_rate", stretch_max_rate) << newline;

        *out << format_arg("shear_ncalls", shear_ncalls) << newline;
        *out << format_arg("shear_step_size", shear_step_size) << newline;
        *out << format_arg("shear_step_size_max", shear_step_size_max) << newline;
        *out << format_arg("shear_min_rate", shear_min_rate) << newline;
        *out << format_arg("shear_max_rate", shear_max_rate) << newline;

        *out << format_arg("toy_atom_ncalls", toy_atom_ncalls) << newline;
        *out << format_arg("toy_volume_ncalls", toy_volume_ncalls) << newline;

        *out << format_arg("adjust_stepsize_interval", adjust_stepsize_interval) << newline;
        *out << format_arg("monitor_accrates_interval", monitor_accrates_interval) << newline;
        *out << format_arg("traj_interval", traj_interval) << newline;
        *out << format_arg("snapshot_interval", snapshot_interval) << newline;
        *out << format_arg("append_walkers", append_walkers) << newline;
        *out << format_arg("debug", debug) << newline;
        *out << newline;
        out->flush();

        if (n_parallel > std::thread::hardware_concurrency()) {
            throw runtime_error("Can not have more paralell walks than available cores!");
        }

        // if (potential_model == "Toy") {
        //     // save a file of the PES
        //     compute_pes(
        //         std::dynamic_pointer_cast<ToyModel>(interaction_model),
        //         1000,
        //         5.,
        //         working_dir_,
        //         std::to_string(pressure)
        //     );
        // }
        if (potential_model == "Toy") {
            walker_initializer_ = std::make_unique<ToyInitializeWalkers>(
                *rng_, 
                init_min_volume_per_atom, 
                init_max_volume_per_atom
            );
        } else {
            walker_initializer_ = std::make_unique<InitializeWalkers>(
                *rng_,
                init_min_volume_per_atom, 
                init_max_volume_per_atom,
                init_min_distance,
                init_mode
            );
        }

        // Initialize each MCMCHandler with distinct parameters
        for (unsigned int i = 0; i < n_parallel; ++i) {
            
            // auto sub_rng = std::make_shared<RNG>(rng_->split());
            auto sub_rng_ptr = make_shared<RNG>(rng_->split());
            MCMCHandler mcmc_handler(
                sub_rng_ptr,
                walklength,
                n_parallel
            );

            StepsizeHandler ss_handler(
                // sub_rng_ptr,
                make_shared<RNG>(rng_->split()),
                step_adjust_factor,
                n_samples_per_move_type
            );

            // auto jagla = make_shared<JaglaModel>(pressure);

            if (sweep_ncalls > 0) {
                auto sweep_step = std::make_shared<SweepStepDriver>(
                    model_,
                    sweep_ncalls,
                    sweep_step_size,
                    sweep_step_size_max,
                    sweep_min_rate,
                    sweep_max_rate,
                    make_shared<RNG>(rng_->split()),
                    // sub_rng_ptr,
                    n_atoms
                );
                mcmc_handler.register_move(sweep_step);
            }

            if (volume_ncalls > 0) {
                auto volume_step = std::make_shared<VolumeStepDriver>(
                    model_,
                    volume_ncalls,
                    volume_step_size,
                    volume_step_size_max,
                    volume_min_rate,
                    volume_max_rate,
                    make_shared<RNG>(rng_->split()),
                    // sub_rng_ptr,
                    volume_flat_V_prior,
                    min_volume_per_atom,
                    max_volume_per_atom
                );
                mcmc_handler.register_move(volume_step);
            }

            if (stretch_ncalls > 0) {
                auto stretch_step = std::make_shared<StretchStepDriver>(
                    model_,
                    stretch_ncalls,
                    stretch_step_size,
                    stretch_step_size_max,
                    stretch_min_rate,
                    stretch_max_rate,
                    make_shared<RNG>(rng_->split()),
                    // sub_rng_ptr,
                    cell_min_aspect_ratio
                );
                mcmc_handler.register_move(stretch_step);
            }

            if (shear_ncalls > 0) {
                auto shear_step = std::make_shared<ShearStepDriver>(
                    model_,
                    shear_ncalls,
                    shear_step_size,
                    shear_step_size_max,
                    shear_min_rate,
                    shear_max_rate,
                    make_shared<RNG>(rng_->split()),
                    // sub_rng_ptr,
                    cell_min_aspect_ratio
                );
                mcmc_handler.register_move(shear_step);
            }

            if (toy_atom_ncalls > 0) {
                auto stretch_step = std::make_shared<ToyAtomStepDriver>(
                    model_,
                    toy_atom_ncalls,
                    sweep_step_size,
                    sweep_step_size_max,
                    sweep_min_rate,
                    sweep_max_rate,
                    make_shared<RNG>(rng_->split()),
                    cell_min_aspect_ratio
                );
                mcmc_handler.register_move(stretch_step);
            }

            if (toy_volume_ncalls > 0) {
                auto volume_step = std::make_shared<ToyVolumeStepDriver>(
                    model_,
                    toy_volume_ncalls,
                    volume_step_size,
                    volume_step_size_max,
                    volume_min_rate,
                    volume_max_rate,
                    make_shared<RNG>(rng_->split()),
                    volume_flat_V_prior,
                    min_volume_per_atom,
                    max_volume_per_atom
                );
                mcmc_handler.register_move(volume_step);
            }
            
            // Register steps with the mcmc_handler
            mcmc_handler.initialize();

            RandomWalkHandler rw_handler(
                out,
                make_unique<MCMCHandler>(std::move(mcmc_handler)),
                make_unique<StepsizeHandler>(std::move(ss_handler))
            );

            // Add this handler to the vector
            handlers_.push_back(std::move(rw_handler));
            // mcmc_handlers_.push_back(std::move(mcmc_handler));
            // ss_handlers_.push_back(std::move(ss_handler));

        }

        if (debug) {
            debugger = make_unique<DebugNS>(
                working_dir_ / fs::path(debug_file),
                working_dir_ / fs::path(debug_file + string("_extended")),
                n_walkers, 
                6, // width
                walklength / n_parallel,
                // mcmc_handlers_[0].num_steps,
                handlers_[0].mcmc_handler->num_steps,
                n_parallel
            );
        }
    }

    // Move constructor
    NestedSampler(NestedSampler&& other) noexcept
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
          cell_min_aspect_ratio_(other.cell_min_aspect_ratio_),
          adjust_stepsize_interval_(other.adjust_stepsize_interval_),
          monitor_accrates_interval_(other.monitor_accrates_interval_),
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
    NestedSampler& operator=(NestedSampler&& other) noexcept {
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
            cell_min_aspect_ratio_ = other.cell_min_aspect_ratio_;
            adjust_stepsize_interval_ = other.adjust_stepsize_interval_;
            monitor_accrates_interval_ = other.monitor_accrates_interval_;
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
                throw runtime_error("Inf energy in initialization!");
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
        // Update Emax
        // emax_ = *std::max_element(walker_energies_.begin(), walker_energies_.end());
        if (debug) {
            if (iterations_ % 50 == 0) {
                debugger->clear();
            }
            debugger->print_walker_indices(iterations_);
            debugger->print_walker_quantities(walkers_);

            for (int i = 0; i < n_parallel; ++i) {
                debugger->ss.row(i) = handlers_[i].mcmc_handler->get_step_sizes();
                debugger->acc.row(i) = handlers_[i].mcmc_handler->get_acc_steps();
                debugger->tried.row(i) = handlers_[i].mcmc_handler->get_tried_steps();
            }
        }


        walker_energies_ = extractWalkerEnergies(walkers_);
        auto max_energy_it = std::max_element(walker_energies_.begin(), walker_energies_.end());
        worst_index = std::distance(walker_energies_.begin(), max_energy_it);
        e_max_prev = emax_;
        emax_ = *max_energy_it;

        if (emax_ >= e_max_prev) {
            if (iterations_ > 0) {
                auto v = walker_energies_;
                // sort(v.begin(), v.end());
                // for (auto el : v) {
                //     std::cout << el << std::endl;
                // }
                
                std::ostringstream oss;
                if (emax_ > e_max_prev) {
                    oss << "New Emax above previous Emax in iteration " 
                        << iterations_; 
                    out->flush();
                    if (debug) {
                        debugger->flush();
                    }
                    throw runtime_error(oss.str());
                }

                oss << "WARNING: Emax not decreasing in iteration " 
                    << iterations_; 
                *out << oss.str() << newline;
            }
        }

        // Store the worst walker for sampling
        sample_energies_.push_back(emax_);

        // if (iterations_ % snapshot_interval_ == 0) {
        //     structure_output_->saveWalkerConfigs(
        //         walkers_, walker_file, append_walkers_
        //     );
        // }
        if (iterations_ % traj_interval_ == 0) {
            structure_output_->saveWalkerConfig(walkers_[worst_index]);
        }

        energies_output_->writeIterationData(iterations_, emax_, walkers_[worst_index].volume);

        if (iterations_ % monitor_accrates_interval_ == 0) {
            print_acc_rates();
        }
        if (iterations_ % adjust_stepsize_interval_ == 0) {
            adjustStepSizes();
        }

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

        // Parallelize the random walks with OpenMP
        // #pragma omp parallel for num_threads(n_parallel)
        // for (int i = 0; i < n_parallel; ++i) {
        //     auto walk_idx = walk_indices[i];
        //     auto local_walker = walkers_[walk_idx];
        //     walkers_[walk_idx] = mcmc_handlers_[i].mcmc_handler->perform_random_walk(
        //         local_walker, emax_
        //     );
        // }
        std::vector<double> walk_timings(n_parallel, 0);
        #pragma omp parallel for num_threads(n_parallel) // KEK
        for (int i = 0; i < n_parallel; ++i) {
            // auto walk_start = std::chrono::high_resolution_clock::now();
            // auto walk_start = omp_get_wtime();

            auto walk_idx = walk_indices[i];
            auto local_walker = walkers_[walk_idx];
            walkers_[walk_idx] = handlers_[i].mcmc_handler->perform_random_walk(
                local_walker, emax_
            );

            // auto walk_end = omp_get_wtime();
            // auto walk_time = walk_end - walk_start;
            // auto walk_end = std::chrono::high_resolution_clock::now();
            // auto walk_time = std::chrono::duration<double>(
            //     walk_end - walk_start
            // ).count();
            // walk_timings[i] = walk_time;
        }

        if (iterations_ % snapshot_interval_ == 0) {
            structure_output_->saveWalkerConfigs(
                walkers_, walker_file, append_walkers_
            );
        }

        if (debug) {
            std::vector<std::vector<string>> step_sequences;
            for (int i = 0; i < n_parallel; ++i) {
                step_sequences.push_back(handlers_[i].mcmc_handler->step_sequence);
                // step_sequences.push_back(mcmc_handlers_[i].step_sequence);
            }
            debugger->print_random_walks(walk_indices, step_sequences);

            Eigen::MatrixXd ss(n_parallel, handlers_[0].mcmc_handler->num_steps);
            Eigen::MatrixXd acc(n_parallel, handlers_[0].mcmc_handler->num_steps);
            Eigen::MatrixXd tried(n_parallel, handlers_[0].mcmc_handler->num_steps);
            // Fill the MatrixXd with step sizes from each handler
            for (int i = 0; i < n_parallel; ++i) {
                ss.row(i) = handlers_[i].mcmc_handler->get_step_sizes();
                acc.row(i) = handlers_[i].mcmc_handler->get_acc_steps();
                tried.row(i) = handlers_[i].mcmc_handler->get_tried_steps();
            }
            
            // auto names = mcmc_handlers_[0].get_step_names();
            auto names = handlers_[0].mcmc_handler->get_step_names();
            debugger->print_walk_property(
                walk_indices, 
                ss, 
                names,
                "ss "
            );

            debugger->print_walk_property(
                walk_indices, 
                acc - debugger->acc, 
                names,
                "acc "
            );

            debugger->print_walk_property(
                walk_indices, 
                tried - debugger->tried, 
                names,
                "try "
            );

            debugger->print_walk_property_vec(
                walk_indices, 
                walk_timings, 
                "time"
            );

            debugger->print_walker_quantities(walkers_);
        }

        out->flush();
        iterations_++;
    }

    // Function to adjust stepsizes based on acceptance rates
    void adjustStepSizes() {
        *out << "... Adjusting stepsizes" << newline;

         // Parallelize the random walks with OpenMP
        // #pragma omp parallel for num_threads(n_parallel)
        // for (int i = 0; i < n_parallel; ++i) {
        //     ss_handlers_[i].full_auto_adjust(walkers_, emax_);
        // }
        #pragma omp parallel for num_threads(n_parallel) // KEK
        for (int i = 0; i < n_parallel; ++i) {
            handlers_[i].full_auto_adjust(walkers_, emax_);
        }
        // for (int i = 0; i < n_parallel; ++i) {
        //     for (auto& move : mcmc_handlers_[i].get_moves()) {
        //         ss_handlers_[i].full_auto_adjust(move, walkers_, emax_);
        //     }
        // }
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat;
        for (int i = 0; i < n_parallel; ++i) {
            all_full_adjust_stat.push_back(handlers_[i].full_adjust_stat);
        }

        vector<string> step_names; 
        for (const auto& driver : handlers_[0].mcmc_handler->step_drivers) {
            step_names.push_back(driver->get_name());
        }
        printAllAdjustStat(out, all_full_adjust_stat, step_names, 8);


    }
    void print_acc_rates() {
        *out << "---------------------------------------------------------" << endl;
        const int column_width = 15; // Set column width for alignment

        // Print the names of the step types
        *out << std::left << std::setw(column_width) << "Step Types: ";
        // for (const auto& driver : mcmc_handlers_[0].step_drivers) {
        for (const auto& driver : handlers_[0].mcmc_handler->step_drivers) {
            *out << std::setw(column_width) << driver->get_name();
        }
        *out << newline;

        VectorXd total_rates(handlers_[0].mcmc_handler->num_steps);
        total_rates.setZero();
        for (const auto& handler : handlers_) {
            // cout << handler.compute_acc_rates() << endl;
            total_rates += handler.mcmc_handler->compute_acc_rates();
        }
        total_rates /= n_parallel;

        // Print the acceptance rates
        *out << std::left << std::setw(column_width) << "Acc. Rates: ";
        *out << std::fixed << std::setprecision(4);
        for (double rate : total_rates) {
            *out << std::setw(column_width) << rate;
        }
        *out << newline;

        VectorXd avg_step_size(handlers_[0].mcmc_handler->num_steps);
        avg_step_size.setZero();
        for (const auto& handler : handlers_) {
            // cout << handler.compute_acc_rates() << endl;
            avg_step_size += handler.mcmc_handler->get_step_sizes();
        }
        avg_step_size /= n_parallel;

        // Print the acceptance rates
        *out << std::left << std::setw(column_width) << "Avg Steps: ";
        *out << std::fixed << std::setprecision(4);
        for (double ss : avg_step_size) {
            *out << std::setw(column_width) << ss;
        }
        *out << newline;
        out->flush();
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

#endif // NESTED_SAMPLER_HPP