#ifndef MCMCHandler_HPP
#define MCMCHandler_HPP

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"
#include "Logger.hpp"
#include "MCMoves.hpp"

class EnergyPerturbation {
public:
    EnergyPerturbation(
        std::shared_ptr<RNG> rng, 
        double perturbation, 
        const std::string& prefix = ""
    )
        : rng_(rng), perturbation_(perturbation), print_prefix_(prefix) {}

    double run(double energy, double Emax) {
        if (std::abs(energy) <= 1.0) {
            return perturbEnergyAdditive(energy, Emax);
        } else {
            return perturbEnergyMultiplicative(energy, Emax);
        }
    }

private:
    std::shared_ptr<RNG> rng_;
    double perturbation_;
    std::string print_prefix_;

    double draw_randf() {
        return rng_->random_float_between(-1., 0.);
    }

    double perturbEnergyAdditive(double energy, double Emax) {
        double pert = draw_randf() * perturbation_;
        int n_tries = 0;
        while (energy + pert >= Emax && n_tries < 100) {
            pert = draw_randf() * perturbation_;
            n_tries++;
        }
        if (energy + pert >= Emax) {
            std::cerr << print_prefix_ << "WARNING: failed to do random energy perturbation below Emax "
                      << energy << " " << Emax << "\n";
        }
        return energy + pert;
    }

    double perturbEnergyMultiplicative(double energy, double Emax) {
        double pert = 1.0 + draw_randf() * perturbation_;
        int n_tries = 0;
        while (energy * pert >= Emax && n_tries < 100) {
            pert = 1.0 + draw_randf() * perturbation_;
            n_tries++;
        }
        if (energy * pert >= Emax) {
            std::cerr << print_prefix_ << "WARNING: failed to do random energy perturbation below Emax "
                      << energy << " " << Emax << "\n";
        }
        return energy * pert;
    }
};

class StepsizeHandler {
public:
    // shared_ptr<Logger> out;
    shared_ptr<RNG> rng_engine;
    int max_iterations_ = 50;
    double min_threshold = 1.e-12;
    double adjust_step_factor_;
    int n_samples_per_move_type_ = 10;
    std::vector<std::vector<double>> adjust_statistics;
    
    StepsizeHandler()
        : rng_engine(nullptr),  // Initialize with a null shared_ptr
          max_iterations_(50),
          min_threshold(1.e-12),
          adjust_step_factor_(1.0),
          n_samples_per_move_type_(10) {}

    // Constructor with adjustment factor
    StepsizeHandler(
        // shared_ptr<Logger> out,
        shared_ptr<RNG> rng_engine,
        double adjust_step_factor,
        int n_samples_per_move_type
    )
    : 
    // out(out),
    rng_engine(rng_engine),
    adjust_step_factor_(adjust_step_factor),
    n_samples_per_move_type_(n_samples_per_move_type)
    {

    }

    // Move constructor
    StepsizeHandler(StepsizeHandler&& other) noexcept
        : 
        //   out(other.out),
          rng_engine(other.rng_engine),
          max_iterations_(other.max_iterations_),
          min_threshold(other.min_threshold),
          adjust_step_factor_(other.adjust_step_factor_),
          n_samples_per_move_type_(other.n_samples_per_move_type_) {
        // Transfer ownership, other remains in valid state
    }

    // Move assignment operator
    StepsizeHandler& operator=(StepsizeHandler&& other) noexcept {
        if (this != &other) {
            // out = std::move(other.out);
            rng_engine = other.rng_engine;
            max_iterations_ = other.max_iterations_;
            min_threshold = other.min_threshold;
            adjust_step_factor_ = other.adjust_step_factor_;
            n_samples_per_move_type_ = other.n_samples_per_move_type_;
        }
        return *this;
    }

    // Function to adjust step size based on the acceptance rate
    bool adjust(std::shared_ptr<StepDriverBase> move, double acc_rate) {
        // Get the current step size, min/max rates, and adjustment factor
        // auto acc_rate = move->calculate_acceptance_rate();
        move->reset_statistics();

        double current_step_size = move->step_size;
        double min_rate = move->min_rate;
        double max_rate = move->max_rate;

        bool finished = false;
        // Adjust the step size if the acceptance rate is outside the desired range
        if (acc_rate < min_rate) {
            // Decrease step size
            current_step_size /= adjust_step_factor_;
        } else if (acc_rate > max_rate) {
            // Increase step size
            current_step_size *= adjust_step_factor_;
        } else {
            // If the acceptance rate is within the range, no adjustment needed
            finished = true;
        }

        if (current_step_size < min_threshold) {
            throw runtime_error("Stepsize below " + to_string(min_threshold));
        }

        // If step_size exceeds max allowed value, set it to max and finish
        if (current_step_size > move->step_size_max) {
            current_step_size = move->step_size_max;
            finished = true;
        }
        
        
        // Update the step size in the StepDriverBase object
        move->step_size = current_step_size;

        // std::cout << "Adjusted " << move->name    // DEBUG_SS                       
        //      << " to " << move->step_size         // DEBUG_SS                   
        //      << " (rate: " << acc_rate << ")"     // DEBUG_SS                       
        //      << std::endl;                        // DEBUG_SS   
        return finished;
    }

    // Full auto-adjust function
    void full_auto_adjust(
        shared_ptr<StepDriverBase> step_driver,
        const vector<WalkerConfig>& walkers,
        double Emax_of_step
    ) {
        int iteration = 0;

        adjust_statistics.clear();

        while (true) {
            if (iteration >= max_iterations_) {
                throw runtime_error(
                    "full_auto_adjust exceeded max_iterations for " + step_driver->name
                );
            }
            // if (step_driver->step_size > step_driver->step_size_max) break;
            double total_accepted = 0;
            double total_tried = 0;

            // Test on a subset of walker configurations
            for (int i = 0; i < n_samples_per_move_type_; ++i) {
                int walker_index = rng_engine->random_int(0, walkers.size() - 1);
                WalkerConfig temp_walker = walkers[walker_index];

                // Perform the move and collect acceptance statistics
                int accepted = step_driver->run(
                    temp_walker, 
                    step_driver->step_size, 
                    Emax_of_step
                );
                total_accepted += accepted;
                total_tried += step_driver->tries_per_call;
            }


            // Compute the acceptance rate
            double acceptance_rate = total_accepted / total_tried;

            // Adjust the step size based on the collected acceptance rate
            // adjust(step_driver, acceptance_rate)
            auto finished = adjust(step_driver, acceptance_rate);
            adjust_statistics.push_back(
                std::vector<double>{acceptance_rate, step_driver->step_size}
            );
            if (finished)  break;

            // Increment iteration count
            iteration++;
        }
    }
};

class MCMCHandler {
public:
    vector<shared_ptr<StepDriverBase>> step_drivers;
    shared_ptr<RNG> rng_engine;
    int walklength;
    std::vector<double> probabilities;
    int num_steps = 0;
    std::vector<string> step_sequence;
    std::shared_ptr<EnergyPerturbation> perturbator = nullptr;

    MCMCHandler() {}

    MCMCHandler(
        shared_ptr<RNG> rng_engine,
        int walklength,
        int n_parallel,
        double perturbation = 1e-12
    ) 
    : 
    step_drivers(),
    rng_engine(rng_engine),
    walklength(walklength / n_parallel)
    {
        if (walklength % n_parallel != 0) {
            throw runtime_error("walklength needs to be divisible by n_parallel!");
        }
        if (perturbation > 0) {
            this->perturbator = std::make_shared<EnergyPerturbation>(
                rng_engine,
                perturbation
            );
        } 
    }

    // Move constructor
    MCMCHandler(MCMCHandler&& other) noexcept
        : step_drivers(std::move(other.step_drivers)),  // Move the vector of shared_ptr
          rng_engine(std::move(other.rng_engine)),      // Move the RNG object
          walklength(other.walklength),
          probabilities(std::move(other.probabilities)),  // Move the probabilities vector
          num_steps(other.num_steps) {
        // Transfer any additional state if needed
    }

    // Move assignment operator
    MCMCHandler& operator=(MCMCHandler&& other) noexcept {
        if (this != &other) {
            step_drivers = std::move(other.step_drivers);  // Move the vector of shared_ptr
            rng_engine = std::move(other.rng_engine);      // Move the RNG object
            walklength = other.walklength;
            probabilities = std::move(other.probabilities);  // Move the probabilities vector
            num_steps = other.num_steps;
        }
        return *this;
    }
    
    // Function to register a new move (step driver)
    void register_move(shared_ptr<StepDriverBase> move) {
        step_drivers.push_back(std::move(move));
    }

    // Initialize function to compute probabilities
    void initialize() {
        double total_n_calls = 0.0;

        // First, sum all the n_calls from the step drivers
        for (const auto& driver : step_drivers) {
            total_n_calls += driver->n_calls;
            num_steps += 1;
        }

        // Now, compute the probabilities for each driver
        for (const auto& driver : step_drivers) {
            probabilities.push_back(driver->n_calls / total_n_calls);
        }
    }

    // Function to perform the random walk
    WalkerConfig perform_random_walk(WalkerConfig& walker, double Emax) {
        auto local_walker = walker;
        step_sequence.clear();
        for (int step = 0; step < walklength; ++step) {
            int selected_driver = rng_engine->sampleIndex(probabilities);
            auto& driver = step_drivers[selected_driver];
            step_sequence.push_back(driver->name);

            // Run the selected step driver
            driver->run(local_walker, driver->step_size, Emax);
            if (perturbator) {
                local_walker.energy = perturbator->run(
                    local_walker.energy, Emax
                );
            } 
        }
        return local_walker;
    }

    const std::vector<std::shared_ptr<StepDriverBase>>& get_moves() const {
        return step_drivers;
    }

    VectorXd compute_acc_rates() const {
        VectorXd acc_rates(num_steps);
        int index = 0;
        for (const auto& driver : step_drivers) {
            acc_rates(index++) = driver->calculate_acceptance_rate(); 
        }
        return acc_rates;
    }

    VectorXd get_step_sizes() const {
        VectorXd step_sizes(num_steps);
        int index = 0;
        for (const auto& driver : step_drivers) {
            step_sizes(index++) = driver->step_size;
        }
        return step_sizes;
    }

    VectorXd get_tried_steps() const {
        VectorXd tried_steps(num_steps);
        int index = 0;
        for (const auto& driver : step_drivers) {
            tried_steps(index++) = driver->get_tried_steps();
        }
        return tried_steps;
    }

    VectorXd get_acc_steps() const {
        VectorXd acc_steps(num_steps);
        int index = 0;
        for (const auto& driver : step_drivers) {
            acc_steps(index++) = driver->get_accepted_steps();
        }
        return acc_steps;
    }

    vector<string> get_step_names() const {
        vector<string> step_names;
        for (const auto& driver : step_drivers) {
            step_names.push_back(driver->name);
        }
        return step_names;
    }

};

class RejectionSampler {
private:
    double min_volume_per_atom;
    double max_volume_per_atom;
    shared_ptr<LikelihoodModel> model;
    shared_ptr<RNG> rng_engine;
    int max_rejection;

public:

    RejectionSampler(
        shared_ptr<LikelihoodModel> model,
        shared_ptr<RNG> rng_engine,
        double min_volume_per_atom,
        double max_volume_per_atom,
        int max_rejection = 10000
    ) 
    :
    min_volume_per_atom(min_volume_per_atom),
    max_volume_per_atom(max_volume_per_atom),
    model(model),
    rng_engine(rng_engine),
    max_rejection(max_rejection)
    {

    }

    // RejectionSampler() {}

    // Move Constructor
    RejectionSampler(RejectionSampler&& other) noexcept
    : min_volume_per_atom(other.min_volume_per_atom),
      max_volume_per_atom(other.max_volume_per_atom),
      model(std::move(other.model)),
      rng_engine(std::move(other.rng_engine))
    {
        std::cout << "RejectionSampler Move Constructor\n";
    }

    // Move Assignment Operator
    RejectionSampler& operator=(RejectionSampler&& other) noexcept {
        if (this != &other) {  // Check for self-assignment
            // Transfer ownership of resources
            min_volume_per_atom = other.min_volume_per_atom;
            max_volume_per_atom = other.max_volume_per_atom;
            model = std::move(other.model);
            rng_engine = std::move(other.rng_engine);

            std::cout << "RejectionSampler Move Assignment\n";
        }
        return *this;
    }

    double sample_lattice_parameter() {
        return rng_engine->random_float_between(
            min_volume_per_atom, max_volume_per_atom
        );
    }

    double sample_distance_fractional() {
        return rng_engine->random_float();
    }

    double sample_distance() {
        return rng_engine->random_float_between(
            0, max_volume_per_atom
        );
    }

    WalkerConfig run(double Emax) {
        double a;
        double d;

        int loop_idx = 0;
        while (loop_idx < max_rejection) {
            a = sample_lattice_parameter();
            d = sample_distance_fractional() * a;
            WalkerConfig walker(a, d);
            model->eval_energy(walker);
            if (walker.energy < Emax) {
                return walker;
            }
            loop_idx += 1;
        }

        throw std::runtime_error("Rejection sampling failed!");
    }

    // WalkerConfig run(double Emax) {
    //     double a;
    //     double d;

    //     int loop_idx = 0;
    //     while (loop_idx < max_rejection) {
    //         a = sample_lattice_parameter();
    //         d = sample_lattice_parameter();
    //         // d = sample_distance_fractional() * a;
    //         WalkerConfig walker(a, d);
    //         model->eval_energy(walker);
    //         if (walker.energy < Emax) {
    //             return walker;
    //         }
    //         loop_idx += 1;
    //     }

    //     throw std::runtime_error("Rejection sampling failed!");
    // }

};


class RejectionSamplerHandler {

public:
    shared_ptr<Logger> out;
    unique_ptr<RejectionSampler> rej_handler;

    RejectionSamplerHandler(
        shared_ptr<Logger> out,
        unique_ptr<RejectionSampler> rej_handler
    ) 
    :
    out(out),
    rej_handler(std::move(rej_handler))
    {
    }

    // Move constructor
    RejectionSamplerHandler(RejectionSamplerHandler&& other) noexcept
        : 
        rej_handler(std::move(other.rej_handler))
    {
    }

    // Move assignment operator
    RejectionSamplerHandler& operator=(RejectionSamplerHandler&& other) noexcept {
        if (this != &other) {
            // out = std::move(other.out);
            rej_handler = std::move(other.rej_handler);
        }
        // other.rej_handler = nullptr;
        // other.ss_handler = nullptr;
        return *this;
    }

};

class RandomWalkHandler {

public:
    shared_ptr<Logger> out;
    unique_ptr<MCMCHandler> mcmc_handler;
    unique_ptr<StepsizeHandler> ss_handler;
    std::vector<std::vector<std::vector<double>>> full_adjust_stat;

    RandomWalkHandler(
        shared_ptr<Logger> out,
        unique_ptr<MCMCHandler> mcmc_handler,
        unique_ptr<StepsizeHandler> ss_handler
    ) 
    :
    out(out),
    mcmc_handler(std::move(mcmc_handler)),
    ss_handler(std::move(ss_handler))
    {
    }

    // Move constructor
    RandomWalkHandler(RandomWalkHandler&& other) noexcept
        : 
        mcmc_handler(std::move(other.mcmc_handler)),
        ss_handler(std::move(other.ss_handler))
    {
        // cout << "RNG Move constructor called" << endl;
        // Transfer any additional state if needed
    }

    // Move assignment operator
    RandomWalkHandler& operator=(RandomWalkHandler&& other) noexcept {
        if (this != &other) {
            // out = std::move(other.out);
            mcmc_handler = std::move(other.mcmc_handler);
            ss_handler = std::move(other.ss_handler);
        }
        // other.mcmc_handler = nullptr;
        // other.ss_handler = nullptr;
        return *this;
    }
    
    void full_auto_adjust(
        const vector<WalkerConfig>& walkers,
        double Emax_of_step
    ) {
        full_adjust_stat.clear();
        for (auto& move : mcmc_handler->get_moves()) {
            // std::cout << "FULL AUTO:      " << move->name << std::endl; // DEBUG_SS
            ss_handler->full_auto_adjust(move, walkers, Emax_of_step);
            full_adjust_stat.push_back(ss_handler->adjust_statistics);
        }
    }



    // WalkerConfig perform_random_walk(WalkerConfig& walker, double Emax)  {
    //     return mcmc_handler->perform_random_walk(walker, Emax);
    // }

};

#endif // MCMCHandler_HPP
