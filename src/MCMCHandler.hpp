#ifndef MCMCHandler_HPP
#define MCMCHandler_HPP

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "Logger.hpp"
#include "MCMoves.hpp"



class StepsizeHandler {
public:
    Logger& out;
    RNG& rng_engine;
    int max_iterations_ = 50;
    double min_threshold = 1.e-12;
    double adjust_step_factor_;
    int n_samples_per_move_type_ = 10;
    
    // Constructor with adjustment factor
    StepsizeHandler(
        Logger& out,
        RNG& rng_engine,
        double adjust_step_factor,
        int n_samples_per_move_type
    )
    : 
    out(out),
    rng_engine(rng_engine),
    adjust_step_factor_(adjust_step_factor),
    n_samples_per_move_type_(n_samples_per_move_type)
    {

    }

    // Function to adjust step size based on the acceptance rate
    bool adjust(std::shared_ptr<StepDriverBase> move, double acc_rate) {
        // Get the current step size, min/max rates, and adjustment factor
        // auto acc_rate = move->calculate_acceptance_rate();
        move->reset_statistics();

        double current_step_size = move->step_size;
        double min_rate = move->min_rate;
        double max_rate = move->max_rate;

        // Adjust the step size if the acceptance rate is outside the desired range
        if (acc_rate < min_rate) {
            // Decrease step size
            current_step_size /= adjust_step_factor_;
        } else if (acc_rate > max_rate) {
            // Increase step size
            current_step_size *= adjust_step_factor_;
        } else {
            // If the acceptance rate is within the range, no adjustment needed
            return true;
        }

        // Ensure step size doesn't exceed the max allowable size
        if (current_step_size > move->step_size_max) {
            current_step_size = move->step_size_max;
        }
        
        if (current_step_size < min_threshold) {
            throw runtime_error("Stepsize below " + to_string(min_threshold));
        }
        
        // Update the step size in the StepDriverBase object
        move->step_size = current_step_size;

        out << "Adjusted " << move->name 
             << " to " << move->step_size 
             << " (rate: " << acc_rate << ")"
             << newline;
        return false;
    }

    // Full auto-adjust function
    void full_auto_adjust(
        shared_ptr<StepDriverBase> step_driver,
        vector<WalkerConfig>& walkers,
        double Emax_of_step
    ) {
        int iteration = 0;

        while (true) {
            if (iteration > max_iterations_) {
                throw runtime_error("Exceeded max_iterations!");
            }
            if (step_driver->step_size >= step_driver->step_size_max) break;
            double total_accepted = 0;
            double total_tried = 0;

            // Test on a subset of walker configurations
            for (int i = 0; i < n_samples_per_move_type_; ++i) {
                int walker_index = rng_engine.random_int(0, walkers.size() - 1);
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
            if (adjust(step_driver, acceptance_rate))  break;

            // Increment iteration count
            iteration++;
        }
    }
};

class MCMCHandler {
public:
    vector<shared_ptr<StepDriverBase>> step_drivers;
    RNG rng_engine;
    int walklength;
    std::vector<double> probabilities;
    int num_steps = 0;

    MCMCHandler() {}

    MCMCHandler(
        RNG rng_engine,
        int walklength,
        int n_parallel
    ) 
    : 
    step_drivers(),
    rng_engine(std::move(rng_engine)),
    walklength(walklength / n_parallel)
    {
        if (walklength % n_parallel != 0) {
            throw runtime_error("walklength needs to be divisible by n_parallel!");
        }
    }

    // Copy assignment Operator
    MCMCHandler& operator=(const MCMCHandler& other) noexcept {
        if (this != &other) {
            // Move the vector of shared_ptr
            // cout << "Move assignment called" << endl;
            step_drivers = other.step_drivers;

            // Transfer other resources
            rng_engine = other.rng_engine;
            walklength = other.walklength;
            probabilities = other.probabilities;
            num_steps = other.num_steps;
        }
        return *this;
    }
    
    // Move Constructor
    MCMCHandler(MCMCHandler&& other) noexcept
        : step_drivers(std::move(other.step_drivers)),  // Move the vector of shared_ptr
          rng_engine(std::move(other.rng_engine)),  // Reference, no move needed
          walklength(other.walklength),
          probabilities(std::move(other.probabilities)),
          num_steps(other.num_steps)
    {
        // cout << "Move constructor called" << endl;
        // Transfer any additional state if needed
    }

    // Move Assignment Operator
    // MCMCHandler& operator=(MCMCHandler&& other) noexcept {
    //     if (this != &other) {
    //         // Move the vector of shared_ptr
    //         cout << "Move assignment called" << endl;
    //         step_drivers = other.step_drivers;

    //         // Transfer other resources
    //         rng_engine = std::move(other.rng_engine);
    //         walklength = other.walklength;
    //         probabilities = other.probabilities;
    //     }
    //     return *this;
    // }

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
    bool perform_random_walk(WalkerConfig& walker, double Emax) {
        for (int step = 0; step < walklength; ++step) {
            int selected_driver = select_step();
            auto& driver = step_drivers[selected_driver];

            // Run the selected step driver
            driver->run(walker, driver->step_size, Emax);

            if (isinf(walker.energy)) {
                return false;
            }
        }
        return true;
    }

    const std::vector<std::shared_ptr<StepDriverBase>>& get_moves() const {
        return step_drivers;
    }

    // Print acceptance rates for all registered step types
    // void print_acc_rates() const {
    //     std::cout << "Acceptance Rates for Step Types:" << std::endl;
    //     std::cout << std::fixed << std::setprecision(2);

    //     for (const auto& driver : step_drivers) {
    //         double acc_rate = driver->calculate_acceptance_rate() * 100.0; // Convert to percentage
    //         std::cout << "Step Type: " << driver->name
    //                   << " - Acceptance Rate: " << acc_rate << "%" << std::endl;
    //     }
    // }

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

private:

    // Helper function to select a step driver based on the calculated probabilities
    int select_step() {
        double rand_num = rng_engine.random_float();
        double cumulative_prob = 0.0;

        for (size_t i = 0; i < probabilities.size(); ++i) {
            cumulative_prob += probabilities[i];
            if (rand_num <= cumulative_prob) {
                return i;
            }
        }

        return probabilities.size() - 1;
    }
};

#endif // MCMCHandler_HPP
