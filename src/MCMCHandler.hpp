#ifndef MCMCHandler_HPP
#define MCMCHandler_HPP

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include "RNG.hpp"
#include "StructureUtils.hpp"
#include "MCMoves.hpp"



// class StepsizeHandler {
// public:
//     int n_batch;
//     int n_samples_per_move_type;
//     double MC_adjust_step_factor;
//     int adjust_step_interval;
//     bool adjust_smart;
//     bool throw_small_error;

//     std::vector<double> move_min_rates;
//     std::vector<double> move_max_rates;

//     StepsizeHandler(
//         int n_batch,
//         int n_samples_per_move_type,
//         double MC_adjust_step_factor,
//         int adjust_step_interval,
//         std::vector<double> move_min_rates,
//         std::vector<double> move_max_rates,
//         bool adjust_smart = false,
//         bool throw_small_error = true
//     )
//     : n_batch(n_batch),
//       n_samples_per_move_type(n_samples_per_move_type),
//       MC_adjust_step_factor(MC_adjust_step_factor),
//       adjust_step_interval(adjust_step_interval),
//       move_min_rates(move_min_rates),
//       move_max_rates(move_max_rates),
//       adjust_smart(adjust_smart),
//       throw_small_error(throw_small_error) {}

//     std::tuple<bool, double> process_rate(
//         double rate,
//         double step_size,
//         double min_rate,
//         double max_rate,
//         double adjust_step_factor,
//         double max_step_size,
//         double& rate_store,
//         double& step_size_store
//     ) {
//         if (rate > min_rate && rate < max_rate) {
//             return std::make_tuple(false, step_size);
//         } else {
//             if (rate_store != -1) { // skip this check the first time
//                 if ((rate < min_rate && rate_store > max_rate) || 
//                     (rate > max_rate && rate_store < min_rate)) {
//                     double target = 0.5 * (min_rate + max_rate);
//                     if (std::abs(rate - target) < std::abs(rate_store - target)) {
//                         return std::make_tuple(false, step_size);
//                     } else {
//                         step_size = step_size_store;
//                         rate = rate_store;
//                         return std::make_tuple(false, step_size);
//                     }
//                 }
//             }

//             step_size_store = step_size;
//             rate_store = rate;

//             if (rate < min_rate) {
//                 step_size *= adjust_step_factor * -1;
//             } else if (rate >= max_rate) {
//                 step_size *= adjust_step_factor;
//             }

//             if (step_size > max_step_size) {
//                 step_size = max_step_size;
//             }

//             return std::make_tuple(true, step_size);
//         }
//     }

//     void adjust_step_size(
//         std::unique_ptr<StepDriverBase>> &step_driver,
//         std::vector<double> step_size,
//         std::vector<int> accept_rate
//     ) {
//         double rate_store;
//         double step_size_store;

//         for (size_t i = 0; i < step_drivers.size(); ++i) {
//             bool continue_adjust;
//             double new_step_size;

//             std::tie(continue_adjust, new_step_size) = process_rate(
//                 accept_rates[i] / double(n_samples_per_move_type),
//                 step_sizes[i],
//                 move_min_rates[i],
//                 move_max_rates[i],
//                 MC_adjust_step_factor,
//                 step_drivers[i]->step_size_max,
//                 rate_store[i],
//                 step_size_store[i]
//             );

//             if (!continue_adjust) {
//                 std::cout << "Step size is adjusted for move: " << i << std::endl;
//             }

//             step_sizes[i] = new_step_size;
//         }
//     }
// };



class StepsizeHandler {

public:
    int adjust_step_factor;

    StepsizeHandler(
        int adjust_step_factor
    ) 
    : 
    adjust_step_factor{adjust_step_factor}
    {
        
    }

    // Function to register a new move (step driver)
    void adjust(shared_ptr<StepDriverBase> move) {
        
    }

};


class MCMCHandler {

public:
    vector<shared_ptr<StepDriverBase>> step_drivers;
    int walklength;
    vector<double> probabilities;  // Probabilities based on n_calls
    vector<double> stepsizes;      // Stepsizes for each step driver
    vector<double> acc_steps;      // Stepsizes for each step driver
    vector<double> tried_steps;      // Stepsizes for each step driver
    RNG& rng_engine;               // Random number generator

    MCMCHandler(
        int walklength,
        RNG& rng_engine
    ) 
    : 
    step_drivers{step_drivers},
    walklength{walklength},
    rng_engine{rng_engine}  // Pass RNG engine to constructor
    {
    }

    // Function to register a new move (step driver)
    void register_move(shared_ptr<StepDriverBase> move) {
        step_drivers.push_back(std::move(move));
    }

    // Initialize function to compute probabilities and collect stepsizes
    void initialize() {
        double total_n_calls = 0.0;

        // First, sum all the n_calls from the step drivers
        for (const auto& driver : step_drivers) {
            total_n_calls += driver->n_calls;
        }

        // Now, compute the probabilities and collect stepsizes
        for (const auto& driver : step_drivers) {
            double prob = driver->n_calls / total_n_calls;  // Probability
            probabilities.push_back(prob);                 // Store probability
            stepsizes.push_back(driver->step_size);         // Collect step size
            acc_steps.push_back(0);
            tried_steps.push_back(0);
        }
    }

    void reset_statistics() {
        fill(acc_steps.begin(), acc_steps.end(), 0);
        fill(tried_steps.begin(), tried_steps.end(), 0);
    }

    // Function to perform the random walk
    void perform_random_walk(WalkerConfig& walker, double Emax) {
        for (int step = 0; step < walklength; ++step) {
            // Select a random step driver based on the probabilities
            int selected_driver = select_step();

            // Run the selected step driver
            auto accepted = step_drivers[selected_driver]->run(walker, stepsizes[selected_driver], Emax);
            auto tried = step_drivers[selected_driver]->tries_per_call;
            acc_steps[selected_driver] += accepted;
            tried_steps[selected_driver] += tried;
            cout << selected_driver << ", acc/tried: " << accepted << "/"  << tried << " - " << acc_steps[selected_driver]/tried_steps[selected_driver] << endl;
        }
    }

private:
    // Helper function to select a step driver based on the calculated probabilities
    int select_step() {
        double rand_num = rng_engine.random_float();  // Generate a random number between 0 and 1
        double cumulative_prob = 0.0;

        for (size_t i = 0; i < probabilities.size(); ++i) {
            cumulative_prob += probabilities[i];
            if (rand_num <= cumulative_prob) {
                return i;  // Return the index of the selected step driver
            }
        }

        return probabilities.size() - 1;  // Default to the last driver in case of rounding errors
    }
};

#endif // MCMCHandler_HPP