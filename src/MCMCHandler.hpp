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

    MCMCHandler(
        vector<shared_ptr<StepDriverBase>> step_drivers
    ) 
    : 
    step_drivers{step_drivers}
    {
        
    }

    // Function to register a new move (step driver)
    void register_move(shared_ptr<StepDriverBase> move) {
        step_drivers.push_back(std::move(move));
    }

    void initialize() {
        for (auto driver : step_drivers) {
            
        }
    }



};

#endif // MCMCHandler_HPP


