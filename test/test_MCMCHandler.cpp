#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random>   // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include "utils.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include "MCMoves.hpp"
#include "RNG.hpp"
#include "InteractionModel.hpp"
#include "MCMCHandler.hpp"
#include "test_data.hpp"
#include <random>

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

void testStepsizeHandler() {
    // Initialize RNG and InteractionModel
    auto rng_engine = RNG();
    auto model = std::make_shared<JaglaModel>(0.0);

    // Create a StepsizeHandler with an adjustment factor of 2 (doubling/halving)
    int adjust_factor = 2;
    StepsizeHandler stepsize_handler(rng_engine, adjust_factor);

    // Initialize WalkerConfig for testing
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell, 10.);

    // Create VolumeStepDriver
    auto volume_step = std::make_shared<VolumeStepDriver>(
        model,
        10,            // n_calls 
        .1,            // step_size 
        5.,            // step_size_max 
        0.2,           // min_rate 
        0.5,           // max_rate 
        rng_engine,    // rng_engine 
        false,         // MC_cell_flat_V_prior 
        0.1,           // min_volume_per_atom 
        100.           // max_volume_per_atom 
    );

    // Create SweepStepDriver
    auto sweep_step = std::make_shared<SweepStepDriver>(
        model,
        10,             // n_calls
        1.,             // step_size
        5.,             // step_size_max
        0.2,            // min_rate
        0.5,            // max_rate
        rng_engine,     // rng_engine
        walker.positions.rows()
    );

    // Simulate an acceptance rate lower than the minimum acceptance rate
    double low_acceptance_rate = 0.1;  // Below min_rate for both steps
    stepsize_handler.adjust(volume_step, low_acceptance_rate);
    stepsize_handler.adjust(sweep_step, low_acceptance_rate);

    // Check if step sizes are decreased correctly
    assert(volume_step->step_size < 0.1 && "Volume step size should decrease for low acceptance rate.");
    assert(sweep_step->step_size < 1.0 && "Sweep step size should decrease for low acceptance rate.");

    // Simulate an acceptance rate higher than the maximum acceptance rate
    double high_acceptance_rate = 0.6;  // Above max_rate for both steps
    stepsize_handler.adjust(volume_step, high_acceptance_rate);
    stepsize_handler.adjust(sweep_step, high_acceptance_rate);

    // Check if step sizes are increased correctly
    assert(volume_step->step_size > 0.1 && "Volume step size should increase for high acceptance rate.");
    assert(sweep_step->step_size > 1.0 && "Sweep step size should increase for high acceptance rate.");

    std::cout << "StepsizeHandler tests passed successfully!" << std::endl;
}

int main() {
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell, 10.);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = RNG();
    auto model = std::make_shared<JaglaModel>(0.0);

    auto volume_step = std::make_shared<VolumeStepDriver>(
        model,
        10,            // n_calls 
        .1,            // step_size 
        5.,            // step_size_max 
        0.2,           // min_rate 
        0.5,           // max_rate 
        rng_engine,    // rng_engine 
        false,         // MC_cell_flat_V_prior 
        0.1,           // min_volume_per_atom 
        100.           // max_volume_per_atom 
    );

    auto sweep_step = std::make_shared<SweepStepDriver>(
        model,
        10,             // n_calls
        1.,             // step_size
        5.,             // step_size_max
        0.2,            // min_rate
        0.5,            // max_rate
        rng_engine,     // rng_engine
        walker.positions.rows()
    );

    MCMCHandler handler(rng_engine, 100);
    handler.register_move(std::move(sweep_step));
    handler.register_move(std::move(volume_step));
    handler.initialize();

    handler.perform_random_walk(walker, 5.);

    // Run the StepsizeHandler test
    testStepsizeHandler();

    return 0;
}
