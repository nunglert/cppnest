
#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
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

int main() {
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell, 10.);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = RNG();
    auto model = make_shared<JaglaModel>(0.0);

    auto volume_step = make_shared<VolumeStepDriver>(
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

    auto sweep_step = make_shared<SweepStepDriver>(
        model,
        10,             // n_calls
        1.,             // step_size
        5.,             // step_size_max
        0.2,            // min_rate
        0.5,            // max_rate
        rng_engine,     // rng_engine
        walker.positions.rows()
    );

    MCMCHandler handler(100, rng_engine);
    handler.register_move(std::move(sweep_step));
    handler.register_move(std::move(volume_step));
    handler.initialize();

    handler.perform_random_walk(walker, 5.);
    return 0;
}