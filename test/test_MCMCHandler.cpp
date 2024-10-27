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
#include "Logger.hpp"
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
    int n_samples_per_move_type = 5;
    Logger out("");

    StepsizeHandler stepsize_handler(out, rng_engine, adjust_factor,n_samples_per_move_type);

    // Initialize WalkerConfig for testing
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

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
    [[maybe_unused]] auto volume_stepsize = volume_step->step_size;
    [[maybe_unused]] auto sweep_stepsize = volume_step->step_size;
    stepsize_handler.adjust(volume_step, high_acceptance_rate);
    stepsize_handler.adjust(sweep_step, high_acceptance_rate);

    // Check if step sizes are increased correctly
    assert(volume_step->step_size > volume_stepsize && "Volume step size should increase for high acceptance rate.");
    assert(sweep_step->step_size > sweep_stepsize && "Sweep step size should increase for high acceptance rate.");

    std::cout << "StepsizeHandler tests passed successfully!" << std::endl;
}

// A Mock class derived from StepDriverBase to simulate behavior for testing
class MockStepDriver : public StepDriverBase {
public:
    MockStepDriver(
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        RNG& rng_engine
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        rng_engine,
        "mock"
    ) {}

    // A mock run function that simulates acceptance or rejection
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        // Randomly accept or reject a move to simulate behavior
        bool accept = rng_engine.random_float() < 0.5; // 50% chance of acceptance

        update_statistics(accept ? 1 : 0, 1); // Update stats with acceptance or rejection
        return accept ? 1 : 0;
    }
};

// Test function for full_auto_adjust
void test_full_auto_adjust() {
    // Initialize RNG
    RNG rng(42); // Seed the RNG for consistent behavior in tests

    // Create mock walkers
    int n_walkers = 10;
    std::vector<WalkerConfig> walkers;
    for (int i = 0; i < n_walkers; ++i) {
        // Initialize each walker with dummy data
        Eigen::MatrixXd positions = Eigen::MatrixXd::Random(5, 3); // 5 atoms, 3D positions
        Eigen::Matrix3d cell = Eigen::Matrix3d::Identity(); // Simple identity cell
        // double energy = rng.random_float(); // Random energy
        walkers.emplace_back(positions, cell);
    }

    // Create the MockStepDriver
    auto mock_driver = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng      // RNG reference
    );
    Logger out("");

    // Create a StepsizeHandler
    StepsizeHandler stepsize_handler(out, rng, 1.5, 2); // Step adjustment factor set to 2

    // Run the full_auto_adjust with the mock driver
    stepsize_handler.full_auto_adjust(mock_driver, walkers, 100.);

    // Test outcomes
    double final_step_size = mock_driver->step_size;
    std::cout << "Final step size after adjustment: " << final_step_size << std::endl;

    // Assertions for testing purposes (adjust according to expected behavior)
    assert(final_step_size > 0.0 && final_step_size <= mock_driver->step_size_max);
    std::cout << "Test passed successfully!" << std::endl;
}

void test_move_constructor() {
    RNG rng(12345);
    MCMCHandler handler1(move(rng), 100, 4);

    // Register some dummy moves (assuming `StepDriverBase` is properly set up)
    std::shared_ptr<StepDriverBase> dummy_move = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng      // RNG reference
    );
    handler1.register_move(dummy_move);

    // Move handler1 to handler2
    MCMCHandler handler2 = std::move(handler1);

    // Ensure handler1 is empty and handler2 has taken ownership
    assert(handler1.get_moves().empty());
    assert(!handler2.get_moves().empty());
}

int main() {
    test_move_constructor();


    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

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

    MCMCHandler handler(move(rng_engine), 100, 1);
    handler.register_move(std::move(sweep_step));
    handler.register_move(std::move(volume_step));
    handler.initialize();

    handler.perform_random_walk(walker, 5.);

    // Run the StepsizeHandler test
    testStepsizeHandler();

    return 0;
}
