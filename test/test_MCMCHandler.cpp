#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random>   // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include <omp.h>
#include <Eigen/Dense>
#include <Eigen/Core>
#include "MCMoves.hpp"
#include "RNG.hpp"
#include "InteractionModel.hpp"
#include "Logger.hpp"
#include "MCMCHandler.hpp"
#include "test_data.hpp"
#include <random>

bool are_close(double a, double b, double tolerance = 1e-12) {
    return std::abs(a - b) < tolerance;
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
        shared_ptr<RNG> rng_engine
    )
    : StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        std::move(rng_engine),
        "mock"
    ) {}

    // A mock run function that simulates acceptance or rejection
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        // Randomly accept or reject a move to simulate behavior
        bool accept = rng_engine->random_float() < 0.5; // 50% chance of acceptance

        update_statistics(accept ? 1 : 0, 1); // Update stats with acceptance or rejection
        return accept ? 1 : 0;
    }
};

void testStepsizeHandler() {
    // Initialize RNG and InteractionModel
    auto main_rng = RNG();
    auto rng_engine = make_shared<RNG>(12345);
    auto model = std::make_shared<JaglaModel>(0.0);

    // Create a StepsizeHandler with an adjustment factor of 2 (doubling/halving)
    int adjust_factor = 2;
    int n_samples_per_move_type = 5;
    Logger out("");

    StepsizeHandler stepsize_handler(out, main_rng, adjust_factor,n_samples_per_move_type);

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

void test_StepsizeHandler_move_constructor() {
    Logger logger;  // Create a Logger instance to pass by reference
    RNG rng_engine; // Create an RNG instance to pass by reference

    // Create an original StepsizeHandler
    StepsizeHandler original_handler(logger, rng_engine, 0.5, 20);
    
    // Move the original handler to a new instance
    StepsizeHandler moved_handler(std::move(original_handler));

    // Ensure the original handler is no longer accessible
    // Note: We check attributes that are moved but cannot directly test references
    assert(moved_handler.max_iterations_ == 50);
    assert(moved_handler.adjust_step_factor_ == 0.5);
    assert(moved_handler.n_samples_per_move_type_ == 20);
    assert(moved_handler.min_threshold == 1.e-12);
    logger << "Logger still working" << newline;

    std::cout << "test_StepsizeHandler_move_constructor passed.\n";
}

// Test function for the StepsizeHandler move assignment operator
void test_StepsizeHandler_move_assignment_operator() {
    Logger logger;  // Create a Logger instance to pass by reference
    RNG rng_engine; // Create an RNG instance to pass by reference

    // Create an initial handler and a new handler for move assignment
    StepsizeHandler handler1(logger, rng_engine, 1.0, 30);
    StepsizeHandler handler2(logger, rng_engine, 0.5, 10);

    // Move-assign handler1 to handler2
    handler2 = std::move(handler1);

    // Ensure handler2 has the values of the moved handler1
    assert(handler2.max_iterations_ == 50);
    assert(handler2.adjust_step_factor_ == 1.0);
    assert(handler2.n_samples_per_move_type_ == 30);
    assert(handler2.min_threshold == 1.e-12);
    logger << "Logger still working" << newline;

    std::cout << "test_StepsizeHandler_move_assignment_operator passed.\n";
}


// Test function for full_auto_adjust
void test_full_auto_adjust() {
    // Initialize RNG
    auto rng_engine = make_shared<RNG>(12345);
    RNG main_rng(42); // Seed the RNG for consistent behavior in tests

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
        rng_engine      // RNG reference
    );
    Logger out("");

    // Create a StepsizeHandler
    StepsizeHandler stepsize_handler(out, main_rng, 1.5, 2); // Step adjustment factor set to 2

    // Run the full_auto_adjust with the mock driver
    stepsize_handler.full_auto_adjust(mock_driver, walkers, 100.);

    // Test outcomes
    double final_step_size = mock_driver->step_size;
    std::cout << "Final step size after adjustment: " << final_step_size << std::endl;

    // Assertions for testing purposes (adjust according to expected behavior)
    assert(final_step_size > 0.0 && final_step_size <= mock_driver->step_size_max);
    std::cout << "Test passed successfully!" << std::endl;
}

void test_MCMCHandler_move_constructor() {
    auto rng_engine = make_shared<RNG>(12345);

    MCMCHandler handler1(rng_engine, 100, 4);

    // Register some dummy moves (assuming `StepDriverBase` is properly set up)
    std::shared_ptr<StepDriverBase> dummy_move = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng_engine      // RNG reference
    );
    handler1.register_move(dummy_move);

    // Move handler1 to handler2
    MCMCHandler handler2 = std::move(handler1);

    // Ensure handler1 is empty and handler2 has taken ownership
    assert(handler1.get_moves().empty());
    assert(!handler2.get_moves().empty());
}


void test_MCMCHandler() {
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = make_shared<RNG>();
    auto model = std::make_shared<JaglaModel>(0.0);
    model->eval_energy(walker);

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

    MCMCHandler handler(rng_engine, 100, 1);
    handler.register_move(std::move(sweep_step));
    handler.register_move(std::move(volume_step));
    handler.initialize();

    auto w1 = handler.perform_random_walk(walker, 5.);

    assert(w1 != walker);
    cout << w1.energy << endl;
    cout << walker.energy << endl;
}


void test_MCMCHandler_OMP(int n_parallel) {
    omp_set_num_threads(n_parallel);
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

    std::vector<MCMCHandler> handlers_;

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto main_rng = RNG(0);
    auto model = std::make_shared<JaglaModel>(0.0);
    model->eval_energy(walker);
    vector<WalkerConfig> walkers;

    for (int i = 0; i < n_parallel; i++) {

        walkers.push_back(walker);

        // auto rng_engine = main_rng.split();
        std::shared_ptr<RNG> rng_ptr = std::make_shared<RNG>(main_rng.split());


        auto volume_step = std::make_shared<VolumeStepDriver>(
            model,
            10,            // n_calls 
            .1,            // step_size 
            5.,            // step_size_max 
            0.2,           // min_rate 
            0.5,           // max_rate 
            rng_ptr,    // rng_engine 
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
            rng_ptr,     // rng_engine
            walker.positions.rows()
        );

        MCMCHandler handler(rng_ptr, 100, 1);
        handler.register_move(std::move(sweep_step));
        handler.register_move(std::move(volume_step));
        handler.initialize();

        handlers_.push_back(std::move(handler));

    }

    vector<WalkerConfig> walked = walkers;
    #pragma omp parallel for num_threads(n_parallel)
    for (int i = 0; i < n_parallel; i++) {
        walked[i] = handlers_[i].perform_random_walk(walkers[i], 5.);
    }

    assert(walkers != walked);
    cout << "Initial energy: " << walker.energy << endl;

    // check whether walkers are properly walked. If resulting walker still
    // has initial energy, check that no steps were accepted.
    for (int i = 0; i < n_parallel; i++) {
        auto e_close = are_close(walker.energy, walked[i].energy);
        auto pos_close = (walker.positions == walked[i].positions);
        auto cell_close = (walker.cell == walked[i].cell);
        auto close = e_close && pos_close && cell_close;
        
        int total_acc = 0;
        for (auto move : handlers_[i].get_moves()) {
            cout << "n_acc: " << move->get_accepted_steps() << endl; 
            total_acc += move->get_accepted_steps();
        }
        if (close) {
            assert(total_acc == 0);
        } else {
            assert(total_acc > 0);
        }
        cout << walked[i].energy << endl;
    }

}

int main() {
    test_MCMCHandler_move_constructor();

    test_MCMCHandler();

    testStepsizeHandler();

    test_StepsizeHandler_move_constructor();

    test_StepsizeHandler_move_assignment_operator();

    test_MCMCHandler_OMP(1);
    test_MCMCHandler_OMP(2);

    return 0;
}
