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
#include "PrintUtils.hpp"
#include "MCMCHandler.hpp"
#include "test_data.hpp"
#include <random>

using namespace std;

bool are_close(double a, double b, double tolerance = 1e-12) {
    return std::abs(a - b) < tolerance;
}


// A Mock class derived from StepDriverBase to simulate behavior for testing
class MockStepDriver : public StepDriverBase {
double target_acc;
string direction;

public:
    MockStepDriver(
        int n_calls,
        double step_size,
        double step_size_max,
        double min_rate,
        double max_rate,
        shared_ptr<RNG> rng_engine,
        double target_acc,
        string direction
    )
    : 
    StepDriverBase(
        n_calls,
        1,
        step_size,
        step_size_max,
        min_rate,
        max_rate,
        std::move(rng_engine),
        "mock"
    ),
    target_acc(target_acc)
    {

    }

    // A mock run function that simulates acceptance or rejection
    int run(WalkerConfig& walker, double step_size, double Emax) override {
        // Randomly accept or reject a move to simulate behavior
        bool accept = rng_engine->random_float() < target_acc; // 50% chance of acceptance

        if (direction == "up") {
            target_acc += 0.001;
        } else if (direction == "down") {
            target_acc -= 0.001;
        } else {
            target_acc += 0.01 * (rng_engine->random_float() - 0.5);
        }

        update_statistics(accept ? 1 : 0, 1); // Update stats with acceptance or rejection
        return accept ? 1 : 0;
    }
};

void testStepsizeHandler() {
    // Initialize RNG and InteractionModel
    auto rng_engine = make_shared<RNG>(12345);
    auto interaction_model = make_shared<JaglaModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");

    // Create a StepsizeHandler with an adjustment factor of 2 (doubling/halving)
    int adjust_factor = 2;
    int n_samples_per_move_type = 100;
    auto out = make_shared<Logger>("");

    StepsizeHandler stepsize_handler(rng_engine, adjust_factor,n_samples_per_move_type);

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
    auto logger = make_shared<Logger>("");
    auto rng_engine = make_shared<RNG>(12345);

    // Create an original StepsizeHandler
    StepsizeHandler original_handler(rng_engine, 0.5, 20);
    
    // Move the original handler to a new instance
    StepsizeHandler moved_handler(std::move(original_handler));

    // Ensure the original handler is no longer accessible
    // Note: We check attributes that are moved but cannot directly test references
    assert(moved_handler.max_iterations_ == 50);
    assert(moved_handler.adjust_step_factor_ == 0.5);
    assert(moved_handler.n_samples_per_move_type_ == 20);
    assert(moved_handler.min_threshold == 1.e-12);
    *logger << "Logger still working" << newline;

    std::cout << "test_StepsizeHandler_move_constructor passed.\n";
}

// Test function for the StepsizeHandler move assignment operator
void test_StepsizeHandler_move_assignment_operator() {
    auto logger = make_shared<Logger>("");
    auto rng_engine = make_shared<RNG>(12345);

    // Create an initial handler and a new handler for move assignment
    StepsizeHandler handler1(rng_engine, 1.0, 30);
    StepsizeHandler handler2(rng_engine, 0.5, 10);

    // Move-assign handler1 to handler2
    handler2 = std::move(handler1);

    // Ensure handler2 has the values of the moved handler1
    assert(handler2.max_iterations_ == 50);
    assert(handler2.adjust_step_factor_ == 1.0);
    assert(handler2.n_samples_per_move_type_ == 30);
    assert(handler2.min_threshold == 1.e-12);
    *logger << "Logger still working" << newline;

    std::cout << "test_StepsizeHandler_move_assignment_operator passed.\n";
}


void test_adjust() {
    auto rng_engine = make_shared<RNG>(12345);
    double min_acceptance_rate = 0.2;
    double max_acceptance_rate = 0.8;
    auto mock_driver = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        min_acceptance_rate,     // Min acceptance rate
        max_acceptance_rate,     // Max acceptance rate
        rng_engine,      // RNG reference
        0.9,
        "stable"
    );
    auto out = make_shared<Logger>("");

    // Create a StepsizeHandler
    StepsizeHandler stepsize_handler(
        rng_engine,  // rng_engine         
        1.5,         // adjust_step_factor 
        100          // n_samples_per_move_type
    );

    {
        // step_size should go down
        auto initial_ss = mock_driver->step_size;
        [[maybe_unused]] auto finished = stepsize_handler.adjust(mock_driver, min_acceptance_rate - 0.1);
        assert(!finished);
        std::cout << "initial_ss: " << initial_ss << " -> "
                <<  "adjusted_ss: " << mock_driver->step_size  <<std::endl;
        assert((initial_ss - mock_driver->step_size) > 1.e-12);
    }

    {
        // step_size should stay constant
        auto initial_ss = mock_driver->step_size;
        [[maybe_unused]] auto finished = stepsize_handler.adjust(
            mock_driver, (min_acceptance_rate + max_acceptance_rate) / 2
        );
        assert(finished);
        std::cout << "initial_ss: " << initial_ss << " -> "
                <<  "adjusted_ss: " << mock_driver->step_size  <<std::endl;
        assert((initial_ss - mock_driver->step_size) < 1.e-12);
    }

    {
        // step_size should go up
        auto initial_ss = mock_driver->step_size;
        [[maybe_unused]] auto finished = stepsize_handler.adjust(mock_driver, max_acceptance_rate + 0.1);
        assert(!finished);
        std::cout << "initial_ss: " << initial_ss << " -> "
                <<  "adjusted_ss: " << mock_driver->step_size  <<std::endl;
        assert((initial_ss - mock_driver->step_size) < -1.e-12);
    }

}

// Test function for full_auto_adjust
void test_full_auto_adjust() {
    std::cout << "test_full_auto_adjust ----------------------------" << std::endl;
    // Initialize RNG
    auto rng_engine = make_shared<RNG>(12345);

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

    // stepsize should go down
    auto mock_driver_below = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng_engine,      // RNG reference
        0.05,
        "up"
    );

    // stepsize should stay constant
    auto mock_driver_inside = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng_engine,      // RNG reference
        0.4,
        "down"
    );

    // stepsize should go up
    auto mock_driver_above = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng_engine,      // RNG reference
        0.9,
        "stable"
    );
    auto out = make_shared<Logger>("");

    // Create a StepsizeHandler
    StepsizeHandler stepsize_handler(
        rng_engine,  // rng_engine         
        1.5,         // adjust_step_factor 
        100          // n_samples_per_move_type
    );


    {
        // step_size should go down
        std::cout << "... Testing below window" << std::endl;
        
        auto mock_driver = mock_driver_below;
        auto initial_ss = mock_driver->step_size;
        // Run the full_auto_adjust with the mock driver
        stepsize_handler.full_auto_adjust(mock_driver, walkers, 100.);

        std::vector<std::vector<std::vector<double>>> full_adjust_stat;
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat;
        full_adjust_stat.push_back(stepsize_handler.adjust_statistics);
        all_full_adjust_stat.push_back(full_adjust_stat);
        printAllAdjustStat(out, all_full_adjust_stat, {"mock"}, 8);

        // Test outcomes
        double final_step_size = mock_driver->step_size;
        std::cout << "initial_ss: " << initial_ss << " -> "
                <<  "adjusted_ss: " << final_step_size  <<std::endl;
        assert((initial_ss - final_step_size) > 1.e-12);

        // Assertions for testing purposes (adjust according to expected behavior)
        assert(final_step_size > 0.0 && final_step_size <= mock_driver->step_size_max);
        std::cout << "Test passed successfully!" << std::endl;
    }

    {
        // step_size should stay approximately constant
        std::cout << "... Testing inside window" << std::endl;
        auto mock_driver = mock_driver_inside;
        // Run the full_auto_adjust with the mock driver
        stepsize_handler.full_auto_adjust(mock_driver, walkers, 100.);

        std::vector<std::vector<std::vector<double>>> full_adjust_stat;
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat;
        full_adjust_stat.push_back(stepsize_handler.adjust_statistics);
        all_full_adjust_stat.push_back(full_adjust_stat);
        printAllAdjustStat(out, all_full_adjust_stat, {"mock"}, 8);

        // Test outcomes
        double final_step_size = mock_driver->step_size;
        std::cout << "Final step size after adjustment: " << final_step_size << std::endl;

        // Assertions for testing purposes (adjust according to expected behavior)
        assert(final_step_size > 0.0 && final_step_size <= mock_driver->step_size_max);
        std::cout << "Test passed successfully!" << std::endl;
    }

    {
        // step_size should go up
        std::cout << "... Testing above window" << std::endl;
        auto mock_driver = mock_driver_above;
        auto initial_ss = mock_driver->step_size;
        // Run the full_auto_adjust with the mock driver
        stepsize_handler.full_auto_adjust(mock_driver, walkers, 100.);

        std::vector<std::vector<std::vector<double>>> full_adjust_stat;
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat;
        full_adjust_stat.push_back(stepsize_handler.adjust_statistics);
        all_full_adjust_stat.push_back(full_adjust_stat);
        printAllAdjustStat(out, all_full_adjust_stat, {"mock"}, 8);

        // Test outcomes
        double final_step_size = mock_driver->step_size;
        std::cout << "initial_ss: " << initial_ss << " -> "
                <<  "adjusted_ss: " << final_step_size  <<std::endl;
        assert((initial_ss - final_step_size) < -1.e-12);

        // Assertions for testing purposes (adjust according to expected behavior)
        assert(final_step_size > 0.0 && final_step_size <= mock_driver->step_size_max);
        std::cout << "Test passed successfully!" << std::endl;
    }
}

void test_MCMCHandler_move_constructor() {
    std::cout << "test_MCMCHandler_move_constructor ----------------------------" << std::endl;
    auto rng_engine = make_shared<RNG>(12345);

    MCMCHandler handler1(rng_engine, 100, 4);

    // Register some dummy moves (assuming `StepDriverBase` is properly set up)
    std::shared_ptr<StepDriverBase> dummy_move = std::make_shared<MockStepDriver>(
        1,       // n_calls
        0.1,     // Initial step size
        1.0,     // Max step size
        0.2,     // Min acceptance rate
        0.8,     // Max acceptance rate
        rng_engine,      // RNG reference
        0.5,
        "stable"
    );
    handler1.register_move(dummy_move);

    // Move handler1 to handler2
    MCMCHandler handler2 = std::move(handler1);

    // Ensure handler1 is empty and handler2 has taken ownership
    assert(handler1.get_moves().empty());
    assert(!handler2.get_moves().empty());
}


void test_MCMCHandler() {
    std::cout << "test_MCMCHandler ----------------------------" << std::endl;
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = make_shared<RNG>();
    auto interaction_model = make_shared<JaglaModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");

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
    std::cout << "test_MCMCHandler_OMP ----------------------------" << std::endl;
    omp_set_num_threads(n_parallel);
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

    std::vector<MCMCHandler> handlers_;

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto main_rng = RNG(0);
    auto interaction_model = make_shared<JaglaModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");
    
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

void test_EnergyPerturbation() {
    std::shared_ptr<RNG> rng_ptr = std::make_shared<RNG>();

    EnergyPerturbation perturbator(rng_ptr, 1e-12, "");
    double emax, e_in, e_out;

    emax = 0.1;
    e_in = 0.1;
    e_out = perturbator.run(e_in, emax);
    assert((e_out < emax));
    std::cout << (e_out < emax) << std::endl;

    emax = 100.;
    e_in = 100.;
    e_out = perturbator.run(e_in, emax);
    assert((e_out < emax));
    std::cout << (e_out < emax) << std::endl;

}

int main() {
    test_MCMCHandler_move_constructor();

    test_MCMCHandler();

    testStepsizeHandler();

    test_StepsizeHandler_move_constructor();

    test_StepsizeHandler_move_assignment_operator();

    test_adjust();
    test_full_auto_adjust();

    test_MCMCHandler_OMP(1);
    test_MCMCHandler_OMP(2);

    test_EnergyPerturbation();
    return 0;
}
