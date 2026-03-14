
#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include <numeric>
#include <sstream>
#include <Eigen/Dense>
#include <Eigen/Core>
#include <random>
#include "RNG.hpp"
#include "MCMoves.hpp"
#include "StructureUtils.hpp"
#include "InteractionModel.hpp"
#include "test_data.hpp"

using namespace std;

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

const Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> positions(2., 1., 1.);

// Mock Interaction Model for Testing
class MockInteractionModel : public InteractionModelBase {
public:
    MockInteractionModel() {}

    double eval_potential_energy(const WalkerConfig& walker) const override {
        // Mock energy evaluation: set energy based on cell determinant
        return walker.cell.determinant();
    }

};

// Function to test StretchStepDriver
void testStretchStepDriver() {
    // Setup
    auto rng_engine = make_shared<RNG>(12345);
    double test_pressure = 0.0;
    auto interaction_model = std::make_shared<MockInteractionModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, test_pressure, "NPT");

    double step_size = 0.1;
    double step_size_max = 0.5;
    double min_rate = 0.1;
    double max_rate = 0.9;
    double cell_min_aspect_ratio = 0.9;
    int n_calls = 10;
    double Emax = 10.0;

    // Initialize WalkerConfig
    WalkerConfig walker(
        Eigen::MatrixXd::Random(10, 3),
        Eigen::Matrix3d::Identity()
    );

    // Create StretchStepDriver instance
    StretchStepDriver stretch_driver(
        model, 
        n_calls, 
        step_size, 
        step_size_max, 
        min_rate, 
        max_rate, 
        rng_engine,
        cell_min_aspect_ratio
    );

    // Run the stretch step
    [[maybe_unused]] int result = stretch_driver.run(walker, step_size, Emax);
    assert(result == 1 || result == 0);

    // Check that the cell transformation is applied
    std::cout << "StretchStepDriver Test - New Cell Matrix:\n" << walker.cell << std::endl;
    std::cout << "StretchStepDriver Test - Energy: " << walker.energy << std::endl;
}

// Function to test ShearStepDriver
void testShearStepDriver() {
    // Setup
    auto rng_engine = make_shared<RNG>(12345);
    double test_pressure = 0.0;
    auto interaction_model = std::make_shared<MockInteractionModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, test_pressure, "NPT");

    double step_size = 0.1;
    double step_size_max = 0.5;
    double min_rate = 0.1;
    double max_rate = 0.9;
    double cell_min_aspect_ratio = 0.9;
    int n_calls = 10;
    double Emax = 10.0;

    // Initialize WalkerConfig
    WalkerConfig walker(
        Eigen::MatrixXd::Random(10, 3),
        Eigen::Matrix3d::Identity() * 3
    );

    // Create ShearStepDriver instance
    ShearStepDriver shear_driver(
        model, 
        n_calls, 
        step_size, 
        step_size_max, 
        min_rate, 
        max_rate, 
        rng_engine,
        cell_min_aspect_ratio
    );

    // Run the shear step
    [[maybe_unused]] int result = shear_driver.run(walker, step_size, Emax);
    assert(result == 1 || result == 0);

    // Check that the cell transformation is applied
    std::cout << "ShearStepDriver Test - New Cell Matrix:\n" << walker.cell << std::endl;
    std::cout << "ShearStepDriver Test - Energy: " << walker.energy << std::endl;
}


void test_volume_step() {

    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = make_shared<RNG>(12345);
    auto interaction_model = make_shared<JaglaModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");

    VolumeStepDriver volume_step(
        model,
        10,            // n_calls 
        .1,            // step_size 
        5.,            // step_size_max 
        0.2,           // min_rate 
        0.5,           // max_rate 
        rng_engine,    // rng_engine 
        false,         // MC_cell_flat_V_prior 
        0.1,           // min_volume_per_atom 
        100.            // max_volume_per_atom 
    );

    model->eval_energy(walker);
    auto e0 = walker.energy;
    cout << "Energy before: " << e0 << endl;
    auto acc = volume_step.run(walker, 0.1, 5.);

    auto e1 = walker.energy;
    cout << "Accept: " << acc << endl;
    cout << "Energy after: " << e1 << endl;

    assert(acc == 1);
    if (acc) {
        assert(walker.positions != ex.positions);
        assert(walker.cell != ex.cell);
    }

    assert(
        not are_close(
            get_volume(old_cell), 
            get_volume(walker.cell), 
            1.e-12
        )
    );
}

void test_atom_sweep_step() {
    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell);
    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = make_shared<RNG>(12345);
    auto interaction_model = make_shared<JaglaModel>();
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");

    SweepStepDriver step(
        model,
        10,
        1.,
        5.,
        0.2,
        0.5,
        rng_engine,
        positions.rows()
    );

    model->eval_energy(walker);
    auto e0 = walker.energy;
    cout << "Energy before: " << e0 << endl;
    auto acc = step.run(walker, 0.1, 5.);

    auto e1 = walker.energy;
    cout << "Accept: " << acc << endl;
    cout << "Energy after: " << e1 << endl;

    if (acc) {
        assert(walker.positions != ex.positions);
    }

    assert(
        are_close(
            get_volume(old_cell), 
            get_volume(walker.cell), 
            1.e-12
        )
    );
}



void test_toy_volume_step() {
    std::cout << "ToyVolumeStepDriver Test: " << std::endl;

    Eigen::Matrix3d cell;
    cell << 5, 0, 0,
            0, 1, 0,
            0, 0, 1;
    cell *= 2;

    Eigen::MatrixXd positions;
    positions.resize(2, 3);
    positions << 1, 0, 0,
                3, 0, 0;
    positions *= 2;

    WalkerConfig walker(positions, cell);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = make_shared<RNG>(12345);
    auto interaction_model = make_shared<ToyModel>(10.);
    auto model = std::make_shared<LikelihoodModel>(interaction_model, 0.0, "NPT");

    ToyVolumeStepDriver volume_step(
        model,
        10,            // n_calls 
        .1,            // step_size 
        5.,            // step_size_max 
        0.2,           // min_rate 
        0.5,           // max_rate 
        rng_engine,    // rng_engine 
        false,         // MC_cell_flat_V_prior 
        0.1,           // min_volume_per_atom 
        100.            // max_volume_per_atom 
    );

    model->eval_energy(walker);
    auto e0 = walker.energy;
    cout << "Energy before: " << e0 << endl;
    auto acc = volume_step.run(walker, 0.1, 5.);

    auto e1 = walker.energy;
    cout << "Accept: " << acc << endl;
    cout << "Energy after: " << e1 << endl;
    cout << "try: " << volume_step.get_tried_steps() << std::endl;
    cout << "acc: " << volume_step.get_accepted_steps() << std::endl;

    assert(acc == 1);
    if (acc) {
        assert(walker.positions != positions);
        assert(walker.cell != cell);
    }

    assert(
        not are_close(
            get_volume(old_cell), 
            get_volume(walker.cell), 
            1.e-12
        )
    );
}

int main() {

    test_volume_step();

    test_atom_sweep_step();

    testStretchStepDriver();

    testShearStepDriver();

    test_toy_volume_step();

    return 0;
}