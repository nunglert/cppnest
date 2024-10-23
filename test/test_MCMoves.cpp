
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
#include "test_data.hpp"
#include <random>

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

const Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> positions(2., 1., 1.);

void test_volume_step() {

    auto ex = JaglaExampleConfig();
    WalkerConfig walker(ex.positions, ex.cell, 10.);

    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = RNG();
    auto model = make_shared<JaglaModel>(0.0);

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
    WalkerConfig walker(ex.positions, ex.cell, 10.);
    [[maybe_unused]] auto old_cell = walker.cell;
    
    auto rng_engine = RNG(0);
    auto model = make_shared<JaglaModel>(0.0);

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

int main() {

    test_volume_step();

    test_atom_sweep_step();

    return 0;
}