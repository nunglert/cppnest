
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
#include "MCMC.hpp"
#include "RNG.hpp"
#include "InteractionModel.hpp"
#include <random>

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

double energy_fn(WalkerConfig walker, double pressure) {
    return 2.1231233;
}

const Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);
const Eigen::DiagonalMatrix<double, 3> positions(2., 1., 1.);

void test_get_volume() {
    assert(get_volume(cubic_cell) == 1.);
    assert(get_volume(ortho_cell) == 2.);
}

void test_min_aspect_ratio() {
    assert(min_aspect_ratio(cubic_cell) == 1.);
    assert(are_close(min_aspect_ratio(ortho_cell), 0.793701));
}

void test_volume_step() {
    WalkerConfig walker(positions, cubic_cell, 10.);
    
    auto rng_engine = RNG();
    auto model = make_shared<JaglaModel>(0.0);

    VolumeStepDriver volume_step(
        model,
        10,
        1.,
        5.,
        0.2,
        0.5,
        rng_engine,
        false,
        0.1,
        10.
    );

    auto [acc, new_walker] = volume_step.run(walker, 0.1, 5.);

    cout << acc << endl;
    cout << new_walker.energy << endl;

    assert(acc == 1);
    assert(
        not are_close(
            get_volume(new_walker.cell), 
            get_volume(walker.cell), 
            1.e-12
        )
    );
}

void test_atom_sweep_step() {
    WalkerConfig walker(positions, cubic_cell, 10.);
    
    auto rng_engine = RNG();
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
    cout << "Energy before: " << walker.energy << endl;
    auto [acc, new_walker] = step.run(walker, 0.1, 5.);

    cout << acc << endl;
    cout << new_walker.energy << endl;

    assert(acc == 1);
    assert(
        are_close(
            get_volume(new_walker.cell), 
            get_volume(walker.cell), 
            1.e-12
        )
    );
}

int main() {

    test_get_volume();

    test_min_aspect_ratio();

    test_volume_step();

    test_atom_sweep_step();

    return 0;
}