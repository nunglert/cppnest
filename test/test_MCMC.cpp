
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

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

double energy_fn(WalkerConfig walker, double pressure) {
    return 2.1231233;
}

int main() {

    Eigen::DiagonalMatrix<double, 3> cubic_cell(1., 1., 1.);
    Eigen::DiagonalMatrix<double, 3> ortho_cell(2., 1., 1.);

    assert(get_volume(cubic_cell) == 1.);
    assert(get_volume(ortho_cell) == 2.);
    
    assert(min_aspect_ratio(cubic_cell) == 1.);
    assert(are_close(min_aspect_ratio(ortho_cell), 0.793701));
    
    Eigen::DiagonalMatrix<double, 3> positions(2., 1., 1.);

    WalkerConfig walker(positions, cubic_cell, 10.);
    
    VolumeStepDriver volume_step(
        energy_fn,
        10,
        1.,
        5.,
        0.2,
        0.5,
        false,
        0.1,
        10.
    );

    auto [acc, new_walker] = volume_step.run(walker, 0.1, 5., 0.);

    cout << acc << endl;
    cout << new_walker.energy << endl;

    assert(acc == 1);
    assert(get_volume(new_walker.cell) != get_volume(walker.cell));

    return 0;
}