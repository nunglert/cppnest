/// \file
/// \brief Test ex12::Vector::~Vector()

#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include "NestedSampling.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include "../matplotlib-cpp/matplotlibcpp.h"

namespace plt = matplotlibcpp;

int main() {
    plt::backend("TkAgg");
    using namespace Eigen;

    double a = morse(10);
    std::cout << a;

    VectorXd v(3);
    v << 1, 2, 3;

    cout << "Vector v:\n" << v << endl;


    MatrixXd m(2, 2);
    m(0, 0) = 3;
    m(1, 0) = 2.5;
    m(0, 1) = -1;
    m(1, 1) = m(1, 0) + m(0, 1);

    cout << "Matrix m:\n" << m << endl;

    // VectorXd x = VectorXd::LinSpaced(100, 0, 2 * M_PI);
    // VectorXd y = x.array().sin();

    // vector<double> x_vec(x.data(), x.data() + x.size());
    // vector<double> y_vec(y.data(), y.data() + y.size());

    // Plot the data
    // plt::plot(x_vec, y_vec);
    // plt::xlabel("x");
    // plt::ylabel("sin(x)");
    // plt::title("Sine Wave");
    // plt::show();

    VectorXd x = VectorXd::LinSpaced(100, 0, 5);
    VectorXd y = morse_potential(x);

    vector<double> x_vec(x.data(), x.data() + x.size());
    vector<double> y_vec(y.data(), y.data() + y.size());

    // plt::plot(x_vec, y_vec);
    // plt::xlabel("x");
    // plt::ylabel("sin(x)");
    // plt::title("Sine Wave");
    // plt::show();


    MatrixXd mat(3, 2);
    mat.fill(1);

    cout << mat.replicate(1, 2).reshaped(3, 2 * mat.cols()) << endl;

    // cout << gen_supercell(mat, 2., 3) << endl;
    // cout << mat.shape() << endl;

    int sc_dim = 5;
    double r_cut = 5.;

    VectorXd positions(2);
    positions(0) = 1.1;
    positions(1) = 1.3;
    VectorXd sc_positions(sc_dim * positions.size());
    // auto positions = mat;
    double latt_param = 4.;

    for (int i = 0; i < sc_dim; ++i) {
        for (int j = 0; j < positions.size(); ++j) {
            sc_positions(i * positions.size() + j) = positions(j) + i * latt_param;
        }
    }
    cout << sc_positions << endl;


    double sc_latt_param = sc_dim * latt_param;
    // VectorXd distances(positions.size() * (sc_positions.size() - 1));
    vector<double> distances;
    for (int i = 0; i < positions.size(); ++i) {
        for (int j = 0; j < sc_positions.size(); ++j) {
            if (i != j) {
                auto dist = positions(i) - sc_positions(j);
                auto flip = round(dist / sc_latt_param) * sc_latt_param;
                dist -= flip; 
                if (abs(dist) < r_cut) {
                    distances.push_back(dist);
                }
            }
        }
    }
    
    cout << VectorXd::Map(distances.data(), distances.size()) << endl;


    auto energy_fn = [](const VectorXd& r) -> VectorXd {
        return morse_potential(r);
    };

    double pressure = 0.;
    double energy = potential_energy(positions, latt_param, energy_fn, pressure, r_cut, sc_dim);
    cout << "Potential energy: " << energy << endl;

    random_device rd;
    mt19937 gen(rd());
    uniform_real_distribution<> randfloat(0.0, 1.0);

    double K = 2.;
    VectorXd result = positions.unaryExpr([K](double v) { return fmod(v, K); });
    cout << result << endl;
//   using namespace ex12;

//   Vector vec(4, 0.0);
//   vec[0] = 0.0;
//   vec[1] = 1.0;
//   vec[2] = 2.0;
//   vec[3] = 3.0;

//   // record original state
//   [[maybe_unused]] auto size = vec.size();
//   [[maybe_unused]] auto data = vec.data();

//   // invoke copy constructor
//   Vector vec2(vec);

//   assert(data == vec.data());        // expect original data holder to be unchanged
//   assert(size == vec.size());        // expect original size to be unchanged
//   assert(vec2.size() == vec.size()); // expect new size to be indentical
//   assert(vec2.data() != vec.data()); // expect copied data to no alias with the old data
//   [[maybe_unused]] std::ptrdiff_t diff = vec2.data() - vec.data();
//   assert(diff >= static_cast<ptrdiff_t>(4) || diff <= static_cast<ptrdiff_t>(-4));

//   // alias with the old data
//   for (Vector::size_type i = 0; i < vec2.size(); ++i)
//     assert(vec2[i] == vec[i]); // expect identical values at identical indices

  return 0;
}
