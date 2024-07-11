/// \file
/// \brief Test ex12::Vector::~Vector()

#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include <functional>
#include "NestedSampling.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include "matplotlibcpp.h"

namespace plt = matplotlibcpp;

int main() {

  // VectorXd energy_fn = [](const VectorXd& r) -> VectorXd {
  //     return morse_potential(r);
  // };
  // double d = 1.0;
  // double r_e = 1.0;
  // double a = 1.0;

  // auto energy_fn = std::bind(morse_potential, std::placeholders::_1, d, r_e, a);

  // function<VectorXd(const VectorXd&)> energy_fn = morse_potential;
  // NestedSampling ns(&energy_fn, 1000, 100);
  NestedSampling ns(
    10000,
    100,
    100,
    5,
    50,
    100,
    20,
    0.1,
    10,
    10,
    1,
    1,
    0.3,
    50,
    1.e-6
  );
  ns.compute_pes();
  ns.initialize_walkers();
  ns.ns_iteration();
  ns.run();

  // auto [energies, dists, latt_params] = ns.get_samples(); 

  // vector<double> vec{0.,1.,2.};
  // plt::plot(vec, vec);
  // plt::xlabel("x");
  // plt::ylabel("sin(x)");
  // plt::title("Sine Wave");
  // plt::show();


  // random_device rd;
  // mt19937 gen(rd());
  // uniform_real_distribution<> randfloat(0.0, 1.0);
  // uniform_int_distribution<> randint(0, 50); 

  // vector<int> walk_inds(10);
  // generate(
  //     walk_inds.begin(), 
  //     walk_inds.end(), 
  //     [&]() { return randint(gen); }
  // );

  // for (auto el : walk_inds) {
  //   cout << el << endl; 
  // }


  // Test t(1,2,3);
  // Test t;
  // t.print();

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
