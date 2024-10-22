#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include "NestedSampling.hpp"
#include "MCMC.hpp"
#include <Eigen/Dense>
#include <Eigen/Core>
#include <functional>


class MyClass {
public:
    // Constructor accepting std::function
    MyClass(std::function<double()> func) : func(func) {}

    void callFunction() {
        auto res = func();
        std::cout << res << std::endl;
    }

private:
    std::function<double()> func;
};

double energy_fn() {
    std::cout << "called!" << std::endl;
    return 1.;
}

int main() {
    // MyClass obj([]{ std::cout << "Lambda called!" << std::endl; });
    MyClass obj(energy_fn);
    obj.callFunction();  // Output: Lambda called!

    
    return 0;
}