#include <cassert>  // assert
#include <iostream> // std::cout|endl
#include <random> // std::cout|endl
#include <vector>
#include "NestedSampling.hpp"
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

int main() {

    // check if cmake DEBUG... 
    assert(false);
    
    return 0;
}