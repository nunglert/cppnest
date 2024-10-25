#ifndef RNG_HPP
#define RNG_HPP

#include <iostream>
#include <random>
#include <Eigen/Dense>
#include <Eigen/Core>

using namespace Eigen;


class RNG {
public:
    // Constructor to initialize the random number generator with a seed
    RNG(unsigned int seed = std::random_device{}()) : rng_engine(seed) {
        // Seed the RNG engine using std::random_device
        // std::random_device rd;
        // rng_engine = std::mt19937(rd());
    }

    // Function to generate a random integer between a and b (inclusive)
    int random_int(int a, int b) {
        std::uniform_int_distribution<int> dist(a, b);
        return dist(rng_engine);
    }

    // Function to generate a random float between 0 and 1 (inclusive)
    float random_float() {
        std::uniform_real_distribution<float> dist(0.0f, 1.0f);
        return dist(rng_engine);
    }

    // Function to generate a random number from a normal distribution with mean 0 and standard deviation 1
    double random_normal() {
        std::normal_distribution<double> dist(0.0, 1.0);  // Mean = 0, Std Dev = 1
        return dist(rng_engine);
    }

    // Generate a 3D Eigen vector with values drawn from a normal distribution (mean=0, std=1)
    Vector3d random_normal_vector3d() {
        return Vector3d(random_normal(), random_normal(), random_normal());
    }

    template <typename T>
    void shuffle(T& grid) {
        std::shuffle(grid.begin(), grid.end(), rng_engine);
    }

private:
    std::mt19937 rng_engine;  // The Mersenne Twister RNG engine
};

#endif // RNG_HPP
