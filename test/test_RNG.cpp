#include <iostream>
#include <cassert>  // For assert statements
#include <cmath>    // For std::abs and std::sqrt
#include "RNG.hpp"  // Assuming RNG class is in a separate header file

// Test function for random integer generation with mean check
void test_random_int() {
    RNG rng;
    const int sample_size = 10000;
    const int a = 1;
    const int b = 10;
    double sum = 0.0;

    for (int i = 0; i < sample_size; ++i) {
        int result = rng.random_int(a, b);
        assert(result >= a && result <= b);  // The result should always be between a and b
        sum += result;
    }

    double mean = sum / sample_size;
    [[maybe_unused]] double expected_mean = (a + b) / 2.0;

    // The mean should be close to the expected value for a uniform distribution
    assert(std::abs(mean - expected_mean) < 0.1);  // Allowing for small numerical error
    std::cout << "test_random_int passed! Mean: " << mean << std::endl;
}

// Test function for random float generation with mean check
void test_random_float() {
    RNG rng;
    const int sample_size = 10000;
    double sum = 0.0;

    for (int i = 0; i < sample_size; ++i) {
        float result = rng.random_float();
        assert(result >= 0.0f && result <= 1.0f);  // The result should always be between 0 and 1
        sum += result;
    }

    double mean = sum / sample_size;
    [[maybe_unused]] double expected_mean = 0.5;

    // The mean should be close to 0.5 for a uniform distribution between 0 and 1
    assert(std::abs(mean - expected_mean) < 0.05);  // Allowing for small numerical error
    std::cout << "test_random_float passed! Mean: " << mean << std::endl;
}

// Test function for random normal distribution
void test_random_normal() {
    RNG rng;
    const int sample_size = 10000;
    double sum = 0.0;
    double sum_sq = 0.0;

    // Collect samples and calculate mean and variance
    for (int i = 0; i < sample_size; ++i) {
        double value = rng.random_normal();
        sum += value;
        sum_sq += value * value;
    }

    double mean = sum / sample_size;
    double variance = (sum_sq / sample_size) - (mean * mean);

    // The mean should be close to 0, and the standard deviation should be close to 1
    assert(std::abs(mean) < 0.1);  // Allowing for small numerical error
    assert(std::abs(std::sqrt(variance) - 1.0) < 0.1);  // Standard deviation should be around 1

    std::cout << "test_random_normal passed! Mean: " << mean << ", Std Dev: " << std::sqrt(variance) << std::endl;
}

void test_random_normal_vector3d() {
    RNG rng;

    // Generate a random 3D vector
    Eigen::Vector3d normal_vector = rng.random_normal_vector3d();

    // Print the result
    std::cout << "Generated normal 3D vector: \n" << normal_vector << std::endl;

    // Check if the values fall within a reasonable range for a normal distribution
    // These are not strict checks but rather just ensuring no obvious outliers
    for (int i = 0; i < 3; ++i) {
        [[maybe_unused]] double value = normal_vector(i);
        assert(value >= -10.0 && value <= 10.0);  // Normally distributed values are usually within this range
    }

    std::cout << "Test passed: normal vector components within expected range." << std::endl;
}

int main() {
    // Run all the tests
    test_random_int();
    test_random_float();
    test_random_normal();
    test_random_normal_vector3d();

    return 0;
}
