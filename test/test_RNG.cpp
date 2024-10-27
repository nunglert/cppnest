#include <iostream>
#include <cassert>  // For assert statements
#include <cmath>    // For std::abs and std::sqrt
#include "RNG.hpp"  // Assuming RNG class is in a separate header file

using namespace std;

// Test function for random integer generation with mean check
void test_random_int() {
    RNG rng(0);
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
    RNG rng(0);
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
    RNG rng(0);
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
    RNG rng(0);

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

// Test function to verify the split functionality of the RNG
void test_rng_split() {
    // Initialize the main RNG with a fixed seed
    {
        int seed = 12345;
        RNG main_rng(seed);

        // Generate some initial random numbers from the main RNG
        std::cout << "Main RNG initial numbers:" << std::endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << main_rng.random_int(0, 100) << " ";
        }
        std::cout << std::endl;

        // Split off a new RNG from the main one
        RNG split_rng1 = main_rng.split();
        RNG split_rng2 = main_rng.split();

        // Generate random numbers from split RNGs
        std::cout << "Split RNG 1 numbers:" << std::endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << split_rng1.random_int(0, 100) << " ";
        }
        std::cout << std::endl;

        std::cout << "Split RNG 2 numbers:" << std::endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << split_rng2.random_int(0, 100) << " ";
        }
        std::cout << std::endl;

        // Reset the main RNG to the same seed and repeat the split
        RNG main_rng_repeat(seed);
        RNG split_rng1_repeat = main_rng_repeat.split();
        RNG split_rng2_repeat = main_rng_repeat.split();

        // Verify that the results are deterministic
        std::cout << "Repeat Split RNG 1 numbers (should match):" << std::endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << split_rng1_repeat.random_int(0, 100) << " ";
        }
        std::cout << std::endl;

        std::cout << "Repeat Split RNG 2 numbers (should match):" << std::endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << split_rng2_repeat.random_int(0, 100) << " ";
        }
        std::cout << std::endl;
    }

    {
        std::mt19937 rd(112);
        std::uniform_real_distribution<float> dist(0, 1);
        cout << dist(rd) << endl;
    }
    {
        std::mt19937 rd(112);
        std::uniform_real_distribution<float> dist(0, 1);
        cout << dist(rd) << endl;
    }
    {
        int seed = 1;
        RNG rng1(seed);
        cout << rng1.random_float() << endl;
        RNG rng1s = rng1.split();
        RNG rng1ss = rng1.split();
        cout << rng1.random_int(0, 100) << endl;
        cout << rng1s.random_float() << endl;
        cout << rng1s.random_int(0, 100) << endl;
        cout << rng1ss.random_float() << endl;
        cout << rng1ss.random_int(0, 100) << endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << rng1ss.random_int(0, 100) << " ";
        }
        RNG rng2(seed);
        cout << rng2.random_float() << endl;
        RNG rng2s = rng2.split();
        RNG rng2ss = rng2.split();
        cout << rng2.random_int(0, 100) << endl;
        cout << rng2s.random_float() << endl;
        cout << rng2s.random_int(0, 100) << endl;
        cout << rng2ss.random_float() << endl;
        cout << rng2ss.random_int(0, 100) << endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << rng2ss.random_int(0, 100) << " ";
        }
    }
}

int main() {
    
    test_random_int();

    test_random_float();

    test_random_normal();

    test_random_normal_vector3d();

    test_rng_split();

    return 0;
}
