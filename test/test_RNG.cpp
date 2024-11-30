#include <iostream>
#include <cassert>  // For assert statements
#include <cmath>    // For std::abs and std::sqrt
#include "RNG.hpp"  // Assuming RNG class is in a separate header file

using namespace std;

void test_rng_special_members() {
    // Initialize the first RNG instance with a specific seed
    RNG rng1(12345);

    // Generate a sequence of random numbers for comparison
    std::vector<int> expected_ints;
    std::vector<float> expected_floats;
    for (int i = 0; i < 5; ++i) {
        expected_ints.push_back(rng1.random_int(0, 100));
        expected_floats.push_back(rng1.random_float());
    }

    // Test Copy Constructor
    {
        RNG rng1(12345);
        RNG rng_copy(rng1);
        for (int i = 0; i < 5; ++i) {
            assert(rng_copy.random_int(0, 100) == expected_ints[i]);
            assert(rng_copy.random_float() == expected_floats[i]);
        }
    }

    // Test Copy Assignment Operator
    {
        RNG rng1(12345);
        RNG rng_assigned;
        rng_assigned = rng1;
        for (int i = 0; i < 5; ++i) {
            assert(rng_assigned.random_int(0, 100) == expected_ints[i]);
            assert(rng_assigned.random_float() == expected_floats[i]);
        }
    }

    // Test Move Constructor
    {
        RNG rng1(12345);
        RNG rng_moved(std::move(rng1));
        for (int i = 0; i < 5; ++i) {
            assert(rng_moved.random_int(0, 100) == expected_ints[i]);
            assert(rng_moved.random_float() == expected_floats[i]);
        }
    }

    {
        // Test Move Assignment Operator
        RNG rng1(12345);
        RNG rng_moved_assigned;
        rng_moved_assigned = std::move(rng1);
        for (int i = 0; i < 5; ++i) {
            assert(rng_moved_assigned.random_int(0, 100) == expected_ints[i]);
            assert(rng_moved_assigned.random_float() == expected_floats[i]);
        }
    }

    cout << "Special member functions tested successfully!" << endl;
}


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

void test_random_matrix() {
    RNG rng(0);
    Eigen::MatrixXd uniform_mat = rng.random_matrix(9, 3);

    std::cout << "Test passed: Created random matrix" << std::endl;
}


// Test function for sampleIndex
void test_sampleIndex() {
    RNG rng;  // Create an RNG object

    // Define probabilities for each index
    std::vector<double> probabilities = {0.1, 0.3, 0.2, 0.4};

    // Number of samples to draw
    const int num_samples = 100000;  

    // Initialize a counter for each index
    std::vector<int> counts(probabilities.size(), 0);

    // Sample many times and record which index is chosen
    for (int i = 0; i < num_samples; ++i) {
        int index = rng.sampleIndex(probabilities);
        assert(index >= 0 && index < static_cast<int>(probabilities.size()));  // Ensure index is valid
        counts[index]++;
    }

    // Calculate the observed frequencies
    std::vector<double> observed_frequencies(probabilities.size());
    for (size_t i = 0; i < counts.size(); ++i) {
        observed_frequencies[i] = static_cast<double>(counts[i]) / num_samples;
    }

    // Check if the observed frequencies are reasonably close to the given probabilities
    std::cout << "Expected probabilities: ";
    for (double prob : probabilities) {
        std::cout << prob << " ";
    }
    std::cout << "\nObserved frequencies: ";
    for (double freq : observed_frequencies) {
        std::cout << freq << " ";
    }
    std::cout << std::endl;

    // Allow for a small error margin (e.g., 1% deviation)
    [[maybe_unused]] const double error_margin = 0.01;
    for (size_t i = 0; i < probabilities.size(); ++i) {
        assert(std::abs(observed_frequencies[i] - probabilities[i]) < error_margin);
    }

    std::cout << "Test passed: The observed frequencies are close to the expected probabilities." << std::endl;
}

// Test function to verify the split functionality of the RNG
void test_rng_split() {
    // Initialize the main RNG with a fixed seed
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
        cout << "rng1.random_int: " << rng1.random_int(0, 100) << endl;
        cout << "rng1s.random_float: " << rng1s.random_float() << endl;
        cout << "rng1s.random_int: " << rng1s.random_int(0, 100) << endl;
        cout << "rng1ss.random_float: " << rng1ss.random_float() << endl;
        cout << "rng1ss.random_int: " << rng1ss.random_int(0, 100) << endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << rng1ss.random_int(0, 100) << " ";
        }
        cout << endl;

        RNG rng2(seed);
        cout << rng2.random_float() << endl;
        RNG rng2s = rng2.split();
        RNG rng2ss = rng2.split();
        cout << "rng2.random_int: " << rng2.random_int(0, 100) << endl;
        cout << "rng2s.random_float: " << rng2s.random_float() << endl;
        cout << "rng2s.random_int: " << rng2s.random_int(0, 100) << endl;
        cout << "rng2ss.random_float: " << rng2ss.random_float() << endl;
        cout << "rng2ss.random_int: " << rng2ss.random_int(0, 100) << endl;
        for (int i = 0; i < 5; ++i) {
            std::cout << rng2ss.random_int(0, 100) << " ";
        }
        cout << endl;
    }
}

int main() {

    test_rng_special_members();
    
    test_random_int();

    test_random_float();

    test_random_normal();

    test_random_normal_vector3d();
    
    test_random_matrix();

    test_sampleIndex();

    test_rng_split();

    return 0;
}
