#include <iostream>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <chrono>

// Function that generates a large vector of random numbers
std::vector<double> generate_random_numbers(size_t count) {
    std::vector<double> numbers(count);
    for (size_t i = 0; i < count; ++i) {
        numbers[i] = static_cast<double>(rand()) / RAND_MAX;
    }
    return numbers;
}

// Function that performs a computationally intensive task
double compute_heavy_task(const std::vector<double>& numbers) {
    double result = 0.0;
    for (size_t i = 0; i < numbers.size(); ++i) {
        for (size_t j = 0; j < numbers.size(); ++j) {
            // Some expensive computation
            result += std::sin(numbers[i]) * std::cos(numbers[j]);
        }
    }
    return result;
}

// Function to sort a vector
void sort_numbers(std::vector<double>& numbers) {
    std::sort(numbers.begin(), numbers.end());
}

// Function that calculates the mean of the numbers
double calculate_mean(const std::vector<double>& numbers) {
    double sum = std::accumulate(numbers.begin(), numbers.end(), 0.0);
    return sum / numbers.size();
}

int main() {
    // Timing the code execution
    auto start = std::chrono::high_resolution_clock::now();

    // Generate random numbers
    size_t num_elements = 1000;
    std::vector<double> numbers = generate_random_numbers(num_elements);

    // Perform some heavy computations
    double heavy_result = compute_heavy_task(numbers);

    // Sort the numbers
    sort_numbers(numbers);

    // Calculate the mean of the numbers
    double mean = calculate_mean(numbers);

    // Output the results
    std::cout << "Heavy computation result: " << heavy_result << std::endl;
    std::cout << "Mean of numbers: " << mean << std::endl;

    // Timing the end of code execution
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> duration = end - start;
    std::cout << "Execution Time: " << duration.count() << " seconds" << std::endl;

    return 0;
}
