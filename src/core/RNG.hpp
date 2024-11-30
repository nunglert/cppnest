#ifndef RNG_HPP
#define RNG_HPP

#include <iostream>
#include <random>
#include <Eigen/Dense>
#include <Eigen/Core>

using namespace std;
using namespace Eigen;

class RNG {
public:
    // Constructor to initialize the random number generator with a seed
    RNG(unsigned int seed = std::random_device{}()) : rng_engine(seed) {
        
    }

    // Copy constructor
    RNG(const RNG& other) : rng_engine(other.rng_engine) {
        // cout << "RNG copy constructor called" << endl;
    }

    RNG& operator=(const RNG& other) noexcept {
        if (this != &other) {
            // Move the vector of shared_ptr
            // cout << "RNG copy assignment called" << endl;
            rng_engine = other.rng_engine;
        }
        return *this;
    }

    RNG(RNG&& other) noexcept
        : rng_engine(std::move(other.rng_engine))
    {
        // cout << "RNG Move constructor called" << endl;
        // Transfer any additional state if needed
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

    float random_float_between(float a, float b) {
        std::uniform_real_distribution<float> dist(a, b);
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

    // Function to populate a MatrixXd with random values between 0 and 1
    Eigen::MatrixXd random_matrix(int rows, int cols) {
        Eigen::MatrixXd matrix(rows, cols);
        for (int i = 0; i < rows; ++i) {
            for (int j = 0; j < cols; ++j) {
                matrix(i, j) = random_float();
            }
        }
        return matrix;
    }

    template <typename T>
    void shuffle(T& grid) {
        std::shuffle(grid.begin(), grid.end(), rng_engine);
    }


    std::vector<int> get_walk_targets(
        int n_parallel, 
        int worst_index, 
        int n_walkers
    ) {
        std::vector<int> indices;

        for (int i = 0; i < n_walkers; i++) {
            if (i != worst_index) {
                indices.push_back(i);
            }
        }

        shuffle(indices);
        indices.resize(n_parallel);
        return indices;
    }

    // Function to select a random subset of indices from the full set without replacement
    std::vector<int> selectRandomSubsetIndices(int n_total, int subset_size) {
        std::vector<int> indices(n_total);
        for (int i = 0; i < n_total; ++i) {
            indices[i] = i;
        }

        shuffle(indices);
        indices.resize(subset_size);

        return indices;
    }

    template<typename T>
    void selectRandomSubset(
        const T& full_pool, 
        T& subset, 
        int subset_size, 
        std::vector<int>& selected_indices
    ) {
        // Get the random subset of indices
        selected_indices = selectRandomSubsetIndices(
            full_pool.size(), subset_size
        );

        // Use the indices to populate the subset
        subset.clear();
        for (int idx : selected_indices ) {
            subset.push_back(full_pool[idx]);
        }
    }

    int sampleIndex(const std::vector<double>& probabilities) {
        std::discrete_distribution<> distribution(probabilities.begin(), probabilities.end());
        return distribution(rng_engine);
    }

    RNG split() {
        // Create a deterministic new seed based on the current state
        unsigned int current_seed = rng_engine();
        // unsigned int new_seed_value = std::hash<unsigned int>{}(current_seed);

        // Return a new RNG initialized with the new deterministic seed
        return RNG(current_seed);
    }

private:
    std::mt19937 rng_engine;  // The Mersenne Twister RNG engine
};

#endif // RNG_HPP
