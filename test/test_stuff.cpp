#include <iostream>
#include <vector>
#include <random>
#include <omp.h>
#include <chrono>

// Simple data structure that represents the object being modified
struct DataObject {
    double value;  // A simple value that will be modified

    DataObject() : value(0.0) {}
};

// Simulates a computation task, modifying a DataObject
class Handler {
public:
    Handler(int id) : id_(id) {}

    // Simulates some work that modifies a DataObject
    void perform_task(int num_iterations, DataObject& data) {
        std::mt19937 rng(id_);  // Initialize random generator with a unique seed
        std::uniform_real_distribution<> dist(0.0, 1.0);

        double result = 0.0;
        for (int i = 0; i < num_iterations; ++i) {
            result += dist(rng);  // Simulate some random work
        }

        // Modify the DataObject instance
        data.value += result;

        std::cout << "Handler " << id_ << " completed task with result: " << result << "\n";
    }

private:
    int id_;  // Unique identifier for this handler
};

int main() {
    int n_parallel = 4;           // Number of parallel handlers
    int num_iterations = 1000000; // Number of iterations for each handler's task

    // Create a vector of handlers
    std::vector<Handler> handlers;
    for (int i = 0; i < n_parallel; ++i) {
        handlers.emplace_back(i);
    }

    // Create a vector of DataObject instances, one for each handler
    std::vector<DataObject> data_objects(n_parallel);

    // Measure parallel execution time
    auto start_parallel = std::chrono::high_resolution_clock::now();

    // Parallelize the loop using OpenMP
    #pragma omp parallel for num_threads(n_parallel)
    for (int i = 0; i < n_parallel; ++i) {
        handlers[i].perform_task(num_iterations, data_objects[i]);  // Each handler modifies its own DataObject
    }

    auto end_parallel = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> parallel_duration = end_parallel - start_parallel;
    std::cout << "Parallel execution took " << parallel_duration.count() << " seconds.\n";

    // Output results for each DataObject after parallel execution
    for (int i = 0; i < n_parallel; ++i) {
        std::cout << "DataObject " << i << " value after parallel execution: " << data_objects[i].value << "\n";
    }

    // Reset the DataObjects for serial execution
    for (auto& data : data_objects) {
        data.value = 0.0;
    }

    // Measure serial execution time for comparison
    auto start_serial = std::chrono::high_resolution_clock::now();

    for (int i = 0; i < n_parallel; ++i) {
        handlers[i].perform_task(num_iterations, data_objects[i]);  // Each handler modifies its own DataObject serially
    }

    auto end_serial = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> serial_duration = end_serial - start_serial;
    std::cout << "Serial execution took " << serial_duration.count() << " seconds.\n";

    // Output results for each DataObject after serial execution
    for (int i = 0; i < n_parallel; ++i) {
        std::cout << "DataObject " << i << " value after serial execution: " << data_objects[i].value << "\n";
    }

    return 0;
}
