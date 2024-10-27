#include "Logger.hpp"
#include <iostream>
#include <fstream>

// Function to test Logger functionality
void testLogger() {
    // Test 1: Logging to stdout
    std::cout << "Test 1: Logging to stdout" << std::endl;
    Logger logger_stdout;
    logger_stdout << "This is a test log to stdout." << logger_stdout.newline();
    logger_stdout.flush();  // Should flush stdout

    // Test 2: Logging to a file
    std::cout << "Test 2: Logging to a file (check 'test_log.txt')" << std::endl;
    Logger logger_file("test_log.txt");
    logger_file << "This is a test log to a file." << logger_file.newline();
    logger_file.flush();  // Should flush to the file

    // Verify if the file was written
    std::ifstream log_check("test_log.txt");
    if (log_check.is_open()) {
        std::cout << "File 'test_log.txt' opened successfully for verification." << std::endl;
        std::string line;
        while (std::getline(log_check, line)) {
            std::cout << "Log entry: " << line << std::endl;
        }
        log_check.close();
    } else {
        std::cerr << "Failed to open 'test_log.txt' for verification." << std::endl;
    }
}

int main() {
    // Run the test function
    testLogger();
    return 0;
}
