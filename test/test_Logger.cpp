#include <cassert>
#include <iostream>
#include <fstream>
#include <string>
#include "Logger.hpp"  // Adjust this to the actual path of your Logger class

// Function to check the contents of a log file
void check_log_contents(const std::string& file_path, const std::string& expected_content) {
    std::ifstream log_file(file_path);
    assert(log_file.is_open() && "Failed to open log file");

    std::string line;
    [[maybe_unused]] bool found = false;
    while (std::getline(log_file, line)) {
        if (line == expected_content) {
            found = true;
            break;
        }
    }

    assert(found && "Expected content not found in log file");
    log_file.close();
}

// Test function for the Logger's move constructor
void test_move_constructor() {
    const std::string test_file = "test_log_move_constructor.txt";
    std::remove(test_file.c_str());  // Ensure clean start

    Logger original_logger(test_file);
    original_logger << "Original Logger message" << newline;
    original_logger.flush();

    // Move the original logger to a new instance
    Logger moved_logger(std::move(original_logger));

    // Attempt to log with the moved logger
    moved_logger << "Message after move" << newline;
    moved_logger.flush();

    // Verify that the moved logger wrote the correct messages
    check_log_contents(test_file, "Original Logger message");
    check_log_contents(test_file, "Message after move");

    // Clean up
    std::remove(test_file.c_str());
    std::cout << "test_move_constructor passed.\n";
}

// Test function for the Logger's move assignment operator
void test_move_assignment_operator() {
    const std::string test_file = "test_log_move_assignment.txt";
    std::remove(test_file.c_str());  // Ensure clean start

    // Create a Logger instance and log a message
    Logger logger1(test_file);
    logger1 << "Logger1 initial message" << newline;
    logger1.flush();

    // Create a second Logger and move-assign logger1 to logger2
    Logger logger2;
    logger2 = std::move(logger1);

    // Attempt to log with the moved logger2
    logger2 << "Logger2 after move" << newline;
    logger2.flush();

    // Verify that logger2 wrote the expected messages to the file
    check_log_contents(test_file, "Logger1 initial message");
    check_log_contents(test_file, "Logger2 after move");

    // Clean up
    std::remove(test_file.c_str());
    std::cout << "test_move_assignment_operator passed.\n";
}

void test_Logger() {
    const std::string test_file = "test_Logger.txt";
    std::remove(test_file.c_str());  // Ensure clean start

    // Create a Logger instance and log a message
    Logger logger1(test_file);
    logger1 << "Logger1 printing to file" << newline;

    // Create a Logger instance and log a message
    Logger logger2("");
    logger2 << "Logger2 printing to stdout" << newline;

}

int main() {
    // Run tests
    test_move_constructor();
    
    test_move_assignment_operator();

    test_Logger();

    std::cout << "All tests passed successfully.\n";
    return 0;
}
