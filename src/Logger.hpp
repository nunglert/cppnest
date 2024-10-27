#ifndef Logger_HPP
#define Logger_HPP

#include <iostream>
#include <fstream>
#include <memory>
#include <string>

class Logger {
public:
    // Constructor: Determine if logging to stdout or file based on the file name
    Logger(const std::string& file_name = "")
        : log_stream_(nullptr) {
        if (file_name.empty()) {
            // If the file name is empty, use stdout
            log_stream_ = &std::cout;
        } else {
            // Open the file in append mode
            log_file_ = std::make_unique<std::ofstream>(file_name, std::ios::out);
            if (!log_file_->is_open()) {
                throw std::runtime_error("Failed to open log file: " + file_name);
            }
            log_stream_ = log_file_.get();
        }
    }

    // Log a message
    template <typename T>
    Logger& operator<<(const T& message) {
        *log_stream_ << message;
        return *this;
    }

    // Method to add a newline after a log message
    Logger& newline() {
        *log_stream_ << std::endl;
        return *this;
    }

    // Flush the current stream
    void flush() {
        log_stream_->flush();
    }

private:
    std::ostream* log_stream_;                     // Pointer to the active output stream
    std::unique_ptr<std::ofstream> log_file_;      // File stream for file output (if needed)
};

#endif // Logger_HPP
