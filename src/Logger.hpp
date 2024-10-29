#ifndef LOGGER_HPP
#define LOGGER_HPP

#include <iostream>
#include <fstream>
#include <memory>
#include <string>
#include <type_traits>

// Forward declaration for newline function
std::ostream& newline(std::ostream& os);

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
    
    Logger(const Logger&) = delete;
    Logger& operator=(const Logger&) = delete;

    Logger(Logger&& other) noexcept
        : log_file_(std::move(other.log_file_)) {
        // Set log_stream_ based on whether log_file_ was moved
        log_stream_ = log_file_ ? log_file_.get() : &std::cout;
        other.log_stream_ = nullptr;
    }

    // Move assignment operator
    Logger& operator=(Logger&& other) noexcept {
        if (this != &other) {
            log_file_ = std::move(other.log_file_);
            
            // Set log_stream_ based on whether log_file_ was moved
            log_stream_ = log_file_ ? log_file_.get() : &std::cout;
            other.log_stream_ = nullptr;
        }
        return *this;
    }

    // Log a message (only types that are streamable to std::ostream)
    template <typename T>
    typename std::enable_if_t<
        std::is_convertible_v<decltype(std::declval<std::ostream&>() << std::declval<T>()), std::ostream&>, 
        Logger&
    >
    operator<<(const T& message) {
        *log_stream_ << message;
        return *this;
    }

    // Overload for manipulators like std::endl or newline
    Logger& operator<<(std::ostream& (*manip)(std::ostream&)) {
        *log_stream_ << manip;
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

// Define a newline function to be used as a manipulator
std::ostream& newline(std::ostream& os) {
    os << '\n';
    return os;
}

#endif // LOGGER_HPP
