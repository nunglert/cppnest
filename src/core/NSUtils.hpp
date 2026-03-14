#ifndef NS_UTILS_HPP
#define NS_UTILS_HPP

#include <chrono>
#include <ctime>
#include <iomanip>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include "WalkerConfig.hpp"

inline std::string getCurrentTimestamp() {
    auto now = std::chrono::system_clock::now();
    std::time_t current_time = std::chrono::system_clock::to_time_t(now);
    std::tm* local_time = std::localtime(&current_time);

    std::ostringstream oss;
    oss << std::put_time(local_time, "%Y-%m-%d %H:%M:%S");
    return oss.str();
}

template<typename T>
std::string format_arg(const std::string& name, const T& val) {
    std::ostringstream oss;
    oss << std::left << std::setw(30) << name
        << std::left << std::setw(30) << val;
    return oss.str();
}

inline std::vector<double> extractWalkerEnergies(const std::vector<WalkerConfig>& walkers) {
    std::vector<double> walker_energies(walkers.size());
    std::transform(walkers.begin(), walkers.end(), walker_energies.begin(),
                   [](const WalkerConfig& walker) { return walker.energy; });
    return walker_energies;
}

#endif // NS_UTILS_HPP
