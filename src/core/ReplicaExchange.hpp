#ifndef REPLICAEXCHANGE_HPP
#define REPLICAEXCHANGE_HPP

#include <vector>
#include <utility>
#include <memory>
#include <random>
#include "StructureUtils.hpp"
#include "WalkerConfig.hpp"
#include "RNG.hpp"
#include "Logger.hpp"


void resetZeros(std::vector<std::vector<int>>& vec) {
    for (auto& row : vec) {
        std::fill(row.begin(), row.end(), 0);
    }
}

std::string center(const std::string& text, int width) {
    int padding = width - text.size();
    if (padding <= 0) return text; // No padding needed if the text is too wide
    int pad_left = padding / 2;
    int pad_right = padding - pad_left;
    return std::string(pad_left, ' ') + text + std::string(pad_right, ' ');
}

void printSinglePhase(
    const std::vector<std::vector<int>>& phase_data, 
    int num_replicas, 
    int width, 
    int labelwidth,
    std::shared_ptr<Logger> out
) {
    // Initialize a vector of strings to store walker swaps, aligned with replica indices
    std::vector<std::string> swap_strings(num_replicas * 2, "");

    // Iterate over each swap attempt in the phase data
    for (const auto& attempt : phase_data) {
        int idx1 = attempt[0];
        int idx2 = attempt[1];
        int walker_idx1 = attempt[2];
        int walker_idx2 = attempt[3];
        int accepted = attempt[4];
        swap_strings[idx1 * 2] = center(std::to_string(walker_idx1), width);
        swap_strings[idx2 * 2] = center(std::to_string(walker_idx2), width);

        std::string swap_info = accepted ? "<--->" : "<-|->";;
        swap_strings[idx1 * 2 + 1] = center(swap_info, width);
    }

    // Print phase label
    *out << std::setw(labelwidth) << "phase1";

    // Print the swap strings, aligned with the replica indices
    for (const auto& swap : swap_strings) {
        *out << std::setw(width) << (swap.empty() ? " " : swap);
    }
    *out << newline;
}

class ReplicaExchange {

public:
    std::shared_ptr<Logger> out;
    int num_replicas_;
    int n_subset_;
    int num_cycles_;
    std::shared_ptr<RNG> rng_;
    std::vector<double> pressures_;
    std::pair<std::vector<std::pair<int, int>>, std::vector<std::pair<int, int>>> swap_phases_;
    std::vector<std::vector<int>> swap_attempts_;      // Track number of swap attempts
    std::vector<std::vector<int>> swap_acceptances_;   // Track number of successful swaps
    std::vector<std::vector<int>> phase_stats_;
    std::vector<std::vector<std::vector<int>>> swap_attempt_stats_;   // Track number of successful swaps

    ReplicaExchange(
        std::shared_ptr<Logger> out,
        int num_replicas,
        int n_subset, 
        int num_cycles, 
        std::shared_ptr<RNG> rng, 
        const std::vector<double>& pressures
    )
        : out(out),
          num_replicas_(num_replicas),
          n_subset_(n_subset),
          num_cycles_(num_cycles),
          rng_(rng),
          pressures_(pressures),
          swap_phases_(getSwapPhaseReplicaIndices(num_replicas)),
          swap_attempts_(num_replicas, std::vector<int>(num_replicas, 0)),
          swap_acceptances_(num_replicas, std::vector<int>(num_replicas, 0))
    {}

    void doPressureSwapStep(std::vector<std::vector<WalkerConfig>>& replicas, const std::vector<double>& Emax) {
        resetCounters();  // Reset counters at the beginning of each step
        swap_attempt_stats_.clear();
        for (int cycle = 0; cycle < num_cycles_; ++cycle) {
            performSwapPhase(replicas, swap_phases_.first, Emax);
            performSwapPhase(replicas, swap_phases_.second, Emax);
        }
    }

    // Getters for attempts and acceptances
    int getSwapAttempts(int replica1, int replica2) const { return swap_attempts_[replica1][replica2]; }

    int getSwapAcceptances(int replica1, int replica2) const { return swap_acceptances_[replica1][replica2]; }

    // Resets counters for attempts and acceptances to zero
    void resetCounters() {
        resetZeros(swap_attempts_);
        resetZeros(swap_acceptances_);
    }

    static std::pair<std::vector<std::pair<int, int>>, std::vector<std::pair<int, int>>> getSwapPhaseReplicaIndices(int num_replicas) {
        std::vector<std::pair<int, int>> phase1, phase2;
        for (int i = 0; i < num_replicas - 1; i += 2) phase1.emplace_back(i, i + 1);
        for (int i = 1; i < num_replicas - 1; i += 2) phase2.emplace_back(i, i + 1);
        return {phase1, phase2};
    }

    void performSwapPhase(std::vector<std::vector<WalkerConfig>>& replicas, const std::vector<std::pair<int, int>>& phase_swaps, const std::vector<double>& Emax) {
        phase_stats_.clear();
        for (const auto& swap : phase_swaps) {
            int idx1 = swap.first;
            int idx2 = swap.second;

            int walker_idx1 = rng_->random_int(0, n_subset_ - 1);
            int walker_idx2 = rng_->random_int(0, n_subset_ - 1);

            // Record an attempt between idx1 and idx2
            swap_attempts_[idx1][idx2] += 1;

            auto [accepted, swapped1, swapped2] = performPressureSwap(
                replicas[idx1][walker_idx1], replicas[idx2][walker_idx2],
                pressures_[idx1], pressures_[idx2], Emax[idx1], Emax[idx2]
            );

            if (accepted) {
                replicas[idx1][walker_idx1] = swapped1;
                replicas[idx2][walker_idx2] = swapped2;
                
                // Record an acceptance if the swap was successful
                swap_acceptances_[idx1][idx2] += 1;
            }

            // std::vector<int> pair_stats_{idx1, idx2, walker_idx1, walker_idx2, accepted};
            phase_stats_.push_back({idx1, idx2, walker_idx1, walker_idx2, accepted});
        }
        swap_attempt_stats_.push_back(phase_stats_);
    }

    std::tuple<bool, WalkerConfig, WalkerConfig> performPressureSwap(
        const WalkerConfig& walker1,
        const WalkerConfig& walker2,
        double pressure1,
        double pressure2,
        double Emax1,
        double Emax2
    ) {
        double pv1 = pressure1 * walker1.volume;
        double pv2 = pressure2 * walker2.volume;
        double epot1 = walker1.energy - pv1;
        double epot2 = walker2.energy - pv2;

        double new_pv1 = pressure1 * walker2.volume;
        double new_pv2 = pressure2 * walker1.volume;
        double new_energy1 = epot2 + new_pv1;
        double new_energy2 = epot1 + new_pv2;

        bool accepted = new_energy1 < Emax1 && new_energy2 < Emax2;

        WalkerConfig swapped1 = walker2;
        WalkerConfig swapped2 = walker1;
        swapped1.energy = new_energy1;
        swapped2.energy = new_energy2;

        return {
            accepted, 
            accepted ? swapped1 : walker1, 
            accepted ? swapped2 : walker2
        };
    }

    void printAcceptanceRates(bool pretty = false) const {
        if (pretty) {
            printAcceptanceRates_pretty();
        } else {
            printAcceptanceRates_compact();
        }
    }

    // this is how I currently also print the acc rates in JAXNEST
    void printAcceptanceRates_compact() const {
        *out << "Replica Exchange Acceptance Rates (in %):\n";
        for (std::size_t i = 0; i < swap_attempts_.size(); ++i) {
            int attempts = 0;
            int accepts = 0;
            for (std::size_t j = 0; j < swap_attempts_.size(); ++j) {
                attempts += swap_attempts_[i][j];
                accepts += swap_acceptances_[i][j];
            }
            double rate = (attempts > 0) ? (static_cast<double>(accepts) / attempts) * 100.0 : 0.0;
            *out << std::setw(8) << std::fixed << std::setprecision(2) << rate;
        }
        *out << newline;
    }
    
    // This plots the replica exchange transition matrix
    void printAcceptanceRates_pretty() const {
        *out << "Replica Exchange Acceptance Rates (in %):\n";
        *out << "   "; // initial spacing for column headers
        for (std::size_t j = 0; j < swap_attempts_.size(); ++j) {
            *out << std::setw(8) << j;
        }
        *out << "\n";

        for (std::size_t i = 0; i < swap_attempts_.size(); ++i) {
            *out << std::setw(2) << i << ": "; // row header for replica
            for (std::size_t j = 0; j < swap_attempts_[i].size(); ++j) {
                if (i == j || swap_attempts_[i][j] == 0) {
                    // Skip self-comparisons and empty swap slots
                    *out << std::setw(8) << "-";
                } else {
                    int attempts = swap_attempts_[i][j];
                    int accepts = swap_acceptances_[i][j];
                    double rate = (attempts > 0) ? (static_cast<double>(accepts) / attempts) * 100.0 : 0.0;
                    *out << std::setw(8) << std::fixed << std::setprecision(2) << rate;
                }
            }
            *out << "\n";
        }
        *out << newline;
    }

    void printSwapAttemptStats() {
        int labelwidth = 15;
        int width = 8; // Base width for formatting

        // Print the header line with replica indices
        *out << std::left << std::setw(labelwidth) << "replica_idx";
        for (int replica_idx = 0; replica_idx < num_replicas_; ++replica_idx) {
            *out << std::setw(2 * width) 
                      << center(std::to_string(replica_idx), width);
        }
        *out << newline;

        // Print each phase
        for (const auto& phase_data : swap_attempt_stats_) {
            printSinglePhase(phase_data, num_replicas_, width, labelwidth, out);
        }
    }
};

#endif // REPLICAEXCHANGE_HPP
