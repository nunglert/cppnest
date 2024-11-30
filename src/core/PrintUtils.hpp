#ifndef PrintUtils_HPP
#define PrintUtils_HPP

#include <iostream>
#include <vector>
#include <iomanip>
#include <memory>
#include "Logger.hpp"



void printVectorsInColumns(
    std::shared_ptr<Logger> out,
    const std::vector<std::vector<std::vector<double>>>& vectors, 
    int column_width = 15
) {
    // Determine the maximum size among all the input vectors
    size_t max_size = 0;
    for (const auto& vec : vectors) {
        if (vec.size() > max_size) {
            max_size = vec.size();
        }
    }

    // Iterate through each index up to max_size
    for (size_t i = 0; i < max_size; ++i) {
        // Iterate over each vector and print the elements
        for (const auto& vec : vectors) {
            if (i < vec.size()) {
                *out << std::setw(column_width) << vec[i][0]
                          << std::setw(column_width) << vec[i][1];
            } else {
                *out << std::setw(column_width) << " "  // Empty space if out of bounds
                          << std::setw(column_width) << " ";
            }
        }
        // Newline after each row
        *out << std::endl;
    }
}


// all_full_adjust_stat shape: (n_parallel, n_moves, M_i, 2)
//      M_i is the number of adjustment steps that were performed. This can vary, so 
//      all_full_adjust_stat is not a nice array, take care!
void printAllAdjustStat(
    std::shared_ptr<Logger> out,
    const std::vector<std::vector<std::vector<std::vector<double>>>>& all_full_adjust_stat,
    std::vector<std::string> step_names,
    int column_width
) {

    *out << std::fixed << std::setprecision(4);

    // Number of parallel vectors
    size_t n_parallel = all_full_adjust_stat.size();

    // *out << std::setw(column_width) << " ";
    for (size_t i = 0; i < n_parallel; ++i) {
        *out << std::setw(column_width) << "" 
             << std::right << std::setw(column_width) << "Handler" + std::to_string(i);
    }
    *out << newline;

    // Number of moves (assumed to be the same for each parallel)
    size_t n_moves = all_full_adjust_stat[0].size();

    // Iterate over each move
    for (size_t move = 0; move < n_moves; ++move) {
        *out << step_names[move] << newline;
        for (size_t i = 0; i < n_parallel; ++i) {
            *out << std::setw(column_width) << "acc" 
                 << std::setw(column_width) << "step"; 
        }
        *out << newline;


        // Find the maximum length M_i for this move across all parallels
        size_t max_rows = 0;
        for (const auto& parallel : all_full_adjust_stat) {
            max_rows = std::max(max_rows, parallel[move].size());
        }

        // Print each row for this move
        for (size_t row = 0; row < max_rows; ++row) {
            for (size_t parallel = 0; parallel < n_parallel; ++parallel) {
                if (
                    move < all_full_adjust_stat[parallel].size() &&
                    row < all_full_adjust_stat[parallel][move].size() &&
                    !all_full_adjust_stat[parallel][move][row].empty()
                ) {
                    *out << std::right << std::setw(column_width)
                         << all_full_adjust_stat[parallel][move][row][0]
                         << std::right << std::setw(column_width)
                         << all_full_adjust_stat[parallel][move][row][1];
                } else {
                    // Ensure to print two empty columns for alignment
                    *out << std::setw(column_width) << " "
                         << std::setw(column_width) << " ";
                }
            }
            *out << newline; // Newline after each row
        }
    }
}



#endif // PrintUtils_HPP
