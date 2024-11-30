#include "Analyse.hpp"

#include <iostream>
#include <cmath>
#include <vector>
#include <iomanip>

std::vector<double> calc_log_a(int n_Es, int n_walkers, int n_cull, int interval);

// Helper function to compare vectors with a tolerance for floating-point differences
bool compare_vectors(const std::vector<double>& vec1, const std::vector<double>& vec2, double tolerance = 1e-8) {
    if (vec1.size() != vec2.size()) {
        return false;
    }
    for (size_t i = 0; i < vec1.size(); ++i) {
        if (std::abs(vec1[i] - vec2[i]) > tolerance) {
            return false;
        }
    }
    return true;
}

void test_calc_log_a() {
    // Test case 1
    std::vector<double> expected1 = {-1.83258146, -2.05572502, -2.27886857, -2.50201212, -2.72515567,
                                     -2.94829922, -3.17144277, -3.39458632, -3.61772987, -3.84087343};
    auto result1 = calc_log_a(10, 4, 1, 1);
    if (compare_vectors(result1, expected1)) {
        std::cout << "Test case log_a 1 passed.\n";
    } else {
        std::cout << "Test case log_a 1 failed.\n";
    }

    // Test case log_a 2
    std::vector<double> expected2 = {-3.0933126, -3.14210277, -3.19089293, -3.23968309, -3.28847326,
                                     -3.33726342, -3.38605359, -3.43484375, -3.48363392, -3.53242408};
    auto result2 = calc_log_a(10, 20, 1, 1);
    if (compare_vectors(result2, expected2)) {
        std::cout << "Test case log_a 2 passed.\n";
    } else {
        std::cout << "Test case log_a 2 failed.\n";
    }

    // Test case log_a 3
    std::vector<double> expected3 = {-1.60943791, -2.12026354, -2.12026354, -2.63108916, -2.63108916,
                                     -3.14191478, -3.14191478, -3.65274041, -3.65274041, -4.16356603};
    auto result3 = calc_log_a(10, 4, 2, 1);
    if (compare_vectors(result3, expected3)) {
        std::cout << "Test case log_a 3 passed.\n";
    } else {
        std::cout << "Test case log_a 3 failed.\n";
    }
}

// Helper function to compare doubles with a tolerance for floating-point differences
bool compare_double(double val1, double val2, double tolerance = 1e-8) {
    return std::abs(val1 - val2) <= tolerance;
}

void test_calc_Z_terms() {
    // Test case 1: Without flat_V_prior
    std::vector<double> log_a = {1, 2, 3, 4, 5};
    double beta = 0.1;
    std::vector<double> Es = {1, 2, 3, 4, 5};
    std::vector<double> expected_Z_term = {0.02732372, 0.06720551, 0.16529889, 0.40656966, 1.0};
    double expected_shift = 4.5;

    auto [result_Z_term, result_shift] = calc_Z_terms(beta, log_a, Es, false);

    if (compare_vectors(result_Z_term, expected_Z_term) && compare_double(result_shift, expected_shift)) {
        std::cout << "Test case Z_term 1 passed.\n";
    } else {
        std::cout << "Test case Z_term 1 failed.\n";
    }

    // Test case Z_term 2: With flat_V_prior
    std::vector<double> Vs = {1, 2, 3, 4, 5};
    int N_atoms = 5;
    std::vector<double> expected_Z_term_flat_V_prior = {8.74359118e-06, 6.88184450e-04, 1.28536415e-02, 1.33224746e-01, 1.0};
    double expected_shift_flat_V_prior = 12.547189562170502;

    auto [result_Z_term_flat_V_prior, result_shift_flat_V_prior] = calc_Z_terms(beta, log_a, Es, true, N_atoms, &Vs);

    if (compare_vectors(result_Z_term_flat_V_prior, expected_Z_term_flat_V_prior) && compare_double(result_shift_flat_V_prior, expected_shift_flat_V_prior)) {
        std::cout << "Test case Z_term 2 passed.\n";
    } else {
        std::cout << "Test case Z_term 2 failed.\n";
    }
}

void test_parse_metadata() {
    std::string line = "600 1 48 false 16";  // Example metadata line
    Metadata metadata = parse_metadata(line);
 
    std::cout << metadata.n_atoms << std::endl;
    std::cout << metadata.n_walkers << std::endl;
    std::cout << metadata.n_cull << std::endl;
    std::cout << metadata.flat_v_prior << std::endl;
    std::cout << metadata.n_extra_dof << std::endl;
}


int main() {
    test_calc_log_a();
    test_calc_Z_terms();
    test_parse_metadata();
    return 0;
}
