#include "PrintUtils.hpp"

bool are_close(double a, double b, double tolerance = 1e-6) {
    return std::abs(a - b) < tolerance;
}

void test_printVectorsInColumns() {
    auto log = std::make_shared<Logger>("");
    std::vector<std::vector<std::vector<double>>> vectors = {
        {{1.1, 2.2}, {3.3, 4.4}, {5.5, 6.6}},
        {{7.7, 8.8}, {9.9, 10.10}},
        {{11.11, 12.12}, {13.13, 14.14}, {15.15, 16.16}, {17.17, 18.18}}
    };

    // Print the vectors in columns
    printVectorsInColumns(log, vectors);
}

void test_printAllAdjustStat() {
    std::shared_ptr<Logger> logger = std::make_shared<Logger>();

    {
        // Example data
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat = {
            {
                {{1.1, 2.2}, {3.3, 4.4}},       // First move for first parallel
                {{5.5, 6.6}}                    // Second move for first parallel
            },
            {
                {{7.7, 8.8}, {9.9, 10.10}},     // First move for second parallel
                {{11.11, 12.12}, {13.13, 14.14}} // Second move for second parallel
            }
        };

        int column_width = 8;
        std::vector<std::string> names;
        names.push_back("vol");
        names.push_back("swe");
        printAllAdjustStat(logger, all_full_adjust_stat, names, column_width);
    }

    {
        // Example data
        std::vector<std::vector<std::vector<std::vector<double>>>> all_full_adjust_stat = {
            {
                {{1.1, 2.2}, {3.3, 4.4}},       // First move for first parallel
                {{}},       // Second move for first parallel
                {{5.5, 6.6}}                    // Third move for first parallel
            },
            {
                {{7.7, 8.8}, {9.9, 10.10}},     // First move for second parallel
                {{}},       // Second move for first parallel
                {{11.11, 12.12}, {13.13, 14.14}} // Third move for second parallel
            }
        };

        int column_width = 8;
        std::vector<std::string> names;
        names.push_back("vol");
        names.push_back("swe");
        names.push_back("she");
        printAllAdjustStat(logger, all_full_adjust_stat, names, column_width);
    }
}

int main() {    

    test_printVectorsInColumns();
    test_printAllAdjustStat();

    return 0;
}