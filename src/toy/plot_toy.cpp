#include "InteractionModel.hpp"
#include <filesystem>
#include <memory>

using namespace std;

namespace fs = std::filesystem;


void writeMatrixToCSV(
    const Eigen::MatrixXd& matrix, 
    const std::string& filename,
    const std::string& header = ""
) {
    std::ofstream file(filename);
    
    if (file.is_open()) {
        file << header << std::endl;
        for (int i = 0; i < matrix.rows(); ++i) {
            for (int j = 0; j < matrix.cols(); ++j) {
                file << matrix(i, j);
                if (j < matrix.cols() - 1) {
                    file << ",";
                }
            }
            file << "\n";
        }
        file.close();
    } else {
        std::cerr << "Unable to open file: " << filename << std::endl;
    }
}

void compute_pes(
    shared_ptr<ToyModel> model,
    int grid_size,
    double latt_max,
    fs::path savepath,
    std::string outmatrix_end
) {
    // Eigen::MatrixXd rr(grid_size, grid_size);
    // Eigen::MatrixXd ll(grid_size, grid_size);
    Eigen::MatrixXd pes(grid_size, grid_size);
    Eigen::VectorXd r = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);
    Eigen::VectorXd l = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);

    // Note: this is equivalent to `xy` indexing in np.meshgrid
    for (int i_r = 0; i_r < r.size(); ++i_r) {
        for (int i_l = 0; i_l < l.size(); ++i_l) {
            Eigen::Vector2d vec(2);
            vec << 0, r(i_r);
            pes(i_l, i_r) = model->get_potential_energy_1d(vec, l(i_l));
            // rr(i_l, i_r) = r(i_r);
            // ll(i_l, i_r) = l(i_l);
        }
    }

    string header = "distance " + to_string(0) + " " + to_string(latt_max);
    header += " latt_param " + to_string(0) + " " + to_string(latt_max);
    writeMatrixToCSV(pes, savepath / ("matrix_pes" + outmatrix_end), header);
}

void compute_pot(
    shared_ptr<ToyModel> model,
    int grid_size,
    double latt_max,
    fs::path savepath,
    std::string outmatrix_end
) {
    // Eigen::MatrixXd rr(grid_size, grid_size);
    // Eigen::MatrixXd ll(grid_size, grid_size);
    Eigen::VectorXd pot(grid_size);
    Eigen::VectorXd r = Eigen::VectorXd::LinSpaced(grid_size, 0, latt_max);

    // Note: this is equivalent to `xy` indexing in np.meshgrid
    pot = model->pair_potential_range(r);

    string header = "distance " + to_string(0) + " " + to_string(latt_max);
    writeMatrixToCSV(pot, savepath / ("matrix_pot" + outmatrix_end), header);
}

int main() {    
    //                         s_rep h_rep mu_2 eps_2 s_2  mu_1 eps_1 s_1
    std::vector<double> params{5.,   6.,   5.,  .0,   0.5, 3.,  1.,   0.1};
 
    auto model = std::make_shared<ToyModel>(
        4, params
    );
    
    compute_pes(
        model,
        1000,
        4.,
        fs::path("."),
        std::string("label")
    );

    compute_pot(
        model,
        1000,
        4.,
        fs::path("."),
        std::string("label")
    );


    return 0;
}