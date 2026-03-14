#include <iostream>
#include <vector>
#include <cassert>
#include <Eigen/Dense>
#include "ReplicaExchange.hpp"
#include "RNG.hpp"

using namespace std;

bool are_close(double a, double b, double tolerance = 1e-12) {
    return std::abs(a - b) < tolerance;
}


void testSwapPhaseReplicaIndices() {
    {
        unsigned int num_replicas = 6;
        auto [phase1, phase2] = ReplicaExchange::getSwapPhaseReplicaIndices(num_replicas);

        assert(phase1.size() == num_replicas / 2);
        assert(phase2.size() == (num_replicas - 1) / 2);

        assert(phase1[0] == std::make_pair(0, 1));
        assert(phase1[1] == std::make_pair(2, 3));
        assert(phase1[2] == std::make_pair(4, 5));

        assert(phase2[0] == std::make_pair(1, 2));
        assert(phase2[1] == std::make_pair(3, 4));
    }

    {
        unsigned int num_replicas = 7;
        auto [phase1, phase2] = ReplicaExchange::getSwapPhaseReplicaIndices(num_replicas);

        assert(phase1.size() == num_replicas / 2);
        assert(phase2.size() == (num_replicas - 1) / 2);

        assert(phase1[0] == std::make_pair(0, 1));
        assert(phase1[1] == std::make_pair(2, 3));
        assert(phase1[2] == std::make_pair(4, 5));

        assert(phase2[0] == std::make_pair(1, 2));
        assert(phase2[1] == std::make_pair(3, 4));
        assert(phase2[2] == std::make_pair(5, 6));
    }

    std::cout << "testSwapPhaseReplicaIndices passed.\n";
}

void testPerformPressureSwap() {
    double Emax1 = 250.0;
    double pressure1 = 2.0;
    double volume1 = 20;
    double energy1 = 100;
    double epot1 = energy1 - pressure1 * volume1; // 100 - 2 * 20 = 60

    double Emax2 = 300.0;
    double pressure2 = 3.0;
    double volume2 = 10;
    double energy2 = 150;
    double epot2 = energy2 - pressure2 * volume2; // 150 - 3 * 10 = 120

    // 120 + 2 * 10 = 140
    [[maybe_unused]] double energy1_new = epot2 + pressure1 * volume2; // 
    // 60 + 3 * 20 = 120
    [[maybe_unused]] double energy2_new = epot1 + pressure2 * volume1; // 

    WalkerConfig walker1(
        Eigen::MatrixXd::Random(5, 3), 
        Eigen::Matrix3d::Identity(), 
        energy1,
        volume1
    );
    WalkerConfig walker2(
        Eigen::MatrixXd::Random(5, 3), 
        Eigen::Matrix3d::Identity(), 
        energy2,
        volume2
    );

    // Set up a ReplicaExchange object and perform a pressure swap
    std::shared_ptr<RNG> rng = std::make_shared<RNG>();
    std::shared_ptr<Logger> out = std::make_shared<Logger>();
    ReplicaExchange replicaExchange(out, 2, 1, 1, rng, {pressure1, pressure2});
    auto [accepted, swapped1, swapped2] = replicaExchange.performPressureSwap(
        walker1, 
        walker2, 
        pressure1, 
        pressure2, 
        Emax1, 
        Emax2
    );

    std::cout << accepted << std::endl;
    std::cout << "swapped1.energy: " << swapped1.energy << std::endl;
    std::cout << "swapped2.energy: " << swapped2.energy << std::endl;
    std::cout << "energy1_new: " << energy1_new << std::endl;
    std::cout << "energy2_new: " << energy2_new << std::endl;
    
    if (accepted) {
        assert(are_close(swapped1.energy, energy1_new));
        assert(are_close(swapped2.energy, energy2_new));
    } else {
        assert(swapped1.energy == energy1);
        assert(swapped2.energy == energy2);
    }

    assert(swapped1.energy < Emax1);
    assert(swapped2.energy < Emax2);

    std::cout << "testPerformPressureSwap passed.\n";
}

void testSwapCounters() {
    int num_replicas = 4;
    std::vector<std::vector<WalkerConfig>> replicas(num_replicas, std::vector<WalkerConfig>(1, WalkerConfig(Eigen::MatrixXd::Random(5, 3), Eigen::Matrix3d::Identity(), 100.0)));

    std::shared_ptr<RNG> rng = std::make_shared<RNG>();
    std::shared_ptr<Logger> out = std::make_shared<Logger>();
    ReplicaExchange replicaExchange(out, num_replicas, 1, 1, rng, {2.0, 2.5, 3.0, 3.5});
    std::vector<double> Emax = {200.0, 200.0, 200.0, 200.0};

    // Perform one step and verify counters
    replicaExchange.doPressureSwapStep(replicas, Emax);

    for (int i = 0; i < num_replicas; ++i) {
        for (int j = 0; j < num_replicas; ++j) {
            assert(replicaExchange.getSwapAttempts(i, j) >= 0);
            assert(replicaExchange.getSwapAcceptances(i, j) <= replicaExchange.getSwapAttempts(i, j));
        }
    }

    std::cout << "testSwapCounters passed.\n";
}

void testCountersReset() {
    int num_replicas = 4;
    std::vector<std::vector<WalkerConfig>> replicas(num_replicas, std::vector<WalkerConfig>(1, WalkerConfig(Eigen::MatrixXd::Random(5, 3), Eigen::Matrix3d::Identity(), 100.0)));

    std::shared_ptr<RNG> rng = std::make_shared<RNG>();
    std::shared_ptr<Logger> out = std::make_shared<Logger>();
    ReplicaExchange replicaExchange(out, num_replicas, 1, 1, rng, {2.0, 2.5, 3.0, 3.5});
    std::vector<double> Emax = {200.0, 200.0, 200.0, 200.0};

    replicaExchange.doPressureSwapStep(replicas, Emax);
    [[maybe_unused]] int first_attempts = replicaExchange.getSwapAttempts(0, 1);
    [[maybe_unused]] int first_acceptances = replicaExchange.getSwapAcceptances(0, 1);

    replicaExchange.doPressureSwapStep(replicas, Emax);
    assert(replicaExchange.getSwapAttempts(0, 1) == first_attempts);
    assert(replicaExchange.getSwapAcceptances(0, 1) == first_acceptances);

    std::cout << "testCountersReset passed.\n";
}


void test_prints() {
    int num_replicas = 4;
    std::vector<std::vector<WalkerConfig>> replicas(num_replicas, std::vector<WalkerConfig>(1, WalkerConfig(Eigen::MatrixXd::Random(5, 3), Eigen::Matrix3d::Identity(), 100.0)));

    std::shared_ptr<RNG> rng = std::make_shared<RNG>();
    std::shared_ptr<Logger> out = std::make_shared<Logger>();
    ReplicaExchange replicaExchange(out, num_replicas, 1, 1, rng, {2.0, 2.5, 3.0, 3.5});
    std::vector<double> Emax = {200.0, 200.0, 200.0, 200.0};

    replicaExchange.doPressureSwapStep(replicas, Emax);
    [[maybe_unused]] int first_attempts = replicaExchange.getSwapAttempts(0, 1);
    [[maybe_unused]] int first_acceptances = replicaExchange.getSwapAcceptances(0, 1);

    replicaExchange.doPressureSwapStep(replicas, Emax);
    assert(replicaExchange.getSwapAttempts(0, 1) == first_attempts);
    assert(replicaExchange.getSwapAcceptances(0, 1) == first_acceptances);

    replicaExchange.printAcceptanceRates(true);
    replicaExchange.printAcceptanceRates();
    replicaExchange.printSwapAttemptStats();


    std::cout << "testCountersReset passed.\n";
}


int main() {
    // testSwapPhaseReplicaIndices();
    testPerformPressureSwap();
    testSwapCounters();
    testCountersReset();
    test_prints();
    std::cout << "All tests passed.\n";
    return 0;
}
