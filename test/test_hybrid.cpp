#include <mpi.h>
#include <omp.h>
#include <iostream>

using namespace std;

class HybridWorker {
public:
    HybridWorker(int world_rank, int num_threads)
        : world_rank_(world_rank), num_threads_(num_threads) {}

    void performComputation() const {
        #pragma omp parallel
        {
            int thread_id = omp_get_thread_num();
            std::cout << "Process " << world_rank_ << ", Thread " << thread_id << " is working.\n";
        }
    }

private:
    int world_rank_;
    int num_threads_;
};

class MainProgram {
public:
    MainProgram(int argc, char** argv) {
        // Initialize MPI
        MPI_Init(&argc, &argv);

        // Get the number of processes and the rank of this process
        MPI_Comm_size(MPI_COMM_WORLD, &world_size_);
        MPI_Comm_rank(MPI_COMM_WORLD, &world_rank_);
        cout << "world_size_: " << world_size_ << endl;
        cout << "world_rank_: " << world_rank_ << endl;

        // Set the number of OpenMP threads
        num_threads_ = omp_get_max_threads();
        cout << "num_threads_: " << num_threads_ << endl;
    }

    ~MainProgram() {
        // Finalize MPI
        MPI_Finalize();
    }

    void run() {
        HybridWorker worker(world_rank_, num_threads_);
        worker.performComputation();
    }

private:
    int world_size_;
    int world_rank_;
    int num_threads_;
};


int main(int argc, char** argv) {
    MainProgram program(argc, argv);
    program.run();
    return 0;
}