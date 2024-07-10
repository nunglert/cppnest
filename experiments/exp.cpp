#include <iostream>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <vector>

using namespace std;

std::mutex mtx;
std::condition_variable cv_main, cv;
int ready_count = 0;
int proceed_count = 0;
const int num_threads = 5;

void worker(int id) {
    std::this_thread::sleep_for(std::chrono::milliseconds(500));
    ready_count++;

    {
        std::unique_lock<std::mutex> lock(mtx);
        std::cout << "Thread " << id << " is ready\n";
        cv_main.notify_all();

        // Wait until all threads are ready
        cv.wait(lock, [] { return proceed_count == num_threads; });
        std::cout << "Thread " << id << " is working\n";
    }
}

int main() {
    std::vector<std::thread> threads;

    for (int i = 0; i < num_threads; ++i) {
        threads.emplace_back(worker, i);
    }

    {
        std::unique_lock<std::mutex> lock(mtx);
        cv_main.wait(lock, [] { return ready_count == num_threads; });
        cv.notify_all();
        cout << "Main lock released" << endl;

        // Now all threads are ready, set proceed_count and notify all worker threads to proceed
        proceed_count = num_threads;
    }

    // std::this_thread::sleep_for(std::chrono::milliseconds(500));
    // cv.notify_all();
    
    for (auto& t : threads) {
        t.join();
    }

    for (int i = 0; i < 10; ++i) { 
        cout << i << endl;
    }

    return 0;
}
