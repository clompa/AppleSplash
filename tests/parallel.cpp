#include "parallel.h"
#include <stdexcept>
#include <string>
#include <vector>

int main() {
#ifdef _OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(4);
#endif
    // Exercise the worker-exception path above the production cutoff. Exceptions
    // must reach the caller, rather than terminate at an OpenMP region boundary.
    std::vector<int> owner(2048, -1);
    apple::for_each_particle(owner.size(), [&](std::size_t i) {
#ifdef _OPENMP
        owner[i] = omp_get_thread_num();
#else
        owner[i] = 0;
#endif
    });
    for (int thread : owner)
        if (thread < 0)
            throw std::runtime_error("Particle skipped");
#ifdef _OPENMP
    bool multiple_workers = false;
    for (int thread : owner)
        multiple_workers = multiple_workers || thread > 0;
    if (!multiple_workers)
        throw std::runtime_error("Parallel branch did not run");
#endif
    bool caught = false;
    try {
        apple::for_each_particle(owner.size(), [](std::size_t i) {
            if (i == 1024)
                throw std::runtime_error("worker failure");
        });
    } catch (const std::runtime_error &error) {
        caught = std::string(error.what()) == "worker failure";
    }
    if (!caught)
        throw std::runtime_error("Worker exception was not propagated");
    // A failed region must not poison a subsequent call.
    apple::for_each_particle(owner.size(), [&](std::size_t i) { owner[i] = 7; });
    for (int value : owner)
        if (value != 7)
            throw std::runtime_error("Subsequent region failed");
}
