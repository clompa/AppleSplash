#pragma once
#include <cstddef>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace apple {
// Avoid forming teams for small scenes. Each invocation finishes before the next
// solver phase; neighbors retain their original serial accumulation order.
inline constexpr std::size_t parallel_particle_threshold = 512;

inline int parallel_thread_limit() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

/** Independent particle work only: no shared appends, reductions or vector<bool>.
 * Allocation/query/numerical exceptions are caught on workers and rethrown by
 * the caller after the team joins. As in serial execution, failure can leave a
 * partially updated state; the caller must abandon the failed step.
 */
template<class Function> void for_each_particle(std::size_t count, Function function) {
#ifdef _OPENMP
    if (count >= parallel_particle_threshold && parallel_thread_limit() > 1) {
        std::exception_ptr error;
#pragma omp parallel for schedule(static)
        for (std::size_t i = 0; i < count; ++i) {
            try {
                function(i);
            } catch (...) {
#pragma omp critical(apple_particle_exception)
                {
                    if (!error)
                        error = std::current_exception();
                }
            }
        }
        if (error)
            std::rethrow_exception(error);
        return;
    }
#endif
    for (std::size_t i = 0; i < count; ++i)
        function(i);
}
} // namespace apple
