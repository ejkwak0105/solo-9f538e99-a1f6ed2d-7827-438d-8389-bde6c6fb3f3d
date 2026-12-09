/*
 * link_example.cpp — how a bench program links the C++ solver library and
 * runs a small batch.  Build with:
 *
 *   g++ -std=c++17 -Iinclude examples/link_example.cpp \
 *       build/libthermal_batch.a -lpthread -o bench_link_example
 *
 * or via CMake (target bench_link_example).
 */
#include "thermal_batch/thermal_batch.hpp"

#include <iostream>
#include <vector>

using namespace thermalbatch;

int main() {
    std::vector<GroupRequest> batch = {
        {0.10, 0.03, 0.009},  // the worked example
        {0.05, 0.012, 0.004},
        {1.00, 0.80, 0.020},
    };

    BatchResult result = solve_batch(batch);
    std::cout << "solved " << result.groups.size() << " groups in "
              << result.solve_cpu_seconds << " s CPU\n";

    for (size_t i = 0; i < result.groups.size(); ++i) {
        const GroupResult& g = result.groups[i];
        if (!g.ok) {
            std::cout << "group " << i << " error: " << g.error << "\n";
            continue;
        }
        std::cout << "group " << i
                  << "  period=" << batch[i].period
                  << " on=" << batch[i].on_time
                  << " limit=" << batch[i].limit << "\n"
                  << "  max rise at x=1/4: " << g.max_rise
                  << " (sample #" << g.max_index
                  << ", phase " << g.max_phase << ")\n"
                  << "  forbidden segments (" << g.forbidden.size() << "):\n";
        for (const Segment& s : g.forbidden) {
            std::cout << "    [" << s.start_index << ", " << s.end_index
                      << "]  phase [" << s.start_phase << ", " << s.end_phase
                      << "]\n";
        }
    }
    return 0;
}
