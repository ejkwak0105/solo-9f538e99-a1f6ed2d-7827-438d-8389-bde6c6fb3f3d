/*
 * correction_example.cpp — how a bench program links the C++ library and
 * runs the thermal-expansion correction on one specimen round.
 *
 * Build with:
 *
 *   g++ -std=c++17 -O2 -Iinclude examples/correction_example.cpp \
 *       build/libthermal_batch.a -lpthread -o correction_example
 *
 * (or via `make correction_example` / CMake target correction_example).
 *
 * The example uses the task's canonical case: P=0.1 s, on-time=0.03 s,
 * one full-strip gauge (endpoints 0 and 1) whose 2000 camera readings are
 * all zero, and no temperature records.  The heat-source strength is only
 * known to lie in [0.8, 1.2], so the corrected mechanical peak-to-peak
 * range is [0.00361490, 0.00542235] (absolute error < 1e-7).
 */
#include "thermal_batch/thermal_correction.hpp"

#include <cmath>
#include <iostream>
#include <vector>

using namespace thermalbatch;

int main() {
    CorrectionRequest req;
    req.period = 0.10;
    req.on_time = 0.03;

    GaugeSegment full_strip;
    full_strip.x0 = 0.0;
    full_strip.x1 = 1.0;
    full_strip.readings.assign(kCorrectionPhaseCount, 0.0);
    req.segments.push_back(full_strip);

    // Optional: quarter-point temperature records (phase index + closed rise
    // interval).  Leave empty for the canonical "no records" case.
    // TemperatureRecord rec{809, 0.0090, 0.0095};
    // req.temperature_records.push_back(rec);

    CorrectionResult result = solve_correction(req);
    if (!result.ok) {
        std::cerr << "correction failed: [" << result.code << "] "
                  << result.error << "\n";
        return result.contradiction ? 2 : 1;
    }

    std::cout << "feasible source strength S in ["
              << result.feasible_strength_min << ", "
              << result.feasible_strength_max << "]\n";
    std::cout << "solved " << result.segments.size() << " gauge segment(s) in "
              << result.solve_cpu_seconds << " s CPU\n";

    for (const SegmentCorrection& s : result.segments) {
        if (!s.ok) {
            std::cout << "segment " << s.index << " error: " << s.error << "\n";
            continue;
        }
        std::cout << "segment " << s.index
                  << "  gauge [" << s.x0 << ", " << s.x1
                  << "]  length " << s.gauge_length << "\n"
                  << "  mechanical PP min = " << s.pp_min
                  << "  (at S=" << s.strength_at_min << ")\n"
                  << "  mechanical PP max = " << s.pp_max
                  << "  (at S=" << s.strength_at_max << ")\n";
        std::cout << "  task check: |min - 0.00361490| = "
                  << std::fabs(s.pp_min - 0.00361490) << ", "
                  << "|max - 0.00542235| = "
                  << std::fabs(s.pp_max - 0.00542235) << "\n";
    }
    return 0;
}
