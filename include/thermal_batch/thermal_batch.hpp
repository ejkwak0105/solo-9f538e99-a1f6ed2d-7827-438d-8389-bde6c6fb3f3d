/*
 * thermal_batch.hpp — C++ solver library for the periodic-pulse thermal strip
 * test bench.
 *
 * Physics (all quantities normalized: strip length L = 1, thermal diffusivity
 * alpha = 1):
 *
 *   dT/dt = d2T/dx2 + q(x, t) ,  x in [0, 1]
 *   T(0, t) = T(1, t) = 0
 *
 * Each period P starts with power on at phase 0.  During the on-time w
 * (0 < w < P) a uniform volumetric source of strength 1 acts on the middle
 * fifth of the strip, x in [0.4, 0.6]; during the off-time the source is 0.
 *
 * The bench samples at 2000 equidistant phases starting at phase 0, i.e.
 * sample k is taken at phase k/2000 (time t_k = k * P / 2000),
 * k = 0 .. 1999.
 *
 * Once the field is in periodic steady state the library reports, for every
 * requested group, the largest sampled temperature rise at the probe
 * position (default x = 1/4) and the inclusive index ranges of all sample
 * phases whose rise is at/above the configured upper limit.  Ranges that
 * wrap across the period boundary are returned as two separate segments.
 *
 * The solver is a spectral (sine eigenfunction) periodic-steady-state
 * solution evaluated exactly at every sample instant; no time stepping is
 * involved, so a full 32-group batch takes a few tens of milliseconds on one
 * CPU core.
 *
 * This header is the supported link surface for the bench program:
 *
 *   #include <thermal_batch/thermal_batch.hpp>
 *   g++ -std=c++17 bench.cpp -lthermal_batch -o bench
 *
 * A C ABI is provided in <thermal_batch/thermal_batch_c.h>.
 */
#ifndef THERMAL_BATCH_HPP
#define THERMAL_BATCH_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace thermalbatch {

/// Maximum number of parameter groups accepted in one batch API call.
inline constexpr int kMaxGroups = 32;

/// Number of equidistant sample phases per period (fixed by the bench spec).
inline constexpr int kPhaseCount = 2000;

/// Default probe position: one quarter of the strip from the left end.
inline constexpr double kQuarterX = 0.25;

/// Default number of sine modes retained (even modes vanish for the
/// symmetric middle-fifth source; 600 modes give ~1e-10 absolute accuracy).
inline constexpr int kAutoModes = 600;

/// One batch group: one (period, on-time, rise limit) triple.
struct GroupRequest {
    /// Period P in normalized time units (the bench feeds seconds with
    /// L = alpha = 1), valid range [0.01, 1.0].
    double period = 0.1;

    /// Power-on duration w, must satisfy 0 < w < period.
    double on_time = 0.03;

    /// Temperature-rise upper limit; samples at/above it are forbidden.
    double limit = 0.009;

    /// Probe coordinate in [0, 1]; the bench uses 1/4 from the left.
    double probe_x = kQuarterX;

    /// Number of sample phases; 0 selects the spec default of 2000.
    int phase_count = kPhaseCount;

    /// Sine mode count; 0 selects kAutoModes.
    int mode_count = 0;
};

/// A forbidden sample-phase interval.  Indices are inclusive and refer to
/// the sample grid k = 0 .. phase_count-1 with phase = k / phase_count.
struct Segment {
    int start_index = 0;        ///< First forbidden sample index (inclusive).
    int end_index = 0;          ///< Last forbidden sample index (inclusive).
    double start_phase = 0.0;   ///< start_index / phase_count.
    double end_phase = 0.0;     ///< end_index / phase_count.
};

/// Result for one group.
struct GroupResult {
    /// True when the group was solved successfully.
    bool ok = false;

    /// Human-readable error when ok == false.
    std::string error;

    /// Highest sampled temperature rise at the probe.
    double max_rise = 0.0;

    /// Sample index where max_rise occurs (first occurrence on ties).
    int max_index = -1;

    /// Phase of max_index = max_index / phase_count.
    double max_phase = 0.0;

    /// All forbidden segments in phase order starting at phase 0.
    /// A segment wrapping the period boundary is split into a head segment
    /// (starting at index 0) and a tail segment (ending at phase_count-1).
    std::vector<Segment> forbidden;

    /// Number of sample phases evaluated (echo of the request).
    int phase_count = kPhaseCount;
};

/// Result of a batch solve.
struct BatchResult {
    std::vector<GroupResult> groups;

    /// CPU time (seconds, thread CPU-time clock) spent inside the solver
    /// core for the whole batch.
    double solve_cpu_seconds = 0.0;
};

/// Validate a group against the bench contract.  Returns an empty string
/// when valid, otherwise a description of the problem.  The physical solver
/// itself only requires period > 0 and 0 < on_time < period; the [0.01, 1]
/// period window is the API/bench contract.
std::string validate_request(const GroupRequest& req);

/// Solve a single group.  Never throws for bad parameter values; the
/// returned GroupResult::ok reports validity.  May throw std::bad_alloc.
GroupResult solve_group(const GroupRequest& req);

/// Solve the full periodic-steady-state sample curve at the probe and
/// return it indexed by sample k (t_k = k * period / phase_count).
/// Used by solve_group; exposed for bench programs that want the curve.
/// Returns an empty vector (and fills *error) for invalid requests.
std::vector<double> sample_curve(const GroupRequest& req, std::string* error = nullptr);

/// Solve a batch of 1..kMaxGroups groups.  Per-group failures are reported
/// in BatchResult::groups[i].ok; a request vector larger than kMaxGroups
/// throws std::invalid_argument (the HTTP/CLI layers reject it earlier).
BatchResult solve_batch(const std::vector<GroupRequest>& requests);

/// Library version string, e.g. "1.0.0".
const char* version();

}  // namespace thermalbatch

#endif  // THERMAL_BATCH_HPP
