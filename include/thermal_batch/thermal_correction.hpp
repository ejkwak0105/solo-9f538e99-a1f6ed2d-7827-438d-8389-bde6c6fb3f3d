/*
 * thermal_correction.hpp — thermal-expansion correction API for the thermal
 * fatigue test bench.
 *
 * The bench camera tracks engraved lines on the periodically pulse-heated
 * strip.  Every measured "total elongation" reading contains two parts:
 *
 *   Y_s[k] = M_s[k] + S * E_th,s[k]
 *
 * where
 *   - M_s[k] is the mechanical elongation of gauge segment s (the quantity
 *     the experimenter wants),
 *   - E_th,s[k] is the thermal elongation of that gauge for *unit* heat-source
 *     strength, i.e. the spatial integral of the unit-strength periodic
 *     temperature rise over the gauge interval [x0, x1]:
 *
 *         E_th,s[k] = integral_{x0}^{x1} T_1(x, t_k) dx   (CTE = 1),
 *
 *   - S is the (unknown) shared heat-source strength of the whole specimen
 *     round, constrained to [0.8, 1.2].  The temperature field scales
 *     linearly with S, so the actual thermal elongation is S * E_th,s[k].
 *
 * The thermal model, the periodic-steady-state solution and the 2000-phase
 * sampling grid (sample k at phase k/2000, t_k = k*P/2000) are exactly those
 * of thermal_batch.hpp; the unit-strength field is the one solved there.
 *
 * Optional temperature records at the left quarter point x = 1/4 each give a
 * phase index k and a closed rise interval [lo, hi].  A strength S is
 * admissible only when S * T_1(1/4, k) lies in every recorded interval and
 * S in [0.8, 1.2].  If the intersection is empty the whole correction batch is
 * reported as a temperature-measurement contradiction.
 *
 * For every admissible S the inferred mechanical curve is
 *
 *   M_s[k; S] = Y_s[k] - S * E_th,s[k]
 *
 * and its peak-to-peak value is PP_s(S) = max_k M_s[k;S] - min_k M_s[k;S].
 * PP_s is a convex piecewise-linear function of S: its maximum over the
 * admissible interval is attained at an endpoint, and its minimum is found by
 * a deterministic convex (ternary) search refined to far below the required
 * 1e-7 absolute endpoint tolerance.  The result reports the attainable minimum
 * and maximum PP per segment.
 *
 * This header is the supported link surface for bench programs:
 *
 *   #include <thermal_batch/thermal_correction.hpp>
 *   g++ -std=c++17 bench.cpp -lthermal_batch -o bench
 *
 * A C ABI is provided in <thermal_batch/thermal_correction_c.h> and an HTTP
 * endpoint (POST /api/v1/correction and aliases) is served by the same
 * thermal-batch binary.
 */
#ifndef THERMAL_BATCH_THERMAL_CORRECTION_HPP
#define THERMAL_BATCH_THERMAL_CORRECTION_HPP

#include <cstddef>
#include <string>
#include <vector>

namespace thermalbatch {

/// Maximum number of gauge segments (and temperature records) per correction
/// request, fixed by the bench spec.
inline constexpr int kMaxCorrectionSegments = 32;

/// Maximum number of quarter-point temperature records per request.
inline constexpr int kMaxTemperatureRecords = 32;

/// Number of equidistant sample phases per round (fixed by the bench spec).
inline constexpr int kCorrectionPhaseCount = 2000;

/// Allowed heat-source strength window for one specimen round.
inline constexpr double kStrengthMin = 0.8;
inline constexpr double kStrengthMax = 1.2;

/// Default sine-mode count for the correction field.  Only odd modes carry
/// the symmetric middle-fifth source; 1200 modes (600 odd) give probe error
/// ~2e-11 and gauge-integral error ~4e-17 against a 4000-mode reference.
inline constexpr int kCorrectionAutoModes = 1200;

/// One gauge (标距) segment: two normalized endpoint positions in [0,1] and
/// the 2000 camera total-elongation readings of one round at the standard
/// phase grid.  The endpoints are sorted internally, so x0 > x1 is accepted.
struct GaugeSegment {
    /// Endpoint position 1 (normalized strip coordinate, 0 = left end).
    double x0 = 0.0;

    /// Endpoint position 2 (normalized strip coordinate, 1 = right end).
    double x1 = 1.0;

    /// Total elongation readings Y[k], k = 0..phase_count-1.
    std::vector<double> readings;
};

/// One quarter-point temperature measurement record.
struct TemperatureRecord {
    /// Sample phase index k in [0, phase_count-1] (phase = k/2000).
    int phase_index = 0;

    /// Closed temperature-rise interval [rise_low, rise_high] at that phase.
    double rise_low = 0.0;
    double rise_high = 0.0;
};

/// One thermal-expansion correction request for a single specimen round.
struct CorrectionRequest {
    /// Period P in normalized time units (the bench feeds seconds with
    /// L = alpha = 1); the physical core accepts any finite P > 0.
    double period = 0.1;

    /// Power-on duration w, must satisfy 0 < w < period.
    double on_time = 0.03;

    /// Number of sample phases; 0 selects kCorrectionPhaseCount (2000).
    int phase_count = kCorrectionPhaseCount;

    /// Sine mode count; 0 selects kCorrectionAutoModes.
    int mode_count = 0;

    /// Gauge segments, 1..kMaxCorrectionSegments.
    std::vector<GaugeSegment> segments;

    /// Optional quarter-point temperature records, 0..kMaxTemperatureRecords.
    std::vector<TemperatureRecord> temperature_records;
};

/// Per-segment correction result.
struct SegmentCorrection {
    /// Index of the segment in the request.
    int index = -1;

    /// Sorted endpoint coordinates actually used.
    double x0 = 0.0;
    double x1 = 1.0;

    /// Gauge length x1 - x0 in normalized coordinates.
    double gauge_length = 0.0;

    /// True when this segment was corrected successfully.
    bool ok = false;

    /// Human-readable error when ok == false.
    std::string error;

    /// Minimum attainable mechanical peak-to-peak over all admissible
    /// strengths (absolute accuracy better than 1e-7).
    double pp_min = 0.0;

    /// Maximum attainable mechanical peak-to-peak over all admissible
    /// strengths (absolute accuracy better than 1e-7).
    double pp_max = 0.0;

    /// Admissible strength at which pp_min / pp_max are attained.
    double strength_at_min = 0.0;
    double strength_at_max = 0.0;
};

/// Outcome of a correction request.
struct CorrectionResult {
    /// True when the request was valid and every segment was solved.  When
    /// contradiction is true this is false and `code` is
    /// "temperature_conflict".
    bool ok = false;

    /// True when no strength in [0.8,1.2] satisfies all temperature records.
    bool contradiction = false;

    /// Machine-readable error code: "" on success, "invalid_request" for bad
    /// input, "temperature_conflict" for the measurement contradiction.
    std::string code;

    /// Human-readable error/description (empty on success).
    std::string error;

    /// Echo of the effective phase count.
    int phase_count = kCorrectionPhaseCount;

    /// Echo of request counts.
    int segment_count = 0;
    int record_count = 0;

    /// Intersection of the record constraints with the strength window:
    /// [feasible_strength_min, feasible_strength_max].  Valid when
    /// has_feasible_strength is true.
    double feasible_strength_min = kStrengthMin;
    double feasible_strength_max = kStrengthMax;
    bool has_feasible_strength = false;

    /// Index of the first temperature record that made the intersection
    /// empty (or -1).
    int conflicting_record = -1;

    /// Per-segment results, in request order.
    std::vector<SegmentCorrection> segments;

    /// CPU time (seconds, thread CPU-time clock) spent inside the core.
    double solve_cpu_seconds = 0.0;
};

/// Validate a correction request against the bench contract.  Returns an
/// empty string when valid, otherwise a description of the problem.
std::string validate_correction_request(const CorrectionRequest& req);

/// Run the thermal-expansion correction for one specimen round.  Never
/// throws for bad parameter values; the returned CorrectionResult reports
/// validity / contradiction.  May throw std::bad_alloc.
CorrectionResult solve_correction(const CorrectionRequest& req);

/// Unit-strength thermal-elongation curve for one gauge:
///
///   E_th[k] = integral_{x0}^{x1} T_1(x, t_k) dx,  k = 0..phase_count-1,
///
/// on the same periodic-steady-state phase grid as the correction API.
/// Endpoints are sorted internally.  Returns an empty vector (and fills
/// *error) for invalid parameters.  Exposed so bench programs and tools can
/// build synthetic / reference readings and inspect the thermal part.
std::vector<double> gauge_thermal_curve(
    double period, double on_time, double x0, double x1,
    int phase_count = kCorrectionPhaseCount, int mode_count = 0,
    std::string* error = nullptr);

/// Quarter-point unit-strength temperature curve T_1(1/4, t_k) on the phase
/// grid (the curve used by the temperature-record constraints).  Returns an
/// empty vector (and fills *error) for invalid parameters.
std::vector<double> quarter_point_curve(
    double period, double on_time,
    int phase_count = kCorrectionPhaseCount, int mode_count = 0,
    std::string* error = nullptr);

/// Library version string (shared with the batch solver), e.g. "1.1.0".
const char* correction_version();

}  // namespace thermalbatch

#endif  // THERMAL_BATCH_THERMAL_CORRECTION_HPP
