/*
 * thermal_correction.cpp — thermal-expansion correction solver.
 *
 * Physics and numerics reuse the exact periodic-steady-state sine series of
 * thermal_batch.cpp (same modal coefficients, same 2000-phase grid and the
 * same exact piecewise evaluation / exponential recurrence).  The only new
 * spatial output is the gauge integral
 *
 *   E_th,s[k] = integral_{a_s}^{b_s} T_1(x, t_k) dx
 *             = sum_{n odd} a_n(t_k) * (cos(n*pi*a_s) - cos(n*pi*b_s)) / (n*pi),
 *
 * while the quarter-point probe curve T_1(1/4, t_k) is accumulated exactly
 * as in sample_curve() for the temperature-record constraints.
 *
 * The shared source strength S in [0.8, 1.2] scales the unit field
 * linearly.  Record constraints intersect to a closed feasible interval
 * [Slo, Shi] (empty => temperature contradiction).  For each segment the
 * mechanical peak-to-peak PP(S) = max_k (Y_k - S E_k) - min_k (...) is a
 * convex piecewise-linear function of S: its maximum on the interval is at
 * an endpoint and its minimum is located by deterministic ternary search
 * (80 iterations -> S width ~1e-11), with every evaluated point tracked.
 */
#include "thermal_batch/thermal_correction.hpp"
#include "thermal_batch/thermal_correction_c.h"
#include "thermal_batch/thermal_batch.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__linux__)
#include <time.h>
#endif

namespace thermalbatch {

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

/// Strength-intersection slack (in S units) for closed-interval bookkeeping;
/// far below any physically meaningful record gap and far below the 1e-7
/// output tolerance after propagation through PP.
constexpr double kFeasibilityEps = 1e-9;

/// Ternary-search iterations for the convex PP minimum.
constexpr int kTernaryIterations = 80;

double cpu_seconds_now() {
#if defined(__linux__) && defined(CLOCK_THREAD_CPUTIME_ID)
    timespec ts{};
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts) == 0) {
        return static_cast<double>(ts.tv_sec) +
               static_cast<double>(ts.tv_nsec) * 1e-9;
    }
#endif
    return static_cast<double>(std::clock()) / static_cast<double>(CLOCKS_PER_SEC);
}

bool finite_double(double v) { return std::isfinite(v); }

struct GaugeGeom {
    double a;  // sorted left endpoint
    double b;  // sorted right endpoint
    const std::vector<double>* readings;
};

/// Unit-strength periodic field at every sample phase: the quarter-point
/// probe curve and, for every gauge, the spatial integral curve.
struct UnitField {
    int phase_count = 0;
    std::vector<double> probe;                 // [M]
    std::vector<std::vector<double>> integral; // [M][S]
};

UnitField compute_unit_field(double P, double w, int M, int N,
                             const std::vector<GaugeGeom>& gauges) {
    const size_t S = gauges.size();
    UnitField f;
    f.phase_count = M;
    f.probe.assign(static_cast<size_t>(M), 0.0);
    f.integral.assign(static_cast<size_t>(M),
                      std::vector<double>(S, 0.0));

    const double delta = P / static_cast<double>(M);  // time between samples
    int kon = static_cast<int>(std::floor(w / delta));
    kon = std::max(0, std::min(kon, M - 1));

    // Per-gauge spatial integral weights C_{n,s}.
    std::vector<double> cweight(S, 0.0);

    for (int n = 1; n <= N; ++n) {
        // Even modes have zero source projection for the symmetric
        // middle-fifth heater and stay identically zero.
        if ((n & 1) == 0) continue;

        const double nd = static_cast<double>(n);
        const double lambda = nd * nd * kPi * kPi;
        const double Q = 4.0 * std::sin(nd * kPi * 0.5) *
                         std::sin(nd * kPi * 0.1) / (nd * kPi);
        const double Ql = Q / lambda;

        const double Ew = std::exp(-lambda * w);
        const double EP = std::exp(-lambda * P);
        const double decay_off = std::exp(-lambda * (P - w));
        const double denom = 1.0 - EP;  // ~1 for high modes
        const double A = Ql * decay_off * (1.0 - Ew) / denom;

        const double r = std::exp(-lambda * delta);
        const double wprobe = std::sin(nd * kPi * kQuarterX);
        for (size_t s = 0; s < S; ++s) {
            cweight[s] = (std::cos(nd * kPi * gauges[s].a) -
                          std::cos(nd * kPi * gauges[s].b)) /
                         (nd * kPi);
        }

        // On phase: a(t_k) = Q/lambda + (A - Q/lambda) * exp(-lambda t_k).
        double e = 1.0;
        for (int k = 0; k <= kon; ++k) {
            const double coef = Ql + (A - Ql) * e;
            f.probe[static_cast<size_t>(k)] += wprobe * coef;
            std::vector<double>& row = f.integral[static_cast<size_t>(k)];
            for (size_t s = 0; s < S; ++s)
                row[s] += cweight[s] * coef;
            e *= r;
        }

        // Off phase: propagate from the exact coefficient at t = w.
        const double aw = Ew * A + Ql * (1.0 - Ew);
        const int k0 = kon + 1;
        if (k0 < M) {
            double gap = static_cast<double>(k0) * delta - w;
            if (gap < 0.0) gap = 0.0;  // rounding guard at exact grid hits
            double g = std::exp(-lambda * gap);
            for (int k = k0; k < M; ++k) {
                const double gaw = g * aw;
                f.probe[static_cast<size_t>(k)] += wprobe * gaw;
                std::vector<double>& row = f.integral[static_cast<size_t>(k)];
                for (size_t s = 0; s < S; ++s)
                    row[s] += cweight[s] * gaw;
                g *= r;
            }
        }
    }
    return f;
}

/// Mechanical peak-to-peak at strength S for one segment:
/// range_k (Y[k] - S * E[k]).
double peak_to_peak_at(const std::vector<double>& readings,
                       const std::vector<double>& thermal, double S) {
    double hi = -std::numeric_limits<double>::infinity();
    double lo = std::numeric_limits<double>::infinity();
    const size_t M = readings.size();
    for (size_t k = 0; k < M; ++k) {
        const double m = readings[k] - S * thermal[k];
        if (m > hi) hi = m;
        if (m < lo) lo = m;
    }
    return hi - lo;
}

/// Minimize the convex piecewise-linear PP(S) on [a, b] with ternary search.
/// Returns the minimum value and writes an attaining strength to *s_best.
double minimize_pp(const std::vector<double>& readings,
                   const std::vector<double>& thermal,
                   double a, double b, double* s_best) {
    auto pp = [&](double s) { return peak_to_peak_at(readings, thermal, s); };

    double best_s = a;
    double best_f = pp(a);
    const double fb = pp(b);
    if (fb < best_f) {
        best_f = fb;
        best_s = b;
    }
    if (!(b > a)) {
        if (s_best) *s_best = best_s;
        return best_f;
    }

    double lo = a, hi = b;
    for (int it = 0; it < kTernaryIterations; ++it) {
        const double m1 = lo + (hi - lo) / 3.0;
        const double m2 = hi - (hi - lo) / 3.0;
        const double f1 = pp(m1);
        const double f2 = pp(m2);
        if (f1 < best_f) { best_f = f1; best_s = m1; }
        if (f2 < best_f) { best_f = f2; best_s = m2; }
        // PP is convex (unimodal): keep the bracket containing a minimizer.
        if (f1 < f2) hi = m2;
        else lo = m1;
    }
    const double mid = 0.5 * (lo + hi);
    const double fm = pp(mid);
    if (fm < best_f) {
        best_f = fm;
        best_s = mid;
    }
    if (s_best) *s_best = best_s;
    return best_f;
}

}  // namespace

const char* correction_version() { return version(); }

std::vector<double> gauge_thermal_curve(double period, double on_time,
                                        double x0, double x1,
                                        int phase_count, int mode_count,
                                        std::string* error) {
    const int M = (phase_count == 0) ? kCorrectionPhaseCount : phase_count;
    const int N = (mode_count == 0) ? kCorrectionAutoModes : mode_count;
    if (!finite_double(period) || period <= 0.0 ||
        !finite_double(on_time) || on_time <= 0.0 || on_time >= period ||
        M < 2 || N < 1 ||
        !finite_double(x0) || !finite_double(x1) ||
        x0 < 0.0 || x0 > 1.0 || x1 < 0.0 || x1 > 1.0) {
        if (error)
            *error = "invalid gauge_thermal_curve parameters: require "
                     "period>0, 0<on_time<period, phase_count>=2, "
                     "endpoints in [0,1]";
        return {};
    }
    GaugeGeom g;
    g.a = std::min(x0, x1);
    g.b = std::max(x0, x1);
    const std::vector<double> dummy;
    g.readings = &dummy;
    std::vector<GaugeGeom> gauges = {g};
    UnitField f = compute_unit_field(period, on_time, M, N, gauges);
    std::vector<double> curve(static_cast<size_t>(M));
    for (int k = 0; k < M; ++k)
        curve[static_cast<size_t>(k)] = f.integral[static_cast<size_t>(k)][0];
    return curve;
}

std::vector<double> quarter_point_curve(double period, double on_time,
                                         int phase_count, int mode_count,
                                         std::string* error) {
    const int M = (phase_count == 0) ? kCorrectionPhaseCount : phase_count;
    const int N = (mode_count == 0) ? kCorrectionAutoModes : mode_count;
    if (!finite_double(period) || period <= 0.0 ||
        !finite_double(on_time) || on_time <= 0.0 || on_time >= period ||
        M < 2 || N < 1) {
        if (error)
            *error = "invalid quarter_point_curve parameters: require "
                     "period>0, 0<on_time<period, phase_count>=2";
        return {};
    }
    GaugeGeom g;
    g.a = 0.0;
    g.b = 1.0;
    const std::vector<double> dummy;
    g.readings = &dummy;
    std::vector<GaugeGeom> gauges = {g};
    UnitField f = compute_unit_field(period, on_time, M, N, gauges);
    return f.probe;
}

std::string validate_correction_request(const CorrectionRequest& r) {
    if (!finite_double(r.period) || r.period <= 0.0)
        return "period must be a finite positive number (seconds, normalized)";
    if (!finite_double(r.on_time) || r.on_time <= 0.0)
        return "on_time must be a finite positive number";
    if (r.on_time >= r.period)
        return "on_time must be strictly shorter than period";

    const int M = (r.phase_count == 0) ? kCorrectionPhaseCount : r.phase_count;
    if (M < 2 || M > 100000)
        return "phase_count must be in [2, 100000] (0 selects 2000)";
    if (r.mode_count < 0 || r.mode_count > 100000)
        return "mode_count out of range (0 selects the automatic count)";

    if (r.segments.empty())
        return "at least one gauge segment is required";
    if (r.segments.size() > static_cast<size_t>(kMaxCorrectionSegments))
        return "at most 32 gauge segments per correction request";

    for (size_t i = 0; i < r.segments.size(); ++i) {
        const GaugeSegment& g = r.segments[i];
        const std::string where = "segment " + std::to_string(i);
        if (!finite_double(g.x0) || !finite_double(g.x1) ||
            g.x0 < 0.0 || g.x0 > 1.0 || g.x1 < 0.0 || g.x1 > 1.0)
            return where + ": endpoint positions x0/x1 must be finite in [0, 1]";
        if (g.readings.size() != static_cast<size_t>(M))
            return where + ": readings must contain exactly " +
                   std::to_string(M) + " total-elongation samples (got " +
                   std::to_string(g.readings.size()) + ")";
        for (size_t k = 0; k < g.readings.size(); ++k) {
            if (!finite_double(g.readings[k]))
                return where + ": reading at index " + std::to_string(k) +
                       " must be a finite number";
        }
    }

    if (r.temperature_records.size() >
        static_cast<size_t>(kMaxTemperatureRecords))
        return "at most 32 temperature records per correction request";
    for (size_t j = 0; j < r.temperature_records.size(); ++j) {
        const TemperatureRecord& rec = r.temperature_records[j];
        const std::string where = "temperature record " + std::to_string(j);
        if (rec.phase_index < 0 || rec.phase_index >= M)
            return where + ": phase_index must be in [0, " +
                   std::to_string(M - 1) + "]";
        if (!finite_double(rec.rise_low) || !finite_double(rec.rise_high))
            return where + ": rise interval bounds must be finite numbers";
        if (rec.rise_low > rec.rise_high)
            return where + ": rise_low must be <= rise_high (closed interval)";
    }
    return {};
}

CorrectionResult solve_correction(const CorrectionRequest& req) {
    CorrectionResult out;
    out.phase_count = (req.phase_count == 0) ? kCorrectionPhaseCount
                                             : req.phase_count;
    out.segment_count = static_cast<int>(req.segments.size());
    out.record_count = static_cast<int>(req.temperature_records.size());

    const double t0 = cpu_seconds_now();

    auto finish_timing = [&]() {
        out.solve_cpu_seconds = cpu_seconds_now() - t0;
    };

    std::string verr = validate_correction_request(req);
    if (!verr.empty()) {
        out.ok = false;
        out.contradiction = false;
        out.code = "invalid_request";
        out.error = verr;
        finish_timing();
        return out;
    }

    const int M = out.phase_count;
    const int N = (req.mode_count == 0) ? kCorrectionAutoModes : req.mode_count;

    // Normalize segment geometry (sort endpoints) and keep reading pointers.
    std::vector<GaugeGeom> gauges;
    gauges.reserve(req.segments.size());
    std::vector<SegmentCorrection> seg_results;
    seg_results.reserve(req.segments.size());
    for (size_t i = 0; i < req.segments.size(); ++i) {
        const GaugeSegment& g = req.segments[i];
        GaugeGeom gm;
        if (g.x0 <= g.x1) { gm.a = g.x0; gm.b = g.x1; }
        else { gm.a = g.x1; gm.b = g.x0; }
        gm.readings = &g.readings;
        gauges.push_back(gm);

        SegmentCorrection sc;
        sc.index = static_cast<int>(i);
        sc.x0 = gm.a;
        sc.x1 = gm.b;
        sc.gauge_length = gm.b - gm.a;
        seg_results.push_back(sc);
    }

    // Unit-strength periodic field: probe at x=1/4 + every gauge integral.
    UnitField field = compute_unit_field(req.period, req.on_time, M, N, gauges);

    // ---- Intersect temperature-record constraints with [0.8, 1.2] ----------
    double slo = kStrengthMin;
    double shi = kStrengthMax;
    int conflict = -1;
    for (size_t j = 0; j < req.temperature_records.size(); ++j) {
        const TemperatureRecord& rec = req.temperature_records[j];
        const double t = field.probe[static_cast<size_t>(rec.phase_index)];

        double lo_s, hi_s;
        if (t > 0.0) {
            // lo <= S*t <= hi  <=>  lo/t <= S <= hi/t.  S is strictly
            // positive (window [0.8,1.2]), so no sign flip is needed.
            lo_s = rec.rise_low / t;
            hi_s = rec.rise_high / t;
        } else {
            // The physical probe rise is non-negative and the spectral
            // sum is positive in practice; a zero computed value means the
            // record can only be satisfied if 0 lies in its interval.
            if (rec.rise_low <= 0.0 && rec.rise_high >= 0.0) continue;
            conflict = static_cast<int>(j);
            break;
        }

        slo = std::max(slo, lo_s);
        shi = std::min(shi, hi_s);
        if (slo > shi + kFeasibilityEps) {
            conflict = static_cast<int>(j);
            break;
        }
    }

    if (conflict >= 0) {
        const TemperatureRecord& rec =
            req.temperature_records[static_cast<size_t>(conflict)];
        out.ok = false;
        out.contradiction = true;
        out.code = "temperature_conflict";
        out.conflicting_record = conflict;
        out.error =
            "temperature measurement contradiction: no heat-source strength "
            "in [0.8, 1.2] satisfies all " +
            std::to_string(req.temperature_records.size()) +
            " quarter-point temperature records; record #" +
            std::to_string(conflict) + " (phase index " +
            std::to_string(rec.phase_index) + ", closed rise interval [" +
            std::to_string(rec.rise_low) + ", " +
            std::to_string(rec.rise_high) + "]) makes the feasible strength "
            "intersection empty";
        out.has_feasible_strength = false;
        out.segments.clear();
        finish_timing();
        return out;
    }

    // Snap a numerically marginal empty-looking intersection to its point.
    if (slo > shi) {
        const double mid = 0.5 * (slo + shi);
        slo = shi = mid;
    }
    slo = std::max(kStrengthMin, std::min(slo, kStrengthMax));
    shi = std::min(kStrengthMax, std::max(shi, kStrengthMin));
    if (slo > shi) {
        out.ok = false;
        out.contradiction = true;
        out.code = "temperature_conflict";
        out.error = "temperature measurement contradiction: feasible strength "
                    "interval is empty after intersecting all records";
        finish_timing();
        return out;
    }

    out.has_feasible_strength = true;
    out.feasible_strength_min = slo;
    out.feasible_strength_max = shi;
    out.contradiction = false;

    // ---- Per-segment attainable mechanical PP range ---------------------
    for (size_t s = 0; s < gauges.size(); ++s) {
        SegmentCorrection& sc = seg_results[s];

        // Gather the segment thermal curve E_s[k] (column s of the [M][S]
        // layout) into a contiguous vector for the optimizer.
        std::vector<double> eth_curve(static_cast<size_t>(M));
        for (int k = 0; k < M; ++k)
            eth_curve[static_cast<size_t>(k)] =
                field.integral[static_cast<size_t>(k)][s];

        const std::vector<double>& Y = *gauges[s].readings;

        double s_min = slo;
        const double pp_min = minimize_pp(Y, eth_curve, slo, shi, &s_min);

        const double pp_at_lo = peak_to_peak_at(Y, eth_curve, slo);
        const double pp_at_hi = peak_to_peak_at(Y, eth_curve, shi);
        double pp_max, s_max;
        if (pp_at_lo >= pp_at_hi) {
            pp_max = pp_at_lo;
            s_max = slo;
        } else {
            pp_max = pp_at_hi;
            s_max = shi;
        }

        sc.pp_min = pp_min;
        sc.pp_max = pp_max;
        sc.strength_at_min = s_min;
        sc.strength_at_max = s_max;
        sc.ok = true;
    }

    out.segments = std::move(seg_results);
    out.ok = true;
    out.code.clear();
    finish_timing();
    return out;
}

}  // namespace thermalbatch

/* ----------------------------- C ABI ----------------------------------- */

struct tb_correction {
    thermalbatch::CorrectionResult result;
    int status = TB_CORR_INTERNAL;
};

extern "C" int tb_correction_solve(const tb_corr_request* req,
                                   tb_correction** out) {
    if (out == nullptr) return TB_CORR_INVALID;
    *out = nullptr;
    if (req == nullptr) return TB_CORR_INVALID;
    if (req->segment_count <= 0 ||
        req->segment_count > TB_CORR_MAX_SEGMENTS)
        return TB_CORR_INVALID;
    if (req->segments == nullptr) return TB_CORR_INVALID;
    if (req->record_count < 0 || req->record_count > TB_CORR_MAX_RECORDS)
        return TB_CORR_INVALID;
    if (req->record_count > 0 && req->records == nullptr)
        return TB_CORR_INVALID;

    thermalbatch::CorrectionRequest cr;
    cr.period = req->period;
    cr.on_time = req->on_time;
    cr.phase_count = req->phase_count;
    cr.mode_count = req->mode_count;

    const int M = (req->phase_count == 0) ? TB_CORR_PHASE_COUNT
                                          : req->phase_count;
    cr.segments.reserve(static_cast<size_t>(req->segment_count));
    for (int i = 0; i < req->segment_count; ++i) {
        const tb_corr_segment& gs = req->segments[i];
        if (gs.readings == nullptr || gs.reading_count != M)
            return TB_CORR_INVALID;
        thermalbatch::GaugeSegment g;
        g.x0 = gs.x0;
        g.x1 = gs.x1;
        g.readings.assign(gs.readings, gs.readings + gs.reading_count);
        cr.segments.push_back(std::move(g));
    }
    cr.temperature_records.reserve(static_cast<size_t>(req->record_count));
    for (int j = 0; j < req->record_count; ++j) {
        const tb_corr_record& tr = req->records[j];
        thermalbatch::TemperatureRecord rec;
        rec.phase_index = tr.phase_index;
        rec.rise_low = tr.rise_low;
        rec.rise_high = tr.rise_high;
        cr.temperature_records.push_back(rec);
    }

    tb_correction* handle = nullptr;
    try {
        handle = new tb_correction();
        handle->result = thermalbatch::solve_correction(cr);
        if (handle->result.ok) handle->status = TB_CORR_OK;
        else if (handle->result.contradiction)
            handle->status = TB_CORR_CONFLICT;
        else handle->status = TB_CORR_INVALID;
    } catch (const std::exception&) {
        delete handle;
        return TB_CORR_INTERNAL;
    }
    *out = handle;
    return TB_CORR_OK;
}

extern "C" void tb_correction_destroy(tb_correction* handle) {
    delete handle;
}

extern "C" int tb_correction_status(const tb_correction* handle) {
    return (handle == nullptr) ? TB_CORR_INVALID : handle->status;
}

extern "C" const char* tb_correction_error(const tb_correction* handle) {
    if (handle == nullptr || handle->result.error.empty()) return nullptr;
    return handle->result.error.c_str();
}

extern "C" double tb_correction_strength_min(const tb_correction* handle) {
    return (handle == nullptr) ? 0.0
                               : handle->result.feasible_strength_min;
}

extern "C" double tb_correction_strength_max(const tb_correction* handle) {
    return (handle == nullptr) ? 0.0
                               : handle->result.feasible_strength_max;
}

extern "C" int tb_correction_has_feasible_strength(
    const tb_correction* handle) {
    return (handle != nullptr &&
            handle->result.has_feasible_strength) ? 1 : 0;
}

extern "C" int tb_correction_segment_count(const tb_correction* handle) {
    return (handle == nullptr)
               ? 0
               : static_cast<int>(handle->result.segments.size());
}

extern "C" int tb_correction_segment(const tb_correction* handle, int segment,
                                     double* pp_min, double* pp_max,
                                     double* strength_at_min,
                                     double* strength_at_max) {
    if (handle == nullptr || segment < 0 ||
        segment >= static_cast<int>(handle->result.segments.size()))
        return TB_CORR_INVALID;
    const thermalbatch::SegmentCorrection& sc =
        handle->result.segments[static_cast<size_t>(segment)];
    if (pp_min) *pp_min = sc.pp_min;
    if (pp_max) *pp_max = sc.pp_max;
    if (strength_at_min) *strength_at_min = sc.strength_at_min;
    if (strength_at_max) *strength_at_max = sc.strength_at_max;
    return TB_CORR_OK;
}

extern "C" double tb_correction_cpu_seconds(const tb_correction* handle) {
    return (handle == nullptr) ? 0.0
                               : handle->result.solve_cpu_seconds;
}

extern "C" const char* tb_correction_version(void) {
    return thermalbatch::version();
}
