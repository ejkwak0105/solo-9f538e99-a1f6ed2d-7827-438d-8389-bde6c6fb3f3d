/*
 * thermal_batch.cpp — periodic-steady-state spectral solver.
 *
 * See thermal_batch.hpp for the physical model and sampling convention.
 *
 * Method
 * ------
 * Expand T(x,t) = sum_n a_n(t) sin(n*pi*x).  With Dirichlet ends the
 * eigenpairs are phi_n = sin(n*pi*x), lambda_n = (n*pi)^2 and the source
 * projection of the unit-strength heater on [0.4, 0.6] is
 *
 *   Q_n = 2 * integral_0.4^0.6 sin(n*pi*x) dx
 *       = 4 * sin(n*pi/2) * sin(n*pi/10) / (n*pi).
 *
 * (Even n vanish because the heated fifth is symmetric about x = 1/2.)
 *
 * Each mode obeys a_n' + lambda_n a_n = Q_n u(t), with u = 1 on [0, w]
 * and u = 0 on [w, P].  Imposing a_n(P) = a_n(0) = A_n gives the exact
 * periodic coefficient
 *
 *   A_n = Q_n/lambda_n * exp(-lambda_n (P-w)) * (1 - exp(-lambda_n w))
 *         / (1 - exp(-lambda_n P)).
 *
 * The 2000 sample times t_k = k*P/2000 are then evaluated with the exact
 * piecewise modal solution, advancing exp(-lambda t_k) by recurrence so
 * that no exponential is evaluated per sample.  The off-phase branch is
 * propagated from a_n(w) with a decaying factor (never its reciprocal),
 * which stays stable when high-mode exponentials underflow to zero.
 */
#include "thermal_batch/thermal_batch.hpp"
#include "thermal_batch/thermal_batch_c.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <ctime>
#include <stdexcept>
#include <string>
#include <vector>

#if defined(__linux__)
#include <time.h>
#endif

namespace thermalbatch {

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr const char* kVersion = "1.0.0";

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

}  // namespace

const char* version() { return kVersion; }

std::string validate_request(const GroupRequest& r) {
    if (!finite_double(r.period) || r.period <= 0.0)
        return "period must be a finite positive number (range 0.01..1 s)";
    if (r.period < 0.01 - 1e-12 || r.period > 1.0 + 1e-12)
        return "period must lie in [0.01, 1] seconds";
    if (!finite_double(r.on_time) || r.on_time <= 0.0)
        return "on_time must be greater than 0";
    if (r.on_time >= r.period)
        return "on_time must be strictly shorter than period";
    if (!finite_double(r.limit) || r.limit <= 0.0)
        return "limit must be a finite positive temperature rise";
    if (!finite_double(r.probe_x) || r.probe_x < 0.0 || r.probe_x > 1.0)
        return "probe_x must lie in [0, 1]";
    if (r.phase_count <= 1 || r.phase_count > 100000)
        return "phase_count must be in [2, 100000] (0 selects 2000)";
    if (r.mode_count < 0 || r.mode_count > 100000)
        return "mode_count out of range (0 selects the automatic count)";
    return {};
}

std::vector<double> sample_curve(const GroupRequest& req, std::string* error) {
    const int M = (req.phase_count == 0) ? kPhaseCount : req.phase_count;
    const int N = (req.mode_count == 0) ? kAutoModes : req.mode_count;
    const double P = req.period;
    const double w = req.on_time;
    const double x = req.probe_x <= 0.0 ? kQuarterX : req.probe_x;

    // Physics-level validation (looser than the bench contract window).
    if (!std::isfinite(P) || P <= 0.0 || !std::isfinite(w) || w <= 0.0 ||
        w >= P || M < 2 || N < 1 || !std::isfinite(x) || x < 0.0 || x > 1.0) {
        if (error) *error = "invalid group parameters: require period>0, "
                            "0<on_time<period, phase_count>=2, mode_count>=1";
        return {};
    }

    std::vector<double> T(static_cast<size_t>(M), 0.0);

    const double delta = P / static_cast<double>(M);  // time between samples
    // Last sample index that lies at or before the end of the on interval.
    int kon = static_cast<int>(std::floor(w / delta));
    kon = std::max(0, std::min(kon, M - 1));

    for (int n = 1; n <= N; ++n) {
        // The middle-fifth source is symmetric about x = 1/2, so all even
        // sine modes have zero source projection and stay identically zero.
        if ((n & 1) == 0) continue;

        const double nd = static_cast<double>(n);
        const double lambda = nd * nd * kPi * kPi;
        const double Q = 4.0 * std::sin(nd * kPi * 0.5) *
                         std::sin(nd * kPi * 0.1) / (nd * kPi);
        const double Ql = Q / lambda;

        const double Ew = std::exp(-lambda * w);          // exp(-lambda w)
        const double EP = std::exp(-lambda * P);         // exp(-lambda P)
        const double decay_off = std::exp(-lambda * (P - w));
        const double denom = 1.0 - EP;  // ~1 for high modes (EP underflows)
        const double A = Ql * decay_off * (1.0 - Ew) / denom;

        const double r = std::exp(-lambda * delta);       // exp(-lambda dt)
        const double weight = std::sin(nd * kPi * x);

        // On phase: a(t_k) = Q/lambda + (A - Q/lambda) * exp(-lambda t_k).
        double e = 1.0;  // e = exp(-lambda t_k), advanced by multiplication
        for (int k = 0; k <= kon; ++k) {
            T[static_cast<size_t>(k)] += weight * (Ql + (A - Ql) * e);
            e *= r;
        }

        // Off phase: propagate from the exact coefficient at t = w:
        //   a(w) = Ew*A + Q/lambda*(1 - Ew)
        //   a(t_k) = a(w) * exp(-lambda*(t_k - w)).
        // The first off sample is k0 = kon+1; the gap to w is in [0, delta].
        const double aw = Ew * A + Ql * (1.0 - Ew);
        const int k0 = kon + 1;
        if (k0 < M) {
            double gap = static_cast<double>(k0) * delta - w;
            if (gap < 0.0) gap = 0.0;  // rounding guard at exact grid hits
            double g = std::exp(-lambda * gap);
            for (int k = k0; k < M; ++k) {
                T[static_cast<size_t>(k)] += weight * (g * aw);
                g *= r;
            }
        }
    }
    return T;
}

GroupResult solve_group(const GroupRequest& req) {
    GroupResult out;
    out.phase_count = (req.phase_count == 0) ? kPhaseCount : req.phase_count;

    std::string err;
    std::vector<double> T = sample_curve(req, &err);
    if (T.empty()) {
        out.ok = false;
        out.error = err;
        return out;
    }

    const int M = static_cast<int>(T.size());
    const double limit = req.limit;

    double mx = T[0];
    int km = 0;
    for (int k = 1; k < M; ++k) {
        if (T[static_cast<size_t>(k)] > mx) {
            mx = T[static_cast<size_t>(k)];
            km = k;
        }
    }

    out.max_rise = mx;
    out.max_index = km;
    out.max_phase = static_cast<double>(km) / static_cast<double>(M);

    // Forbidden runs.  A tiny absolute tolerance (~1e-12 * scale) guards
    // against round-off at an exact limit hit; solver error is ~1e-10.
    const double tol = 1e-12 * std::max(1.0, std::fabs(limit));
    auto is_forbidden = [&](int k) {
        return T[static_cast<size_t>(k)] >= limit - tol;
    };

    int i = 0;
    while (i < M) {
        if (!is_forbidden(i)) {
            ++i;
            continue;
        }
        int j = i;
        while (j + 1 < M && is_forbidden(j + 1)) ++j;
        Segment seg;
        seg.start_index = i;
        seg.end_index = j;
        seg.start_phase = static_cast<double>(i) / static_cast<double>(M);
        seg.end_phase = static_cast<double>(j) / static_cast<double>(M);
        out.forbidden.push_back(seg);
        i = j + 1;
    }

    out.ok = true;
    return out;
}

BatchResult solve_batch(const std::vector<GroupRequest>& requests) {
    if (requests.size() > static_cast<size_t>(kMaxGroups)) {
        throw std::invalid_argument(
            "thermalbatch::solve_batch: at most 32 groups per batch");
    }
    BatchResult batch;
    batch.groups.reserve(requests.size());

    const double t0 = cpu_seconds_now();
    for (const GroupRequest& req : requests) {
        batch.groups.push_back(solve_group(req));
    }
    batch.solve_cpu_seconds = cpu_seconds_now() - t0;
    return batch;
}

}  // namespace thermalbatch

/* ----------------------------- C ABI ----------------------------------- */

struct tb_batch {
    thermalbatch::BatchResult result;
};

namespace {

int to_c_status(const std::string& err) {
    // The C layer only receives already-validated or physically invalid
    // groups; map everything argument-like to TB_ERR_ARGUMENT.
    (void)err;
    return TB_ERR_ARGUMENT;
}

}  // namespace

extern "C" int tb_batch_create(const tb_input* inputs, int n, tb_batch** out) {
    if (out == nullptr) return TB_ERR_ARGUMENT;
    *out = nullptr;
    if (inputs == nullptr || n <= 0) return TB_ERR_ARGUMENT;
    if (n > TB_MAX_GROUPS) return TB_ERR_TOO_MANY;

    std::vector<thermalbatch::GroupRequest> reqs;
    reqs.reserve(static_cast<size_t>(n));
    for (int i = 0; i < n; ++i) {
        const tb_input& in = inputs[i];
        thermalbatch::GroupRequest r;
        r.period = in.period;
        r.on_time = in.on_time;
        r.limit = in.limit;
        r.probe_x = (in.probe_x <= 0.0) ? thermalbatch::kQuarterX : in.probe_x;
        r.phase_count = (in.phase_count == 0) ? thermalbatch::kPhaseCount
                                              : in.phase_count;
        r.mode_count = in.mode_count;
        reqs.push_back(r);
    }

    tb_batch* handle = nullptr;
    try {
        handle = new tb_batch();
        handle->result = thermalbatch::solve_batch(reqs);
    } catch (const std::invalid_argument&) {
        delete handle;
        return TB_ERR_TOO_MANY;
    } catch (const std::exception&) {
        delete handle;
        return TB_ERR_INTERNAL;
    }
    *out = handle;
    return TB_OK;
}

extern "C" void tb_batch_destroy(tb_batch* batch) { delete batch; }

extern "C" int tb_batch_group_count(const tb_batch* batch) {
    return (batch == nullptr) ? 0 : static_cast<int>(batch->result.groups.size());
}

extern "C" int tb_batch_group_status(const tb_batch* batch, int group) {
    if (batch == nullptr || group < 0 ||
        group >= static_cast<int>(batch->result.groups.size()))
        return TB_ERR_ARGUMENT;
    const auto& g = batch->result.groups[static_cast<size_t>(group)];
    return g.ok ? TB_OK : to_c_status(g.error);
}

extern "C" const char* tb_batch_group_error(const tb_batch* batch, int group) {
    if (batch == nullptr || group < 0 ||
        group >= static_cast<int>(batch->result.groups.size()))
        return nullptr;
    const auto& g = batch->result.groups[static_cast<size_t>(group)];
    return g.ok ? nullptr : g.error.c_str();
}

extern "C" double tb_batch_max_rise(const tb_batch* batch, int group) {
    if (batch == nullptr || group < 0 ||
        group >= static_cast<int>(batch->result.groups.size()))
        return 0.0;
    return batch->result.groups[static_cast<size_t>(group)].max_rise;
}

extern "C" int tb_batch_max_index(const tb_batch* batch, int group) {
    if (batch == nullptr || group < 0 ||
        group >= static_cast<int>(batch->result.groups.size()))
        return -1;
    return batch->result.groups[static_cast<size_t>(group)].max_index;
}

extern "C" int tb_batch_segment_count(const tb_batch* batch, int group) {
    if (batch == nullptr || group < 0 ||
        group >= static_cast<int>(batch->result.groups.size()))
        return 0;
    return static_cast<int>(
        batch->result.groups[static_cast<size_t>(group)].forbidden.size());
}

extern "C" int tb_batch_segment(const tb_batch* batch, int group, int segment,
                                int* start_index, int* end_index) {
    if (batch == nullptr || start_index == nullptr || end_index == nullptr)
        return TB_ERR_ARGUMENT;
    if (group < 0 || group >= static_cast<int>(batch->result.groups.size()))
        return TB_ERR_ARGUMENT;
    const auto& segs =
        batch->result.groups[static_cast<size_t>(group)].forbidden;
    if (segment < 0 || segment >= static_cast<int>(segs.size()))
        return TB_ERR_ARGUMENT;
    *start_index = segs[static_cast<size_t>(segment)].start_index;
    *end_index = segs[static_cast<size_t>(segment)].end_index;
    return TB_OK;
}

extern "C" double tb_batch_cpu_seconds(const tb_batch* batch) {
    return (batch == nullptr) ? 0.0 : batch->result.solve_cpu_seconds;
}

extern "C" const char* tb_version(void) { return thermalbatch::version(); }
