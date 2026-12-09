/*
 * test_solver.cpp — dependency-free checks for the thermal batch solver.
 * Builds against libthermal_batch (see Makefile / CMakeLists).
 */
#include "thermal_batch/thermal_batch.hpp"
#include "thermal_batch/thermal_batch_c.h"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

using namespace thermalbatch;

static int g_failures = 0;
static int g_checks = 0;

static void check(bool cond, const std::string& what) {
    ++g_checks;
    std::printf("%s  %s\n", cond ? "PASS" : "FAIL", what.c_str());
    if (!cond) ++g_failures;
}

static bool nearly(double a, double b, double tol) {
    return std::fabs(a - b) <= tol;
}

int main() {
    // ---- Worked example from the task statement ------------------------
    GroupRequest ex;
    ex.period = 0.1;
    ex.on_time = 0.03;
    ex.limit = 0.009;
    GroupResult r = solve_group(ex);
    check(r.ok, "example: solve_group ok");

    const double ref_peak = 0.009328649486259121;
    check(nearly(r.max_rise, ref_peak, 1e-9),
          "example: max rise matches high-precision reference (" +
              std::to_string(r.max_rise) + ")");
    check(nearly(r.max_rise, 0.00932865, 1e-5),
          "example: max rise within task tolerance 1e-5 of 0.00932865");
    check(r.max_index == 809,
          "example: peak sample index 809 (got " + std::to_string(r.max_index) + ")");
    check(nearly(r.max_phase, 809.0 / 2000.0, 1e-15), "example: peak phase");

    check(r.forbidden.size() == 1, "example: one forbidden segment");
    if (r.forbidden.size() == 1) {
        const Segment& s = r.forbidden[0];
        check(s.start_index == 671 && s.end_index == 1006,
              "example: segment exactly [671,1006], got [" +
                  std::to_string(s.start_index) + "," +
                  std::to_string(s.end_index) + "]");
        check(std::abs(s.start_index - 671) <= 2 &&
                  std::abs(s.end_index - 1006) <= 2,
              "example: endpoints within +/-2 phases");
        check(nearly(s.start_phase, 671.0 / 2000.0, 1e-15) &&
                  nearly(s.end_phase, 1006.0 / 2000.0, 1e-15),
              "example: segment phases");
        check(s.start_index <= r.max_index && r.max_index <= s.end_index,
              "example: peak lies inside forbidden segment");
    }

    // The full curve must have exactly 2000 samples and stay physical.
    std::string curve_err;
    std::vector<double> curve = sample_curve(ex, &curve_err);
    check(curve.size() == 2000, "example: curve has 2000 samples");
    check(curve_err.empty(), "example: curve error empty");
    bool curve_nonneg = true;
    for (double v : curve) curve_nonneg = curve_nonneg && v >= -1e-12;
    check(curve_nonneg, "example: sampled rises non-negative");

    // ---- Physical upper bound vs always-on steady solution -------------
    // Continuous heating of the middle fifth has steady T(1/4) = 0.025
    // (Green's function integral).  Any pulsed periodic state with the same
    // source strength is bounded by this supersolution.
    GroupRequest hot;
    hot.period = 1.0;
    hot.on_time = 0.999;
    hot.limit = 0.02;
    GroupResult hr = solve_group(hot);
    check(hr.ok, "near-continuous group solves");
    check(hr.max_rise <= 0.025 + 1e-9,
          "physical bound: max rise " + std::to_string(hr.max_rise) + " <= 0.025");

    // ---- No-forbidden case ---------------------------------------------
    GroupRequest cool;
    cool.period = 0.5;
    cool.on_time = 0.01;
    cool.limit = 1.0;  // far above any reachable rise
    GroupResult cr = solve_group(cool);
    check(cr.ok && cr.forbidden.empty(), "high limit -> no forbidden segments");

    // ---- Wrap / whole-grid segments are well formed ---------------------
    GroupRequest wrap;
    wrap.period = 0.01;
    wrap.on_time = 0.0099;
    wrap.limit = 0.024;
    GroupResult wr = solve_group(wrap);
    check(wr.ok, "wrap/hot group solves");
    bool wf = true;
    for (const Segment& s : wr.forbidden) {
        if (s.start_index < 0 || s.end_index > 1999 ||
            s.start_index > s.end_index)
            wf = false;
    }
    check(wf, "all segments within [0,1999] and ordered");

    // A threshold so low that every sample is forbidden -> one full grid
    // segment [0,1999] (no artificial split).
    GroupRequest all;
    all.period = 0.1;
    all.on_time = 0.03;
    all.limit = 1e-9;
    GroupResult ar = solve_group(all);
    check(ar.forbidden.size() == 1 && ar.forbidden[0].start_index == 0 &&
              ar.forbidden[0].end_index == 1999,
          "very low limit -> single [0,1999] segment");

    // ---- Validation -----------------------------------------------------
    check(!validate_request(ex).empty() == false, "valid example passes validate");
    GroupRequest b1 = ex; b1.on_time = ex.period;
    check(!validate_request(b1).empty(), "on_time == period invalid");
    GroupRequest b2 = ex; b2.on_time = -0.01;
    check(!validate_request(b2).empty(), "negative on_time invalid");
    GroupRequest b3 = ex; b3.period = 0.005;
    check(!validate_request(b3).empty(), "period < 0.01 invalid");
    GroupRequest b4 = ex; b4.period = 2.0;
    check(!validate_request(b4).empty(), "period > 1 invalid");
    GroupRequest b5 = ex; b5.limit = 0.0;
    check(!validate_request(b5).empty(), "limit == 0 invalid");

    // ---- C ABI ----------------------------------------------------------
    tb_input in{0.1, 0.03, 0.009, -1.0, 0, 0};
    tb_batch* batch = nullptr;
    int rc = tb_batch_create(&in, 1, &batch);
    check(rc == TB_OK && batch != nullptr, "C ABI create");
    if (batch) {
        check(tb_batch_group_count(batch) == 1, "C ABI group count");
        check(tb_batch_group_status(batch, 0) == TB_OK, "C ABI status");
        check(nearly(tb_batch_max_rise(batch, 0), ref_peak, 1e-9),
              "C ABI max rise");
        check(tb_batch_max_index(batch, 0) == 809, "C ABI max index");
        check(tb_batch_segment_count(batch, 0) == 1, "C ABI segment count");
        int s = -1, e = -1;
        rc = tb_batch_segment(batch, 0, 0, &s, &e);
        check(rc == TB_OK && s == 671 && e == 1006, "C ABI segment values");
        tb_batch_destroy(batch);
    }
    check(tb_batch_create(nullptr, 1, &batch) == TB_ERR_ARGUMENT,
          "C ABI null input rejected");
    check(tb_batch_create(&in, TB_MAX_GROUPS + 1, &batch) == TB_ERR_TOO_MANY,
          "C ABI >32 rejected");

    // ---- Full 32-group batch and CPU budget -----------------------------
    std::vector<GroupRequest> batch32;
    const double periods[] = {0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0};
    for (int i = 0; i < 32; ++i) {
        GroupRequest q;
        q.period = periods[i % 7];
        double frac = 0.05 + 0.9 * ((i * 37 % 100) / 100.0);
        q.on_time = q.period * frac * 0.999;
        q.limit = 0.0005 + 0.02 * ((i * 53 % 100) / 100.0);
        batch32.push_back(q);
    }
    BatchResult br = solve_batch(batch32);
    bool all_ok = br.groups.size() == 32;
    int seg_total = 0;
    for (const auto& g : br.groups) {
        all_ok = all_ok && g.ok;
        seg_total += static_cast<int>(g.forbidden.size());
    }
    check(all_ok, "32-group batch all ok");
    std::printf("    32-group solve CPU time: %.6f s (segments total %d)\n",
                br.solve_cpu_seconds, seg_total);
    check(br.solve_cpu_seconds <= 1.0,
          "32-group batch within 1 s single-core CPU budget");

    // >32 must throw at the C++ boundary.
    bool threw = false;
    try {
        std::vector<GroupRequest> too_many(33, ex);
        (void)solve_batch(too_many);
    } catch (const std::invalid_argument& e) {
        (void)e;
        threw = true;
    }
    check(threw, "solve_batch(33) throws invalid_argument");

    std::printf("\n%d checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
