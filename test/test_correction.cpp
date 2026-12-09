/*
 * test_correction.cpp — checks for the thermal-expansion correction API.
 *
 * Builds against libthermal_batch (see Makefile / CMakeLists).  Covers the
 * task's canonical numeric case (P=0.1, w=0.03, full-strip zero readings,
 * no records -> 0.00361490 .. 0.00542235 with 1e-7 endpoint accuracy),
 * temperature-record feasibility / contradiction, interior PP minima, the
 * convex endpoint-max property, validation, the C ABI and the 32-segment
 * / 1-second CPU budget.
 */
#include "thermal_batch/thermal_correction.hpp"
#include "thermal_batch/thermal_correction_c.h"
#include "thermal_batch/thermal_batch.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace thermalbatch;

namespace {
constexpr double PI = 3.141592653589793238462643383279502884;
}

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

static double pp_range(const std::vector<double>& y,
                       const std::vector<double>& thermal, double s) {
    double hi = -1e300, lo = 1e300;
    for (size_t k = 0; k < y.size(); ++k) {
        double m = y[k] - s * thermal[k];
        hi = std::max(hi, m);
        lo = std::min(lo, m);
    }
    return hi - lo;
}

/// Canonical request builder: P=0.1, w=0.03, one full-strip gauge with the
/// given readings (default all zero), optionally with temperature records.
static CorrectionRequest canonical_request(const std::vector<double>& readings) {
    CorrectionRequest req;
    req.period = 0.1;
    req.on_time = 0.03;
    GaugeSegment g;
    g.x0 = 0.0;
    g.x1 = 1.0;
    g.readings = readings;
    req.segments.push_back(std::move(g));
    return req;
}

int main() {
    const int M = kCorrectionPhaseCount;  // 2000

    // High-precision reference for the canonical unit full-strip integral
    // peak-to-peak (independent Python spectral prototype gives
    // 0.004518627658439...; the C++ default 1200 modes agrees to ~1e-15).
    const double ref_pp_I = 0.004518627658439461;
    const double ref_low = 0.8 * ref_pp_I;    // 0.003614902126751569
    const double ref_high = 1.2 * ref_pp_I;   // 0.005422353190127353

    // ---- 1. The exact task canonical case --------------------------------
    CorrectionRequest canon = canonical_request(std::vector<double>(M, 0.0));
    CorrectionResult cr = solve_correction(canon);
    check(cr.ok && !cr.contradiction, "canonical: solve ok, no contradiction");
    check(cr.has_feasible_strength, "canonical: feasible strength present");
    check(nearly(cr.feasible_strength_min, 0.8, 1e-15) &&
              nearly(cr.feasible_strength_max, 1.2, 1e-15),
          "canonical: feasible strength window [0.8, 1.2]");
    check(cr.segments.size() == 1 && cr.segments[0].ok,
          "canonical: one successful segment result");
    if (!cr.segments.empty()) {
        const SegmentCorrection& s = cr.segments[0];
        check(nearly(s.x0, 0.0, 1e-15) && nearly(s.x1, 1.0, 1e-15),
              "canonical: segment endpoints [0,1]");
        // The task's stated endpoints with the mandated 1e-7 absolute error.
        check(std::fabs(s.pp_min - 0.00361490) <= 1e-7,
              "canonical: pp_min within 1e-7 of 0.00361490 (got " +
                  std::to_string(s.pp_min) + ")");
        check(std::fabs(s.pp_max - 0.00542235) <= 1e-7,
              "canonical: pp_max within 1e-7 of 0.00542235 (got " +
                  std::to_string(s.pp_max) + ")");
        // Tight match to the high-precision spectral reference.
        check(nearly(s.pp_min, ref_low, 1e-12),
              "canonical: pp_min matches spectral reference " +
                  std::to_string(ref_low) + " (got " +
                  std::to_string(s.pp_min) + ")");
        check(nearly(s.pp_max, ref_high, 1e-12),
              "canonical: pp_max matches spectral reference " +
                  std::to_string(ref_high) + " (got " +
                  std::to_string(s.pp_max) + ")");
        check(s.pp_min <= s.pp_max + 1e-15, "canonical: pp_min <= pp_max");
        check(nearly(s.strength_at_min, 0.8, 1e-12),
              "canonical: min attained at S=0.8");
        check(nearly(s.strength_at_max, 1.2, 1e-12),
              "canonical: max attained at S=1.2 (convex endpoint max)");
        std::printf("    canonical pp_min=%.15f pp_max=%.15f cpu=%.4f s\n",
                    s.pp_min, s.pp_max, cr.solve_cpu_seconds);
    }

    // ---- 2. Reversed endpoint order is sorted to the same gauge ----------
    {
        CorrectionRequest rev = canonical_request(std::vector<double>(M, 0.0));
        rev.segments[0].x0 = 1.0;
        rev.segments[0].x1 = 0.0;
        CorrectionResult rr = solve_correction(rev);
        check(rr.ok && rr.segments.size() == 1, "reversed endpoints solve");
        if (!rr.segments.empty()) {
            check(nearly(rr.segments[0].x0, 0.0, 1e-15) &&
                      nearly(rr.segments[0].x1, 1.0, 1e-15),
                  "reversed endpoints sorted to [0,1]");
            check(nearly(rr.segments[0].pp_min, ref_low, 1e-12) &&
                      nearly(rr.segments[0].pp_max, ref_high, 1e-12),
                  "reversed endpoints give identical canonical range");
        }
    }

    // ---- 3. Temperature records: point intervals pin S ~= 1.0 ----------
    std::vector<double> probe = quarter_point_curve(0.1, 0.03, M, 1200);
    check(probe.size() == M && nearly(probe[809], 0.009328649486259, 1e-12),
          "quarter_point_curve matches the worked-example peak at k=809");
    {
        CorrectionRequest req = canonical_request(std::vector<double>(M, 0.0));
        const int ks[] = {809, 600, 1006};
        for (int k : ks) {
            TemperatureRecord rec;
            rec.phase_index = k;
            rec.rise_low = probe[k];   // closed point interval at S=1
            rec.rise_high = probe[k];
            req.temperature_records.push_back(rec);
        }
        CorrectionResult rr = solve_correction(req);
        check(rr.ok && !rr.contradiction, "point records at S=1 are consistent");
        check(nearly(rr.feasible_strength_min, 1.0, 1e-12) &&
                  nearly(rr.feasible_strength_max, 1.0, 1e-12),
              "point records collapse feasible strength to ~1.0 (got [" +
                  std::to_string(rr.feasible_strength_min) + "," +
                  std::to_string(rr.feasible_strength_max) + "])");
        if (!rr.segments.empty()) {
            // Y=0 and S fixed at 1 -> PP = PP_I exactly.
            check(nearly(rr.segments[0].pp_min, ref_pp_I, 1e-10) &&
                      nearly(rr.segments[0].pp_max, ref_pp_I, 1e-10),
                  "pinned S=1 gives PP_I for zero readings");
        }
    }

    // ---- 4. Scaled intervals narrow F to [0.9, 1.1] ----------------------
    {
        CorrectionRequest req = canonical_request(std::vector<double>(M, 0.0));
        const int ks[] = {0, 400, 809, 1500, 1999};
        for (int k : ks) {
            TemperatureRecord rec;
            rec.phase_index = k;
            rec.rise_low = 0.9 * probe[k];
            rec.rise_high = 1.1 * probe[k];
            req.temperature_records.push_back(rec);
        }
        CorrectionResult rr = solve_correction(req);
        check(rr.ok, "scaled [0.9,1.1] records consistent");
        check(rr.has_feasible_strength &&
                  rr.feasible_strength_min >= 0.8999999 &&
                  rr.feasible_strength_max <= 1.1000001 &&
                  nearly(rr.feasible_strength_min, 0.9, 1e-9) &&
                  nearly(rr.feasible_strength_max, 1.1, 1e-9),
              "feasible interval ~[0.9,1.1] (got [" +
                  std::to_string(rr.feasible_strength_min) + "," +
                  std::to_string(rr.feasible_strength_max) + "])");
        if (!rr.segments.empty()) {
            const SegmentCorrection& s = rr.segments[0];
            check(nearly(s.pp_min, 0.9 * ref_pp_I, 1e-9),
                  "narrowed F: pp_min = 0.9*PP_I");
            check(nearly(s.pp_max, 1.1 * ref_pp_I, 1e-9),
                  "narrowed F: pp_max = 1.1*PP_I");
        }
    }

    // ---- 5. Contradiction: record far below the physical rise ------------
    {
        CorrectionRequest req = canonical_request(std::vector<double>(M, 0.0));
        TemperatureRecord bad;
        bad.phase_index = 809;
        bad.rise_low = 0.0001;
        bad.rise_high = 0.0002;  // implies S ~ 0.011..0.021
        req.temperature_records.push_back(bad);
        CorrectionResult rr = solve_correction(req);
        check(!rr.ok && rr.contradiction && rr.code == "temperature_conflict",
              "impossible record -> temperature_conflict");
        check(rr.conflicting_record == 0 && rr.segments.empty(),
              "contradiction reports record #0 and no segments");
        check(!rr.has_feasible_strength, "contradiction has no feasible S");
        check(!rr.error.empty(), "contradiction carries a message");
    }

    // ---- 6. Contradiction between two pinned strengths -------------------
    {
        CorrectionRequest req = canonical_request(std::vector<double>(M, 0.0));
        TemperatureRecord r0;
        r0.phase_index = 809;
        r0.rise_low = r0.rise_high = 0.8 * probe[809];  // pins S=0.8
        TemperatureRecord r1;
        r1.phase_index = 600;
        r1.rise_low = r1.rise_high = 1.2 * probe[600];  // pins S=1.2
        req.temperature_records.push_back(r0);
        req.temperature_records.push_back(r1);
        CorrectionResult rr = solve_correction(req);
        check(rr.contradiction && rr.code == "temperature_conflict" &&
                  rr.conflicting_record == 1,
              "mutually exclusive pinned records -> conflict at #1");
    }

    // ---- 7. A vacuous record (wide interval) does not constrain ----------
    {
        CorrectionRequest req = canonical_request(std::vector<double>(M, 0.0));
        TemperatureRecord wide;
        wide.phase_index = 809;
        wide.rise_low = -1.0;
        wide.rise_high = 1.0;
        req.temperature_records.push_back(wide);
        CorrectionResult rr = solve_correction(req);
        check(rr.ok && !rr.contradiction &&
                  nearly(rr.feasible_strength_min, 0.8, 1e-15) &&
                  nearly(rr.feasible_strength_max, 1.2, 1e-15),
              "wide record leaves F = [0.8,1.2]");
        if (!rr.segments.empty())
            check(nearly(rr.segments[0].pp_min, ref_low, 1e-12) &&
                      nearly(rr.segments[0].pp_max, ref_high, 1e-12),
                  "wide record canonical range unchanged");
    }

    // ---- 8. Interior PP minimum: pure-thermal readings Y = S0*I ----------
    // After subtracting S*I the mechanical curve is (S0-S)*I; PP(S) =
    // |S0-S|*PP_I, so pp_min is ~0 at the interior strength S0 and pp_max
    // is the farther endpoint distance times PP_I.
    std::vector<double> I_full = gauge_thermal_curve(0.1, 0.03, 0.0, 1.0, M);
    check(I_full.size() == M, "gauge_thermal_curve returns 2000 samples");
    for (double S0 : {0.8, 0.95, 1.0, 1.1, 1.2}) {
        std::vector<double> y(M);
        for (int k = 0; k < M; ++k) y[k] = S0 * I_full[k];
        CorrectionRequest req = canonical_request(y);
        CorrectionResult rr = solve_correction(req);
        check(rr.ok && rr.segments.size() == 1,
              "pure-thermal S0=" + std::to_string(S0) + " solves");
        if (!rr.segments.empty()) {
            const SegmentCorrection& s = rr.segments[0];
            check(s.pp_min < 1e-9,
                  "pure-thermal S0=" + std::to_string(S0) +
                      ": pp_min ~= 0 (got " + std::to_string(s.pp_min) + ")");
            check(std::fabs(s.strength_at_min - S0) < 1e-6,
                  "pure-thermal S0=" + std::to_string(S0) +
                      ": min at S~S0 (got " +
                      std::to_string(s.strength_at_min) + ")");
            const double far = std::max(S0 - 0.8, 1.2 - S0);
            check(nearly(s.pp_max, far * ref_pp_I, 1e-9),
                  "pure-thermal S0=" + std::to_string(S0) +
                      ": pp_max = farther-endpoint distance*PP_I (got " +
                      std::to_string(s.pp_max) + ")");
            // Independent recomputation of the endpoint values.
            check(nearly(s.pp_max,
                         std::max(pp_range(y, I_full, 0.8),
                                  pp_range(y, I_full, 1.2)),
                         1e-12),
                  "pure-thermal pp_max equals direct endpoint evaluation");
        }
    }

    // ---- 9. Correlated mechanical+thermal readings on a sub-gauge ---------
    {
        const double xa = 0.2, xb = 0.8;
        std::vector<double> Iseg =
            gauge_thermal_curve(0.1, 0.03, xa, xb, M);
        std::vector<double> y(M);
        for (int k = 0; k < M; ++k) {
            double ph = static_cast<double>(k) / M;
            double mech = 0.0025 * std::sin(2.0 * PI * ph * 5.0 + 1.3) +
                          0.0015 * std::sin(2.0 * PI * ph * 11.0 + 0.2) +
                          0.001 * ph;
            y[k] = mech + 1.0 * Iseg[k];  // true shared strength S=1
        }
        CorrectionRequest req;
        req.period = 0.1;
        req.on_time = 0.03;
        GaugeSegment g;
        g.x0 = xa;
        g.x1 = xb;
        g.readings = y;
        req.segments.push_back(g);
        CorrectionResult rr = solve_correction(req);
        check(rr.ok && rr.segments.size() == 1, "correlated sub-gauge solves");
        if (!rr.segments.empty()) {
            const SegmentCorrection& s = rr.segments[0];
            const double e08 = pp_range(y, Iseg, 0.8);
            const double e12 = pp_range(y, Iseg, 1.2);
            check(s.pp_min <= std::min(e08, e12) + 1e-12,
                  "correlated: interior pp_min no larger than endpoints");
            check(nearly(s.pp_max, std::max(e08, e12), 1e-12),
                  "correlated: pp_max = max endpoint PP");
            check(s.pp_min >= 0.0 && s.pp_max >= s.pp_min,
                  "correlated: non-negative ordered range");
            // The minimizer must be a real point of the searched interval
            // and its PP must equal the reported minimum.
            check(nearly(pp_range(y, Iseg, s.strength_at_min), s.pp_min, 1e-10),
                  "correlated: reported strength_at_min realizes pp_min");
            std::printf("    correlated sub-gauge: pp_min=%.10f @S=%.6f "
                        "pp_max=%.10f @S=%.6f\n",
                        s.pp_min, s.strength_at_min, s.pp_max,
                        s.strength_at_max);
        }
    }

    // ---- 10. Validation ---------------------------------------------------
    {
        CorrectionRequest bad = canonical_request(std::vector<double>(M, 0.0));
        bad.on_time = 0.1;
        check(!validate_correction_request(bad).empty(),
              "on_time == period rejected");
        bad.on_time = -0.01;
        check(!validate_correction_request(bad).empty(),
              "negative on_time rejected");
        CorrectionRequest badp = canonical_request(std::vector<double>(M, 0.0));
        badp.period = 0.0;
        check(!validate_correction_request(badp).empty(), "period == 0 rejected");

        CorrectionRequest badpos = canonical_request(std::vector<double>(M, 0.0));
        badpos.segments[0].x1 = 1.5;
        check(!validate_correction_request(badpos).empty(),
              "endpoint outside [0,1] rejected");

        CorrectionRequest badlen = canonical_request(std::vector<double>(100, 0.0));
        check(!validate_correction_request(badlen).empty(),
              "wrong reading count rejected");

        CorrectionRequest nanv = canonical_request(std::vector<double>(M, 0.0));
        nanv.segments[0].readings[10] = std::numeric_limits<double>::quiet_NaN();
        check(!validate_correction_request(nanv).empty(), "NaN reading rejected");

        CorrectionRequest noreq;
        check(!validate_correction_request(noreq).empty(), "no segments rejected");

        CorrectionRequest many = canonical_request(std::vector<double>(M, 0.0));
        for (int i = 1; i < 33; ++i) {
            GaugeSegment g;
            g.x0 = 0.0;
            g.x1 = 1.0;
            g.readings.assign(M, 0.0);
            many.segments.push_back(g);
        }
        check(many.segments.size() == 33 &&
                  !validate_correction_request(many).empty(),
              "33 segments rejected");
        CorrectionResult mr = solve_correction(many);
        check(!mr.ok && mr.code == "invalid_request",
              "solve_correction(33 segments) reports invalid_request");

        CorrectionRequest badrec = canonical_request(std::vector<double>(M, 0.0));
        TemperatureRecord br;
        br.phase_index = 2000;
        br.rise_low = 0.0;
        br.rise_high = 1.0;
        badrec.temperature_records.push_back(br);
        check(!validate_correction_request(badrec).empty(),
              "record phase_index 2000 rejected");

        CorrectionRequest badint = canonical_request(std::vector<double>(M, 0.0));
        TemperatureRecord bi;
        bi.phase_index = 5;
        bi.rise_low = 1.0;
        bi.rise_high = 0.0;
        badint.temperature_records.push_back(bi);
        check(!validate_correction_request(badint).empty(),
              "inverted record interval rejected");

        CorrectionRequest manyrec = canonical_request(std::vector<double>(M, 0.0));
        for (int i = 0; i < 33; ++i) {
            TemperatureRecord r;
            r.phase_index = i % M;
            r.rise_low = 0.0;
            r.rise_high = 1.0;
            manyrec.temperature_records.push_back(r);
        }
        check(!validate_correction_request(manyrec).empty(),
              "33 temperature records rejected");
    }

    // ---- 11. Full 32-segment batch and the 1 s CPU budget ----------------
    {
        CorrectionRequest full;
        full.period = 0.1;
        full.on_time = 0.03;
        for (int i = 0; i < 32; ++i) {
            GaugeSegment g;
            g.x0 = static_cast<double>(i) / 32.0;
            g.x1 = static_cast<double>(i + 1) / 32.0;
            g.readings.resize(M);
            for (int k = 0; k < M; ++k) {
                double ph = static_cast<double>(k) / M;
                unsigned long long seed =
                    static_cast<unsigned long long>(k) * 1103515245ULL +
                    static_cast<unsigned long long>(i);
                g.readings[k] =
                    0.002 * std::sin(2.0 * PI * ph * (1 + (i % 7)) +
                                     0.1 * i) +
                    1e-5 * static_cast<double>(seed % 100ULL) / 100.0;
            }
            full.segments.push_back(std::move(g));
        }
        // Add 32 consistent-ish wide records.
        std::vector<double> pk = quarter_point_curve(0.1, 0.03, M);
        for (int j = 0; j < 32; ++j) {
            TemperatureRecord r;
            r.phase_index = (j * 61) % M;
            r.rise_low = 0.8 * pk[r.phase_index];
            r.rise_high = 1.2 * pk[r.phase_index];
            full.temperature_records.push_back(r);
        }
        CorrectionResult fr = solve_correction(full);
        bool all_ok = fr.ok && fr.segments.size() == 32;
        for (const auto& s : fr.segments)
            all_ok = all_ok && s.ok && s.pp_min >= 0.0 &&
                     s.pp_max >= s.pp_min;
        check(all_ok, "full 32-segment + 32-record request all ok");
        std::printf("    full batch CPU time: %.6f s\n", fr.solve_cpu_seconds);
        check(fr.solve_cpu_seconds <= 1.0,
              "full correction batch within 1 s single-core CPU budget");
    }

    // ---- 12. C ABI smoke (canonical + conflict + args) -------------------
    {
        double zeros[TB_CORR_PHASE_COUNT];
        for (int k = 0; k < TB_CORR_PHASE_COUNT; ++k) zeros[k] = 0.0;
        tb_corr_segment seg{0.0, 1.0, zeros, TB_CORR_PHASE_COUNT};
        tb_corr_request req{0.1, 0.03, 0, 0, &seg, 1, nullptr, 0};
        tb_correction* h = nullptr;
        int rc = tb_correction_solve(&req, &h);
        check(rc == TB_CORR_OK && h != nullptr, "C ABI tb_correction_solve");
        if (h) {
            check(tb_correction_status(h) == TB_CORR_OK,
                  "C ABI canonical status OK");
            check(tb_correction_segment_count(h) == 1,
                  "C ABI segment count 1");
            double pmin = -1, pmax = -1, smin = 0, smax = 0;
            rc = tb_correction_segment(h, 0, &pmin, &pmax, &smin, &smax);
            check(rc == TB_CORR_OK &&
                      std::fabs(pmin - 0.00361490) <= 1e-7 &&
                      std::fabs(pmax - 0.00542235) <= 1e-7,
                  "C ABI canonical endpoints within 1e-7 (got " +
                      std::to_string(pmin) + ", " + std::to_string(pmax) + ")");
            check(nearly(tb_correction_strength_min(h), 0.8, 1e-15) &&
                      nearly(tb_correction_strength_max(h), 1.2, 1e-15),
                  "C ABI feasible strength window");
            check(tb_correction_cpu_seconds(h) >= 0.0, "C ABI cpu time");
            tb_correction_destroy(h);
        }
        check(tb_correction_solve(nullptr, &h) == TB_CORR_INVALID,
              "C ABI null request rejected");
        tb_corr_request bad = req;
        bad.segment_count = TB_CORR_MAX_SEGMENTS + 1;
        check(tb_correction_solve(&bad, &h) == TB_CORR_INVALID,
              "C ABI >32 segments rejected");

        // Conflict through the C ABI.
        tb_corr_record rec{809, 0.0001, 0.0002};
        tb_corr_request creq{0.1, 0.03, 0, 0, &seg, 1, &rec, 1};
        tb_correction* ch = nullptr;
        rc = tb_correction_solve(&creq, &ch);
        check(rc == TB_CORR_OK && ch != nullptr,
              "C ABI conflict call returns handle");
        if (ch) {
            check(tb_correction_status(ch) == TB_CORR_CONFLICT,
                  "C ABI reports TB_CORR_CONFLICT");
            check(tb_correction_segment_count(ch) == 0,
                  "C ABI conflict has no segments");
            const char* err = tb_correction_error(ch);
            check(err != nullptr && std::string(err).find("contradiction") !=
                                         std::string::npos,
                  "C ABI conflict message");
            tb_correction_destroy(ch);
        }
    }

    std::printf("\n%d correction checks, %d failures\n", g_checks, g_failures);
    return g_failures == 0 ? 0 : 1;
}
